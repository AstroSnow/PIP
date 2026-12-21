!====================================================================
! Time-series diagnostics (setting ts_dt > 0, code time): every ts_dt rank 0 appends to
!  outdir/timeseries.dat: t [t0], E_th, E_kin, E_mag, E_ion (box-integrated, code units: energy
!    per unit length in z for 2D, per unit area for 1D), the cumulative net energy source of the
!    NEI/cooling steps (radiation + heating), the cumulative heating, the cumulative radiated energy
!    (= heating - net), and for flag_ini = sprec_nei (2D) the reconnection measures of the two
!    sheets: Psi_up, Psi_lo (A_z between the dominant X- and O-point) and Phi_open (flux still
!    spanning the box);
!  outdir/spine.bin (sprec_nei only): stream of records [t, Nx, A_c,up(1:Nx), A_c,lo(1:Nx)]
!    (doubles), the flux function along the two sheet spines (extremum of A across each sheet
!    in every column), for the X-point counts and rates in post-processing.
! A_z (B_x = dA/dy, B_y = -dA/dx) is integrated over the whole box across the MPI ranks
! (trapezoid between cell centres, as scripts/sprec_analysis.py). Cumulative energies start at
! zero at the start of the run (or of a restart). Uniform rank blocks are assumed (as the code).
!====================================================================
module TS_rot
  use globalvar,only:ix,jx,kx,nvar_m,U_m,time,ts_dt,outdir,flag_mpi,my_rank,mpi_pos,mpi_siz,&
       margin,ndim,dx,dy,dz,y,flag_ini,flag_restart,flag_mhd,flag_nei,sp_ysheet,sp_nsheet
  use MPI_rot,only:mpi_sum_array,mpi_minmax_array
  use NEI_rot,only:nei_acc_net,nei_acc_heat,nei_eion_sum
  implicit none
  private
  public :: ts_write
  double precision,save :: ts_next=-1.d0
  logical,save :: ts_started=.false.

contains

  subroutine ts_write(U)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision::v(6),psi(3)
    double precision,allocatable::aup(:),alo(:)
    integer::u1,nxg
    logical::spine
    if(ts_dt.le.0.d0 .or. flag_mhd.ne.1) return
    if(ts_started .and. time.lt.ts_next-1.d-12*ts_dt) return
    ts_next=(floor(time/ts_dt+1.d-9)+1)*ts_dt
    !! box-integrated energies and the cumulative sources
    call energies(U,v(1:3))
    v(4)=0.d0
    if(flag_nei.ge.1) v(4)=nei_eion_sum(U)
    v(5)=nei_acc_net ; v(6)=nei_acc_heat
    if(flag_mpi.eq.1) call mpi_sum_array(v,6)
    spine=(trim(flag_ini).eq.'sprec_nei' .and. ndim.eq.2)
    psi=0.d0
    if(spine) then
       call spines(U,aup,alo,nxg)
       psi(1)=maxval(aup)-minval(aup)
       if(sp_nsheet.eq.1) then
          !! one sheet: Psi_lo = Psi_up; Phi_open = flux between the X-line and the top wall (alo = A there)
          psi(2)=psi(1)
          psi(3)=sum(alo)/dble(nxg)-maxval(aup)
       else
          psi(2)=maxval(alo)-minval(alo)
          psi(3)=minval(alo)-maxval(aup)
       endif
    endif
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       if(.not.ts_started) then
          if(flag_restart.ge.0) then
             open(newunit=u1,file=trim(outdir)//'timeseries.dat',position='append',status='unknown')
          else
             open(newunit=u1,file=trim(outdir)//'timeseries.dat',status='replace')
             write(u1,'(a)') '# PIP time series (code units; energies integrated over the box). Cumulative columns start'
             write(u1,'(a)') '# at 0 at the start of the run or restart. radiated = heating - net.'
             write(u1,'(a)') '# t  E_th  E_kin  E_mag  E_ion  net_source_cum  heating_cum  radiated_cum  Psi_up  Psi_lo  Phi_open'
          endif
       else
          open(newunit=u1,file=trim(outdir)//'timeseries.dat',position='append',status='old')
       endif
       write(u1,'(f14.6,10es18.9)') time,v(1:6),v(6)-v(5),psi
       close(u1)
       if(spine) then
          if(.not.ts_started .and. flag_restart.lt.0) then
             open(newunit=u1,file=trim(outdir)//'spine.bin',access='stream',form='unformatted',status='replace')
          else
             open(newunit=u1,file=trim(outdir)//'spine.bin',access='stream',form='unformatted',&
                  position='append',status='unknown')
          endif
          write(u1) time,dble(nxg),aup,alo
          close(u1)
       endif
    endif
    ts_started=.true.
  end subroutine ts_write

  !! thermal, kinetic, magnetic energy summed over this rank's interior (times the cell volume)
  subroutine energies(U,e)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::e(3)
    integer::i,j,k,i0,i1,j0,j1,k0,k1
    double precision::vol,ek,em
    i0=margin(1)+1 ; i1=ix-margin(1)
    j0=1 ; j1=jx ; k0=1 ; k1=kx
    if(ndim.ge.2) then ; j0=margin(2)+1 ; j1=jx-margin(2) ; endif
    if(ndim.ge.3) then ; k0=margin(3)+1 ; k1=kx-margin(3) ; endif
    e=0.d0
    do k=k0,k1; do j=j0,j1; do i=i0,i1
       vol=dx(i)
       if(ndim.ge.2) vol=vol*dy(j)
       if(ndim.ge.3) vol=vol*dz(k)
       ek=0.5d0*(U(i,j,k,2)**2+U(i,j,k,3)**2+U(i,j,k,4)**2)/U(i,j,k,1)
       em=0.5d0*(U(i,j,k,6)**2+U(i,j,k,7)**2+U(i,j,k,8)**2)
       e(1)=e(1)+(U(i,j,k,5)-ek-em)*vol
       e(2)=e(2)+ek*vol
       e(3)=e(3)+em*vol
    enddo; enddo; enddo
  end subroutine energies

  !! A_z over the whole box and its extremum across the two sheets in every column:
  !! A(x,y) = -int_x B_y(x',y_bottom) dx' + int_y B_x(x,y') dy'; the upper sheet (y in 2.5..7.5:
  !! B_x from -1 to +1) has A minimum on its spine, the lower (y in -7.5..-2.5) A maximum
  subroutine spines(U,aup,alo,nxg)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,allocatable,intent(out)::aup(:),alo(:)
    integer,intent(out)::nxg
    double precision,allocatable::inc(:),a0(:),sy(:,:)
    double precision::cum,a
    integer::nxl,px,py,sx,sy_n,i,j,gi,p,m1,m2
    m1=margin(1) ; m2=margin(2)
    nxl=ix-2*m1
    if(flag_mpi.eq.1) then
       px=mpi_pos(1) ; py=mpi_pos(2) ; sx=mpi_siz(1) ; sy_n=mpi_siz(2)
    else
       px=0 ; py=0 ; sx=1 ; sy_n=1
    endif
    nxg=nxl*sx
    allocate(inc(nxg),a0(nxg),sy(nxg,sy_n),aup(nxg),alo(nxg))
    !! bottom-row term (ranks at the bottom of the box)
    inc=0.d0
    if(py.eq.0) then
       j=m2+1
       do i=m1+1,ix-m1
          gi=px*nxl+(i-m1)
          if(gi.gt.1) inc(gi)=0.5d0*(U(i-1,j,1,7)+U(i,j,1,7))*dx(i)
       enddo
    endif
    if(flag_mpi.eq.1) call mpi_sum_array(inc,nxg)
    a=0.d0
    do gi=1,nxg
       a=a-inc(gi) ; a0(gi)=a
    enddo
    !! column integrals of B_x over each rank's rows (the first segment links to the rank below)
    sy=0.d0
    do i=m1+1,ix-m1
       gi=px*nxl+(i-m1)
       cum=0.d0
       do j=m2+1,jx-m2
          if(.not.(py.eq.0 .and. j.eq.m2+1)) cum=cum+0.5d0*(U(i,j-1,1,6)+U(i,j,1,6))*dy(j)
       enddo
       sy(gi,py+1)=cum
    enddo
    if(flag_mpi.eq.1) call mpi_sum_array(sy,nxg*sy_n)
    !! A on this rank and its extremum across each sheet
    aup=huge(1.d0) ; alo=-huge(1.d0)
    do i=m1+1,ix-m1
       gi=px*nxl+(i-m1)
       cum=a0(gi)
       do p=1,py
          cum=cum+sy(gi,p)
       enddo
       do j=m2+1,jx-m2
          if(.not.(py.eq.0 .and. j.eq.m2+1)) cum=cum+0.5d0*(U(i,j-1,1,6)+U(i,j,1,6))*dy(j)
          if(sp_nsheet.eq.1) then
             !! one sheet at y = 0: its spine in |y| < sp_ysheet/2; alo = A at the top row (top wall)
             if(abs(y(j)).lt.0.5d0*sp_ysheet) aup(gi)=min(aup(gi),cum)
             if(j.eq.jx-m2 .and. py.eq.sy_n-1) alo(gi)=cum
          else
             if(y(j).gt.0.5d0*sp_ysheet .and. y(j).lt.1.5d0*sp_ysheet) aup(gi)=min(aup(gi),cum)
             if(y(j).gt.-1.5d0*sp_ysheet .and. y(j).lt.-0.5d0*sp_ysheet) alo(gi)=max(alo(gi),cum)
          endif
       enddo
    enddo
    if(flag_mpi.eq.1) then
       call mpi_minmax_array(aup,nxg,1)
       call mpi_minmax_array(alo,nxg,3)
    endif
    deallocate(inc,a0,sy)
  end subroutine spines

end module TS_rot
