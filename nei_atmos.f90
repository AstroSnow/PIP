subroutine nei_atmos
!====================================================================
! Stratified 1D atmosphere with NEI (flag_ini='nei_atmos', flag_eqs=MHD,
! flag_nei=1, flag_grav=1, ndim=1): x is height.
!  - T(z) from atm_file (default atmos/falc.dat: FAL-C), linear interpolation;
!    domain atm_zmin..atm_zmax [km]; gravity atm_grav [m s^-2] along -x.
!  - Hydrostatic and in ionisation equilibrium: the ionisation equilibrium at
!    T(z) (nei_set_equilibrium_T; with flag_rad=2 including the radiative rates)
!    and the pressure p = N n_H k T (feedback; fully ionised N for passive
!    tracers) are iterated with a discrete hydrostatic integration over the
!    whole column (all MPI ranks):
!        p_{k+1} - p_k = -g dx (rho_k + rho_{k+1})/2,
!    from the density of the profile file at the first cell.
!  - No velocity, no magnetic field.
!  - Boundaries (flag_bnd=21 on x): bottom ghost cells fixed at this state
!    with the velocity pulse v = atm_vamp sin(2 pi t/atm_period) for
!    atm_ncyc periods; top: hydrostatic extrapolation (transmitting).
! Units: n_norm = hydrogen density at rho=1, T_norm, L_norm [m] (x = z/L_norm).
!====================================================================
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,T0,n0,L0,margin,x,dx,&
       flag_mhd,flag_pip,flag_nei,flag_nei_fb,gm,nei_ic_set,ndim,gra,flag_grav,&
       mpi_siz,mpi_pos,flag_mpi,my_rank,&
       atm_file,atm_zmin,atm_zmax,atm_grav,atm_vamp,atm_period,atm_ncyc
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_p_fullion,nei_p_factor,nei_t0,nei_v0
  use Boundary_rot, only:atm_bot,atm_g,atm_vd_amp,atm_vd_per,atm_vd_ncyc
  use mpi_rot, only:mpi_sum_array
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: Tloc(ix,jx,kx),ones(ix,jx,kx),pf(ix,jx,kx),f(ix,jx,kx)
  double precision,allocatable :: zt(:),Tt(:),nt(:),Tg(:),ag(:),rog(:),pg(:),rold(:)
  double precision :: start(3),end(3),g,dxg,line_v(5),change,w
  integer :: ntab,u,ios,i,k,ng,m,nint,off,kg,it,klo
  character(len=512) :: line

  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1 .or. ndim.ne.1) then
     print*,'nei_atmos needs flag_eqs=MHD, flag_nei=1 and ndim=1'
     stop
  endif
  if(flag_grav.ne.1 .or. .not.allocated(gra)) then
     print*,'nei_atmos needs flag_grav=1'
     stop
  endif

  !! ---- profile T(z), n_H(z) ----
  open(newunit=u,file=trim(atm_file),status='old',action='read',iostat=ios)
  if(ios.ne.0) then
     print*,'nei_atmos: cannot open ',trim(atm_file)
     stop
  endif
  ntab=0
  do
     read(u,'(a)',iostat=ios) line
     if(ios.ne.0) exit
     if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
     if(ntab.eq.0) then
        read(line,*) ntab
        allocate(zt(ntab),Tt(ntab),nt(ntab))
        i=0
        cycle
     endif
     i=i+1
     read(line,*) line_v(1:3)
     zt(i)=line_v(1) ; Tt(i)=line_v(2) ; nt(i)=line_v(3)
     if(i.eq.ntab) exit
  enddo
  close(u)

  !! ---- grid: x = z/L0 ----
  start(:)=0.d0 ; end(:)=0.d0
  start(1)=atm_zmin*1.d3/L0 ; end(1)=atm_zmax*1.d3/L0
  call set_coordinate(start,end)
  flag_bnd(1)=21 ; flag_bnd(2)=21

  !! global column: cells k = 1..ng including the ghost cells (m at each end)
  m=margin(1)
  nint=ix-2*m
  off=0
  if(flag_mpi.eq.1) off=mpi_pos(1)*nint
  ng=nint
  if(flag_mpi.eq.1) ng=nint*mpi_siz(1)
  ng=ng+2*m
  dxg=dx(1)
  allocate(Tg(ng),ag(ng),rog(ng),pg(ng),rold(ng))
  do kg=1,ng
     Tg(kg)=interp(atm_zmin*1.d3/L0+(dble(kg-m)-0.5d0)*dxg)
  enddo
  do i=1,ix
     Tloc(i,:,:)=Tg(off+i)
  enddo

  !! gravity (code units, -x)
  g=atm_grav*L0/nei_v0**2
  gra=0.d0
  gra(:,:,:,1)=-g

  !! ---- iterate ionisation equilibrium and hydrostatic balance ----
  ones=1.d0
  call nei_p_fullion(ones,Tloc,pf)          !(p/rho of the fully ionised gas)
  vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0
  B_x=0.d0 ; B_y=0.d0 ; B_z=0.d0
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0
  rog=1.d0
  do it=1,200
     !! a = p/rho in each cell of the column (this rank's cells, summed over ranks)
     if(it.eq.1) then
        f=1.d0
     else
        do i=1,ix
           ro_m(i,:,:)=rog(off+i)
        enddo
        P_m=ro_m*pf
        call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
        call nei_set_equilibrium_T(U_m,Tloc)
        if(flag_nei_fb.ge.1) then
           call nei_p_factor(U_m,f)
        else
           f=1.d0
        endif
     endif
     ag=0.d0
     do i=1,ix
        kg=off+i
        !! interior cells; the lowest rank also gives the lower ghosts, the highest the upper ones
        if((i.gt.m .and. i.le.ix-m) .or. (kg.le.m .and. i.le.m) .or. (kg.gt.ng-m .and. i.gt.ix-m)) &
             ag(kg)=pf(i,1,1)*f(i,1,1)
     enddo
     if(flag_mpi.eq.1) call mpi_sum_array(ag,ng)
     !! hydrostatic integration from the first interior cell (density of the profile)
     rold=rog
     klo=m+1
     rog(klo)=interp_n(atm_zmin*1.d3/L0+0.5d0*dxg)/n0
     pg(klo)=ag(klo)*rog(klo)
     do kg=klo+1,ng
        pg(kg)=(pg(kg-1)-0.5d0*g*dxg*rog(kg-1))/(1.d0+0.5d0*g*dxg/ag(kg))
        rog(kg)=pg(kg)/ag(kg)
     enddo
     do kg=klo-1,1,-1
        pg(kg)=(pg(kg+1)+0.5d0*g*dxg*rog(kg+1))/(1.d0-0.5d0*g*dxg/ag(kg))
        rog(kg)=pg(kg)/ag(kg)
     enddo
     change=maxval(abs(rog/rold-1.d0))
     if(it.gt.1 .and. change.lt.1.d-13) exit
  enddo
  if(flag_mpi.eq.0 .or. my_rank.eq.0) then
     print'(a,i4,a,es10.3)',' nei_atmos: hydrostatic + ionisation equilibrium, iterations',it,', last change',change
     print'(a,es11.4,a,es11.4,a)',' nei_atmos: rho(bottom) =',rog(m+1),', rho(top) =',rog(ng-m),' (code units)'
     print'(a,es11.4,a,f8.2,a)',' nei_atmos: gravity (code) =',g,', pressure scale height at the base',&
          ag(m+1)/g*L0/1.d3,' km'
  endif

  !! ---- final state ----
  do i=1,ix
     ro_m(i,:,:)=rog(off+i)
     P_m(i,:,:)=pg(off+i)
  enddo
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  call nei_set_equilibrium_T(U_m,Tloc)
  nei_ic_set=.true.

  !! ---- boundary data ----
  if(allocated(atm_bot)) deallocate(atm_bot)
  allocate(atm_bot(m,size(U_m,4)))
  do i=1,m
     atm_bot(i,:)=U_m(i,1,1,:)
  enddo
  atm_g=g
  atm_vd_amp=atm_vamp*1.d3/nei_v0
  atm_vd_per=atm_period/nei_t0
  atm_vd_ncyc=atm_ncyc
  if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,f8.3,a,f8.2,a,f6.2,a)',' nei_atmos: pulse',atm_vamp,' km/s, period',&
       atm_period,' s, ',atm_ncyc,' periods'

  if(tend.lt.0.0) tend=10.d0*atm_period/nei_t0
  if(dtout.lt.0.0) dtout=tend/20.0d0

contains

  !! T [K] at x (code units), linear in the table, constant outside
  double precision function interp(xc)
    double precision,intent(in)::xc
    double precision::zk,w2
    integer::j
    zk=xc*L0/1.d3
    if(zk.le.zt(1)) then
       interp=Tt(1) ; return
    endif
    if(zk.ge.zt(ntab)) then
       interp=Tt(ntab) ; return
    endif
    do j=1,ntab-1
       if(zk.le.zt(j+1)) exit
    enddo
    w2=(zk-zt(j))/(zt(j+1)-zt(j))
    interp=(1.d0-w2)*Tt(j)+w2*Tt(j+1)
  end function interp

  !! n_H [m^-3] at x (code units), linear in log
  double precision function interp_n(xc)
    double precision,intent(in)::xc
    double precision::zk,w2
    integer::j
    zk=min(max(xc*L0/1.d3,zt(1)),zt(ntab))
    do j=1,ntab-1
       if(zk.le.zt(j+1)) exit
    enddo
    j=min(j,ntab-1)
    w2=(zk-zt(j))/(zt(j+1)-zt(j))
    interp_n=exp((1.d0-w2)*log(nt(j))+w2*log(nt(j+1)))
  end function interp_n

end subroutine nei_atmos
