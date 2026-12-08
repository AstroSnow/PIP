module HC_rot
  use globalvar,only:ix,jx,kx,kapper,dx,dy,dz,dxc,dyc,dzc,gm,margin,ndim,&
       flag_mhd,dt,dt_cnd,nt,hc_split,hc_sch,hc_max,x,y,z,sor_omega,total_iter,&
       neighbor,mpi_siz,total_prc,my_rank,x,y,z,tiny,hc_type,flag_mpi,flag_bnd,hc_tol,hc_sat,hc_gen,&
       safety_cnd,nsub_max,time,pr_lim,ro_lim,flag_cyl,&
       flag_nei,flag_nei_fb,i_tr0,n_tracer,n_levels
  use NEI_rot,only:nei_rho_c
  use scheme_rot,only:cq2pv_hd,pv2cq_hd,cq2pv_mhd,pv2cq_mhd
  use MPI_rot,only:mpi_double_interface
  use boundary_rot,only:PIPbnd,bnd_energy
  implicit none
  include "mpif.h"
  integer,save::n_hc
  integer,save::is,ie,js,je,ks,ke
!  integer,parameter::hc_split=1,hc_sch=2,hc_max=500
  integer,parameter::hc_unit=82
  integer,allocatable,save::di(:),dj(:),dk(:)
  integer ierr,status(6)
  double precision,parameter::epsi=1.0d-5
  !! relative residual of the implicit iterations (setting hc_tol), exponent of the
  !! conductivity in the implicit matrices (hc_type=1: Spitzer 2.5, hc_type=0: 0)
  double precision,save::error=1.0d-5, hc_pow=2.5d0
  !! time step of the implicit matrices (dt, or a stage length) and the saturation factor
  !! of the face conductivities, hc_satf(i,j,k,d) at face i+1/2 (d=1), j+1/2 (d=2), k+1/2 (d=3)
  double precision,save::hc_dt=0.d0
  double precision,allocatable,save::hc_satf(:,:,:,:)
  !! B^2 below which conduction is isotropic (as cal_coef_hc)
  double precision,parameter::hc_bb_iso=1.d-10
contains
  !! Density that sets the heat capacity (NEI equation of state, NEI_rot
  !! nei_rho_c; rho without NEI)
  subroutine hc_rho_c(U,nvar,ro,roc)
    integer,intent(in)::nvar
    double precision,intent(in)::U(ix,jx,kx,nvar),ro(ix,jx,kx)
    double precision,intent(out)::roc(ix,jx,kx)
    call nei_rho_c(U,nvar,ro,roc)
  end subroutine hc_rho_c

  subroutine initialize_HC(flag_hc)
    integer,intent(inout)::flag_hc
    if(flag_hc.eq.0) return

    total_iter=0
    error=hc_tol
    allocate(hc_satf(ix,jx,kx,3)) ; hc_satf=1.d0
    hc_pow=2.5d0
    if(hc_type.eq.0) hc_pow=0.d0
    is=margin(1)+1;ie=ix-margin(1)
    js=margin(2)+1;je=jx-margin(2)        
    ks=margin(3)+1;ke=kx-margin(3)        
    select case(ndim)
    case(1)
       n_hc=3
       allocate(di(n_hc),dj(n_hc),dk(n_hc))
       di=(/0,-1,1/)
       dj=(/0,0,0/)
       dk=(/0,0,0/)
    case(2)
       select case(hc_split)
       case(1)
          n_hc=5
          allocate(di(n_hc),dj(n_hc),dk(n_hc))
          di=(/0,-1,1,0,0/)
          dj=(/0,0,0,-1,1/)
          dk=(/0,0,0,0,0/)
       case(2)
          n_hc=9
          allocate(di(n_hc),dj(n_hc),dk(n_hc))          
          di=(/0,-1, 1, 0,0,-1, 1,-1,1/)
          dj=(/0, 0, 0,-1,1,-1,-1, 1,1/)
          dk=(/0, 0, 0, 0,0, 0, 0, 0,0/)
       end select
    case(3)
       select case(hc_split)
       case(1)
          n_hc=7
          allocate(di(n_hc),dj(n_hc),dk(n_hc))
          di=(/0,-1,1,0,0,0,0/)
          dj=(/0,0,0,-1,1,0,0/)
          dk=(/0,0,0,0,0,-1,1/)
       case(2)
          n_hc=19
          allocate(di(n_hc),dj(n_hc),dk(n_hc))           
          di=(/0,-1,1,0,0,0,0,-1, 1,-1,1,-1, 1,-1,1, 0, 0, 0,0/)
          dj=(/0,0,0,-1,1,0,0,-1,-1, 1,1, 0, 0, 0,0,-1, 1,-1,1/)
          dk=(/0,0,0,0,0,-1,1, 0, 0, 0,0,-1,-1, 1,1,-1,-1, 1,1/)
       end select
    end select
  end subroutine initialize_HC

  !! Matrix M = I - h L(tc) and source S = tc + h C(tc) of the implicit conduction step
  !! for the coefficient temperature tc and step h (C: the explicit cross terms of the
  !! 5-point MHD matrix, else 0), with the saturation factors of tc and the zero-flux
  !! physical boundaries folded in. bx,by,bz: field (zero for HD).
  subroutine hc_build(matrix,source,ro,roc,tc,bx,by,bz,mhd,h)
    integer,intent(in)::mhd
    double precision,intent(in)::ro(ix,jx,kx),roc(ix,jx,kx),tc(ix,jx,kx),h
    double precision,intent(in)::bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision,intent(out)::matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision::b1(ix,jx,kx),b2(ix,jx,kx),b3(ix,jx,kx)
    hc_dt=h
    hc_satf=1.d0
    if(hc_sat.gt.0.d0) call hc_set_satf(ro,tc,bx,by,bz)
    if(ndim.eq.3 .or. hc_gen.ge.1) then
       !! general builder (3D; 1D/2D with hc_gen=1); HD: B=0, isotropic
       call set_matrix_source_gen(matrix,source,roc,tc,bx,by,bz)
       call set_matrix_boundary(matrix)
       return
    endif
    select case(ndim)
    case(1)
       b1=bx ; b2=by ; b3=bz
       if(mhd.ne.1) then
          b1=1.d0 ; b2=0.d0 ; b3=0.d0     !(isotropic)
       endif
       call set_matrix_source_1D(matrix,source,roc,tc,b1,b2,b3)
    case(2)
       if(mhd.eq.1) then
          select case(hc_split)
          case(1)
             call set_matrix_source_MHD2D5(matrix,source,roc,tc,bx,by,bz)
          case(2)
             call set_matrix_source_MHD2D9(matrix,source,roc,tc,bx,by,bz)
          end select
       else
          matrix=0.d0
          call set_matrix_source_2D(matrix,source,roc,tc)
       endif
    case default
       if(my_rank.eq.0) print*,'HC: the implicit conduction solver (hc_integ=1) is not implemented in 3D'
       stop
    end select
    !set boundary condition of matrix (zero flux at physical boundaries)
    call set_matrix_boundary(matrix)
  end subroutine hc_build

  !! Solve matrix x = rhs (x: initial guess in, solution out), counting the iterations
  subroutine hc_solve(matrix,x,rhs)
    double precision,intent(in)::matrix(ix,jx,kx,n_hc)
    double precision,intent(inout)::x(ix,jx,kx),rhs(ix,jx,kx)
    integer count
    select case(hc_sch)
    case(1)
       call SOR(matrix,x,rhs,count)
    case(2)
       call BiCGstab(matrix,x,rhs,count)
    end select
    total_iter=total_iter+count
  end subroutine hc_solve

  !! Primitive variables, heat-capacity density and temperature te = gm p/roc for conduction
  subroutine hc_prim(U,nvar,mhd,ro,vx,vy,vz,pr,bx,by,bz,roc,te)
    integer,intent(in)::nvar,mhd
    double precision,intent(inout)::U(ix,jx,kx,nvar)
    double precision,intent(out)::ro(ix,jx,kx),vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx),pr(ix,jx,kx)
    double precision,intent(out)::bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx),roc(ix,jx,kx),te(ix,jx,kx)
    if(mhd.eq.1) then
       call cq2pv_mhd(ro,vx,vy,vz,pr,bx,by,bz,U)
    else
       call cq2pv_hd(ro,vx,vy,vz,pr,U)
       bx=0.d0 ; by=0.d0 ; bz=0.d0
    endif
    call hc_rho_c(U,nvar,ro,roc)
    te=gm*(pr/roc)
    if(total_prc.ge.2) then
       call mpiBND(roc,2)
       call mpiBND(te,2)
       call mpiBND(bx,2)
       call mpiBND(by,2)
       call mpiBND(bz,2)
       call mpiBND(ro,2)
    endif
  end subroutine hc_prim

  !! Back to the conserved variables with the new temperature (thermal energy changes)
  subroutine hc_back(U,mhd,ro,vx,vy,vz,te,bx,by,bz,roc)
    integer,intent(in)::mhd
    double precision,intent(inout)::U(:,:,:,:)
    double precision,intent(inout)::ro(ix,jx,kx),vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx),te(ix,jx,kx)
    double precision,intent(inout)::bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx),roc(ix,jx,kx)
    double precision::pr(ix,jx,kx)
    pr=(te*roc)/gm
    if(mhd.eq.1) then
       call pv2cq_mhd(ro,vx,vy,vz,pr,bx,by,bz,U)
    else
       call pv2cq_hd(ro,vx,vy,vz,pr,U)
    endif
  end subroutine hc_back

  !! Implicit conduction over dt, backward Euler (hc_order=1, after the MHD step):
  !! (I - dt L(te0)) te = te0 (+ dt C(te0)), coefficients from the start of the step
  subroutine HC(U,nvar,mhd)
    integer,intent(in)::nvar,mhd
    double precision,intent(inout)::U(ix,jx,kx,nvar)
    double precision ro(ix,jx,kx),pr(ix,jx,kx),te(ix,jx,kx),roc(ix,jx,kx)
    double precision vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx)
    double precision bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    call hc_prim(U,nvar,mhd,ro,vx,vy,vz,pr,bx,by,bz,roc,te)
    call hc_build(matrix,source,ro,roc,te,bx,by,bz,mhd,dt)
    call hc_solve(matrix,te,source)
    call hc_back(U,mhd,ro,vx,vy,vz,te,bx,by,bz,roc)
  end subroutine HC

  !! Implicit conduction over h, second order (hc_order=2; called for dt/2 before and
  !! after the MHD step, Strang splitting): TR-BDF2 (Bank et al. 1985), g = 2-sqrt(2),
  !!   T* = T0 + (g h/2)(f(T0) + f(T*)),
  !!   T1 = [T* - (1-g)^2 T0]/(g(2-g)) + h (1-g)/(2-g) f(T1),
  !! f(T) = L(T) T + C(T). Each stage is solved by Picard iteration on the coefficients
  !! (conductivity, saturation, cross terms) at the current iterate: with M, S built at
  !! tc for the stage length hs, M T = rhs + (S - tc), and f(T) = (S - M T)/hs at tc = T.
  !! Every solve conserves the energy (flux form), converged or not.
  subroutine HC_TRBDF2(U,nvar,mhd,h)
    integer,intent(in)::nvar,mhd
    double precision,intent(inout)::U(ix,jx,kx,nvar)
    double precision,intent(in)::h
    double precision ro(ix,jx,kx),pr(ix,jx,kx),te0(ix,jx,kx),roc(ix,jx,kx)
    double precision vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx)
    double precision bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision ta(ix,jx,kx),tb(ix,jx,kx),g
    integer nsub,isub
    logical ok
    integer,save::nwarn=0
    call hc_prim(U,nvar,mhd,ro,vx,vy,vz,pr,bx,by,bz,roc,te0)
    g=2.d0-sqrt(2.d0)
    !! TR-BDF2 in nsub substeps; if a stage gives a non-positive temperature (the
    !! trapezoid stage is not L-stable: undershoots at steep fronts for large steps),
    !! the step is repeated with 2, 4, 8 substeps, then by backward Euler (positive)
    nsub=1
    do
       ta=te0 ; ok=.true.
       do isub=1,nsub
          call trbdf2_step(ta,h/dble(nsub),tb,ok)
          if(.not.ok) exit
          ta=tb
       enddo
       if(ok .or. nsub.ge.8) exit
       nsub=2*nsub
    enddo
    if(.not.ok) then
       if(nwarn.lt.5 .and. my_rank.eq.0) print*,'HC_TRBDF2: no positive solution with 8 substeps, backward Euler'
       nwarn=nwarn+1
       ta=te0
       call hc_build(matrix,source,ro,roc,ta,bx,by,bz,mhd,h)
       call hc_solve(matrix,ta,source)
    endif
    call hc_back(U,mhd,ro,vx,vy,vz,ta,bx,by,bz,roc)

  contains

    !! one TR-BDF2 step over hh from t0 to t1; ok=.false. if a stage is not positive
    subroutine trbdf2_step(t0,hh,t1,ok)
      double precision,intent(in)::t0(ix,jx,kx),hh
      double precision,intent(out)::t1(ix,jx,kx)
      logical,intent(out)::ok
      double precision::f0(ix,jx,kx),ts(ix,jx,kx),rhs(ix,jx,kx),h1,h2
      h1=0.5d0*g*hh
      h2=hh*(1.d0-g)/(2.d0-g)
      !! f(T0)
      call hc_build(matrix,source,ro,roc,t0,bx,by,bz,mhd,h1)
      call hc_matvec(matrix,t0,f0)
      f0(is:ie,js:je,ks:ke)=(source(is:ie,js:je,ks:ke)-f0(is:ie,js:je,ks:ke))/h1
      !! stage 1 (trapezoid)
      rhs=t0
      rhs(is:ie,js:je,ks:ke)=t0(is:ie,js:je,ks:ke)+h1*f0(is:ie,js:je,ks:ke)
      ts=t0
      call hc_picard(ts,rhs,h1,ok)
      t1=ts
      if(.not.ok) return
      !! stage 2 (BDF2)
      rhs=t0
      rhs(is:ie,js:je,ks:ke)=(ts(is:ie,js:je,ks:ke)-(1.d0-g)**2*t0(is:ie,js:je,ks:ke))/(g*(2.d0-g))
      t1=ts
      call hc_picard(t1,rhs,h2,ok)
    end subroutine trbdf2_step

    !! T = rhs + hs f(T) by Picard iteration (T: initial guess in, solution out);
    !! coefficients from max(T,tiny); ok=.false. if T is not positive
    subroutine hc_picard(t,rhs0,hs,ok)
      double precision,intent(inout)::t(ix,jx,kx)
      double precision,intent(in)::rhs0(ix,jx,kx),hs
      logical,intent(out)::ok
      double precision::tc(ix,jx,kx),b(ix,jx,kx),change,tmin
      integer::it
      integer,parameter::itmax=20
      double precision,parameter::ptol=1.d-8
      do it=1,itmax
         tc=max(t,tiny)
         call hc_build(matrix,source,ro,roc,tc,bx,by,bz,mhd,hs)
         b=rhs0
         b(is:ie,js:je,ks:ke)=rhs0(is:ie,js:je,ks:ke)+source(is:ie,js:je,ks:ke)-tc(is:ie,js:je,ks:ke)
         call hc_solve(matrix,t,b)
         call hc_ghost(t)
         change=maxval(abs(t(is:ie,js:je,ks:ke)-tc(is:ie,js:je,ks:ke))/max(abs(tc(is:ie,js:je,ks:ke)),tiny))
         if(total_prc.ge.2) change=mpi_double_interface(change,3)
         !! constant conductivity without cross terms: linear, one solve is exact
         if(hc_type.eq.0 .and. hc_sat.le.0.d0 .and. .not.(ndim.eq.2 .and. mhd.eq.1 .and. hc_split.eq.1)) exit
         if(change.lt.ptol) exit
      enddo
      tmin=minval(t(is:ie,js:je,ks:ke))
      if(total_prc.ge.2) tmin=mpi_double_interface(tmin,1)
      ok=tmin.gt.0.d0
    end subroutine hc_picard

  end subroutine HC_TRBDF2

  !! Saturation factors hc_satf of the explicit flux (cal_hc_flux) for the temperature te
  subroutine hc_set_satf(ro,te,bx,by,bz)
    double precision,intent(in)::ro(ix,jx,kx),te(ix,jx,kx),bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision::coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3),nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3)
    double precision::nbz_int(ix,jx,kx,3),kc(ix,jx,kx),bb(ix,jx,kx),flux(ix,jx,kx,3),tep(ix,jx,kx)
    bb=bx*bx+by*by+bz*bz
    call cal_coef_hc(coef_hc,nbvec,nbx_int,nby_int,nbz_int,bx,by,bz,bb)
    tep=max(te,tiny)
    if(hc_type.eq.1) then
       call cal_kc_spitzer(kc,tep)
    else
       kc=kapper
    endif
    call cal_hc_flux(flux,ro,tep,kc,coef_hc,nbvec,nbx_int,nby_int,nbz_int)
  end subroutine hc_set_satf

  !! y = A v on the interior (stencil offsets di,dj,dk; entry 1 is the diagonal)
  subroutine hc_matvec(matrix,v,y)
    double precision,intent(in)::matrix(ix,jx,kx,n_hc),v(ix,jx,kx)
    double precision,intent(inout)::y(ix,jx,kx)
    integer n
    y(is:ie,js:je,ks:ke)=0.d0
    do n=1,n_hc
       y(is:ie,js:je,ks:ke)=y(is:ie,js:je,ks:ke)+matrix(is:ie,js:je,ks:ke,n)* &
            v(is+di(n):ie+di(n),js+dj(n):je+dj(n),ks+dk(n):ke+dk(n))
    enddo
  end subroutine hc_matvec

  !! Sum of a*b over the interior (all ranks)
  double precision function hc_dot(a,b)
    double precision,intent(in)::a(ix,jx,kx),b(ix,jx,kx)
    hc_dot=sum(a(is:ie,js:je,ks:ke)*b(is:ie,js:je,ks:ke))
    if(total_prc.ge.2) hc_dot=mpi_double_interface(hc_dot,2)
  end function hc_dot

  !! Ghost cells (one layer) of an iterated field: exchange between ranks
  !! (including periodic boundaries across ranks) and periodic copies in the
  !! directions that are not split. Physical boundaries need no ghost values
  !! (zero-flux, folded into the matrix by set_matrix_boundary).
  subroutine hc_ghost(v)
    double precision,intent(inout)::v(ix,jx,kx)
    call hc_wrap(v)
    if(total_prc.ge.2) call mpiBND(v,1)
    call hc_wrap(v)    !(corners of the 9-point stencil)
  end subroutine hc_ghost

  subroutine hc_wrap(v)
    double precision,intent(inout)::v(ix,jx,kx)
    if(mpi_siz(1).le.1 .and. flag_bnd(1).eq.1) then
       v(is-1,:,:)=v(ie,:,:) ; v(ie+1,:,:)=v(is,:,:)
    endif
    if(ndim.ge.2 .and. mpi_siz(2).le.1 .and. flag_bnd(3).eq.1) then
       v(:,js-1,:)=v(:,je,:) ; v(:,je+1,:)=v(:,js,:)
    endif
    if(ndim.ge.3 .and. mpi_siz(3).le.1 .and. flag_bnd(5).eq.1) then
       v(:,:,ks-1)=v(:,:,ke) ; v(:,:,ke+1)=v(:,:,ks)
    endif
  end subroutine hc_wrap

  !! SOR (Gauss-Seidel sweeps; ghost cells refreshed after each sweep, so the
  !! ranks are coupled Jacobi-like across their edges)
  subroutine SOR(matrix,te,source,count)
    integer,intent(inout)::count
    double precision,intent(in)::matrix(ix,jx,kx,n_hc)
    double precision,intent(inout)::te(ix,jx,kx),source(ix,jx,kx)
    double precision residual(ix,jx,kx),r,total_resi,total_source
    integer i,j,k,n
    call hc_ghost(te)
    call hc_matvec(matrix,te,residual)
    residual(is:ie,js:je,ks:ke)=source(is:ie,js:je,ks:ke)-residual(is:ie,js:je,ks:ke)
    total_resi=hc_dot(residual,residual)
    total_source=hc_dot(source,source)
    count=0
    do while(sqrt(total_resi/total_source).gt.error.and.count.le.hc_max)
       total_resi=0.d0
       do k=ks,ke; do j=js,je; do i=is,ie
          r=source(i,j,k)
          do n=1,n_hc
             r=r-matrix(i,j,k,n)*te(i+di(n),j+dj(n),k+dk(n))
          enddo
          te(i,j,k)=te(i,j,k)+sor_omega*r/matrix(i,j,k,1)
          total_resi=total_resi+r*r
       enddo;enddo;enddo
       if(total_prc.ge.2) total_resi=mpi_double_interface(total_resi,2)
       call hc_ghost(te)
       count=count+1
    enddo
  end subroutine SOR

  !! BiCGstab (van der Vorst 1992), serial and MPI: A x = b with x = te, b = source
  subroutine BiCGstab(matrix,te,source,count)
    integer,intent(inout)::count
    double precision,intent(in)::matrix(ix,jx,kx,n_hc)
    double precision,intent(inout)::te(ix,jx,kx),source(ix,jx,kx)
    double precision residual(ix,jx,kx),pk(ix,jx,kx),r0(ix,jx,kx),apk(ix,jx,kx)
    double precision tkp(ix,jx,kx),atk(ix,jx,kx)
    double precision total_resi,total_source,rho0,rho1,alpha,beta,omega,den
    call hc_ghost(te)
    call hc_matvec(matrix,te,residual)
    residual=source-residual
    total_resi=hc_dot(residual,residual)
    total_source=hc_dot(source,source)
    count=0
    r0=residual
    pk=residual
    apk=0.d0 ; tkp=0.d0 ; atk=0.d0
    rho0=hc_dot(r0,residual)
    do while(sqrt(total_resi/total_source).gt.error.and.count.le.hc_max)
       call hc_ghost(pk)
       call hc_matvec(matrix,pk,apk)
       den=hc_dot(r0,apk)
       if(den.eq.0.d0) exit
       alpha=rho0/den
       tkp=residual-alpha*apk
       call hc_ghost(tkp)
       call hc_matvec(matrix,tkp,atk)
       den=hc_dot(atk,atk)
       omega=0.d0
       if(den.gt.0.d0) omega=hc_dot(atk,tkp)/den
       te=te+alpha*pk+omega*tkp
       !(true residual, as before)
       call hc_ghost(te)
       call hc_matvec(matrix,te,residual)
       residual=source-residual
       total_resi=hc_dot(residual,residual)
       count=count+1
       rho1=hc_dot(r0,residual)
       if(omega.eq.0.d0 .or. rho0.eq.0.d0) exit
       beta=rho1/rho0*alpha/omega
       rho0=rho1
       pk=residual+beta*(pk-omega*apk)
    enddo
  end subroutine BiCGstab

  !! Zero-flux (Neumann) physical boundaries: the coefficient of a ghost cell is
  !! moved to the interior cell it mirrors (same offset in the other directions).
  !! Sides with a neighbouring rank or periodic boundaries are left (hc_ghost).
  subroutine set_matrix_boundary(matrix)
    double precision,intent(inout):: matrix(ix,jx,kx,n_hc)
    integer d,side,n,m,sgn,ib
    logical periodic
    do d=1,ndim
       periodic=flag_bnd(2*d-1).eq.1
       do side=0,1
          if(neighbor(2*d-1+side).ne.-1 .or. periodic) cycle
          sgn=2*side-1         !(-1: lower side, +1: upper side)
          do n=1,n_hc
             if(hc_off(n,d).ne.sgn) cycle
             !! entry with the same offsets but 0 in direction d
             do m=1,n_hc
                if(hc_off(m,d).ne.0) cycle
                if(d.ne.1 .and. di(m).ne.di(n)) cycle
                if(d.ne.2 .and. dj(m).ne.dj(n)) cycle
                if(d.ne.3 .and. dk(m).ne.dk(n)) cycle
                exit
             enddo
             select case(d)
             case(1)
                ib=is ; if(side.eq.1) ib=ie
                matrix(ib,:,:,m)=matrix(ib,:,:,m)+matrix(ib,:,:,n) ; matrix(ib,:,:,n)=0.d0
             case(2)
                ib=js ; if(side.eq.1) ib=je
                matrix(:,ib,:,m)=matrix(:,ib,:,m)+matrix(:,ib,:,n) ; matrix(:,ib,:,n)=0.d0
             case(3)
                ib=ks ; if(side.eq.1) ib=ke
                matrix(:,:,ib,m)=matrix(:,:,ib,m)+matrix(:,:,ib,n) ; matrix(:,:,ib,n)=0.d0
             end select
          enddo
       enddo
    enddo
  end subroutine set_matrix_boundary

  !! offset of stencil entry n in direction d
  integer function hc_off(n,d)
    integer,intent(in)::n,d
    select case(d)
    case(1); hc_off=di(n)
    case(2); hc_off=dj(n)
    case default; hc_off=dk(n)
    end select
  end function hc_off

  subroutine test_matrix(matrix,source,te)
    double precision,intent(inout):: matrix(ix,jx,n_hc),source(ix,jx),te(ix,jx)
    double precision eta
    character*2 c_sch
    character*4 c_ome
    integer i,j
    write(c_sch,"(i2.2)")hc_sch
    write(c_ome,"(f4.2)")sor_omega    
    open(hc_unit,file=trim("tmp_hc_"//c_sch//"_"//c_ome//".txt"), &
         status="replace",form="formatted")
    
    eta=-kapper
!    eta=1.5d0
    do j=js,je  
       do i=is,ie
          matrix(i,j,2)=eta*2
          matrix(i,j,3)=eta*2
          matrix(i,j,4)=eta
          matrix(i,j,5)=eta
          matrix(i,j,1)=1.0d0-matrix(i,j,2)-matrix(i,j,3)-matrix(i,j,4)-matrix(i,j,5)     
          source(i,j)=1.0d0+10.0d0*exp(-((x(i)**2)/0.1d0))
          te(i,j)=1.0d0
       enddo
    enddo
  end subroutine test_matrix
  !! 1D: backward Euler for d(te)/dt = gm (gm-1)/roc d/dx (kc_face b_x^2/b^2 d te/dx),
  !! with the face conductivity and field factor of the explicit flux (cal_hc_flux,
  !! cal_coef_hc: harmonic mean of kc, isotropic where b^2 < 1e-10), linearised in kc
  !! General implicit conduction matrix for any dimension (3D: 7-point with hc_split=1,
  !! 19-point with hc_split=2; also 1D/2D with hc_gen=1). Same discretisation as the
  !! 2D matrices: at the face between cell c and its neighbour nb in direction d,
  !!   F = -kf [n_d^2 (T_nb - T_c)/dx_d + sum_{e/=d} n_d n_e (T(c+e)+T(nb+e)-T(c-e)-T(nb-e))/(4 dx_e)],
  !! kf = kapper te_face^hc_pow (times the saturation factor), n the field direction at
  !! the face (isotropic: n = e_d where B^2 < hc_bb_iso); d(te)/dt = gm(gm-1)/roc div(-F).
  !! hc_split=1: transverse (cross) terms explicit in the source; 2: all implicit.
  subroutine set_matrix_source_gen(matrix,source,ro,te,bx,by,bz)
    double precision,intent(inout):: matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision,intent(in)::ro(ix,jx,kx),te(ix,jx,kx),bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision::coef,kf,w,we,bf(3),b2,nv(3),dxn,dxcd,dxe
    integer::i,j,k,d,e,sd,c(3),nb(3),off(3),fl(3),m0
    matrix=0.d0
    source=te
    do k=ks,ke; do j=js,je; do i=is,ie
       c=(/i,j,k/)
       matrix(i,j,k,1)=1.d0     !(M = I - h L)
       coef=gm*(gm-1.d0)*hc_dt*kapper/ro(i,j,k)
       do d=1,ndim
          do sd=-1,1,2
             nb=c ; nb(d)=c(d)+sd
             fl=c ; if(sd.lt.0) fl=nb          !(face index: lower cell)
             kf=(0.5d0*(te(i,j,k)+te(nb(1),nb(2),nb(3))))**hc_pow*hc_satf(fl(1),fl(2),fl(3),d)
             bf(1)=0.5d0*(bx(i,j,k)+bx(nb(1),nb(2),nb(3)))
             bf(2)=0.5d0*(by(i,j,k)+by(nb(1),nb(2),nb(3)))
             bf(3)=0.5d0*(bz(i,j,k)+bz(nb(1),nb(2),nb(3)))
             b2=bf(1)**2+bf(2)**2+bf(3)**2
             if(b2.ge.hc_bb_iso) then
                nv=bf/sqrt(b2)
             else
                nv=0.d0 ; nv(d)=1.d0
             endif
             dxn=hc_dxn(d,fl(d)) ; dxcd=hc_dxc(d,c(d))
             !! normal term (implicit)
             w=coef*kf*nv(d)**2/(dxn*dxcd)
             off=0 ; off(d)=sd
             m0=hc_idx(off)
             matrix(i,j,k,m0)=matrix(i,j,k,m0)-w
             matrix(i,j,k,1)=matrix(i,j,k,1)+w
             !! cross terms
             do e=1,ndim
                if(e.eq.d) cycle
                if(nv(d)*nv(e).eq.0.d0) cycle
                dxe=hc_dxc(e,c(e))
                we=sd*coef*kf*nv(d)*nv(e)/(4.d0*dxe*dxcd)
                if(hc_split.ge.2) then
                   off=0 ; off(e)=1        ; m0=hc_idx(off) ; matrix(i,j,k,m0)=matrix(i,j,k,m0)-we
                   off=0 ; off(e)=-1       ; m0=hc_idx(off) ; matrix(i,j,k,m0)=matrix(i,j,k,m0)+we
                   off=0 ; off(d)=sd ; off(e)=1  ; m0=hc_idx(off) ; matrix(i,j,k,m0)=matrix(i,j,k,m0)-we
                   off=0 ; off(d)=sd ; off(e)=-1 ; m0=hc_idx(off) ; matrix(i,j,k,m0)=matrix(i,j,k,m0)+we
                else
                   source(i,j,k)=source(i,j,k)+we*(hc_te(te,c,e,1,0,0)+hc_te(te,c,e,1,d,sd) &
                        -hc_te(te,c,e,-1,0,0)-hc_te(te,c,e,-1,d,sd))
                endif
             enddo
          enddo
       enddo
    enddo; enddo; enddo
  end subroutine set_matrix_source_gen

  !! te at c + s e_e (+ sd e_d if d>0)
  double precision function hc_te(te,c,e,s,d,sd)
    double precision,intent(in)::te(ix,jx,kx)
    integer,intent(in)::c(3),e,s,d,sd
    integer::p(3)
    p=c ; p(e)=p(e)+s
    if(d.gt.0) p(d)=p(d)+sd
    hc_te=te(p(1),p(2),p(3))
  end function hc_te

  !! stencil entry with offsets off (stop if the stencil does not have it)
  integer function hc_idx(off)
    integer,intent(in)::off(3)
    integer::n
    do n=1,n_hc
       if(di(n).eq.off(1) .and. dj(n).eq.off(2) .and. dk(n).eq.off(3)) then
          hc_idx=n ; return
       endif
    enddo
    print*,'HC: stencil entry not found',off
    stop
  end function hc_idx

  !! distance between the centres of cells l and l+1 in direction d; width of cell l
  double precision function hc_dxn(d,l)
    integer,intent(in)::d,l
    select case(d)
    case(1); hc_dxn=dx(l)
    case(2); hc_dxn=dy(l)
    case default; hc_dxn=dz(l)
    end select
  end function hc_dxn
  double precision function hc_dxc(d,l)
    integer,intent(in)::d,l
    select case(d)
    case(1); hc_dxc=dxc(l)
    case(2); hc_dxc=dyc(l)
    case default; hc_dxc=dzc(l)
    end select
  end function hc_dxc

  subroutine set_matrix_source_1D(matrix,source,ro,te,bx,by,bz)
    double precision,intent(inout):: matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision,intent(in)::ro(ix,jx,kx),te(ix,jx,kx),bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision eta,kc(ix,jx,kx),kf(ix),bxf,byf,bzf,bbf
    integer i
    source=te
    matrix=0.d0
    if(hc_type.eq.1) then
       call cal_kc_spitzer(kc,te)
    else
       kc=kapper
    endif
    !! face i+1/2
    do i=is-1,ie
       kf(i)=2.d0*kc(i+1,1,1)*kc(i,1,1)/max(kc(i+1,1,1)+kc(i,1,1),tiny)
       bxf=0.5d0*(bx(i,1,1)+bx(i+1,1,1)) ; byf=0.5d0*(by(i,1,1)+by(i+1,1,1)) ; bzf=0.5d0*(bz(i,1,1)+bz(i+1,1,1))
       bbf=bxf*bxf+byf*byf+bzf*bzf
       if(bbf.ge.hc_bb_iso) kf(i)=kf(i)*bxf*bxf/bbf
       kf(i)=kf(i)*hc_satf(i,1,1,1)
    enddo
    do i=is,ie
       eta=gm*(gm-1.0d0)*hc_dt/ro(i,1,1)/dxc(i)
       matrix(i,1,1,2)=-eta*kf(i-1)/dx(i-1)
       matrix(i,1,1,3)=-eta*kf(i)/dx(i)
       matrix(i,1,1,1)=1.0d0-matrix(i,1,1,2)-matrix(i,1,1,3)
    enddo
  end subroutine set_matrix_source_1D

  subroutine set_matrix_source_2D(matrix,source,ro,te)
    double precision,intent(inout):: matrix(ix,jx,n_hc),source(ix,jx)   !(kx=1)
    double precision,intent(in)::ro(ix,jx),te(ix,jx)
    double precision eta
    integer i,j
    source=te
    do j=js,je;do i=is,ie
!       eta=dt/(dx(i)*dx(i)*kapper
       eta=kapper*hc_dt*(gm-1.0d0)/ro(i,j)*gm
       matrix(i,j,2)=-eta*(0.5d0*(te(i-1,j)+te(i,j)))**hc_pow*hc_satf(i-1,j,1,1)/(dx(i-1)*dxc(i))
       matrix(i,j,3)=-eta*(0.5d0*(te(i+1,j)+te(i,j)))**hc_pow*hc_satf(i,j,1,1)/(dx(i)*dxc(i))
       matrix(i,j,4)=-eta*(0.5d0*(te(i,j-1)+te(i,j)))**hc_pow*hc_satf(i,j-1,1,2)/(dy(j-1)*dyc(j))
       matrix(i,j,5)=-eta*(0.5d0*(te(i,j+1)+te(i,j)))**hc_pow*hc_satf(i,j,1,2)/(dy(j)*dyc(j))
       matrix(i,j,1)=1.0d0-matrix(i,j,2)-matrix(i,j,3)&
            -matrix(i,j,4)-matrix(i,j,5)
    enddo;enddo
  end subroutine set_matrix_source_2D
  
  subroutine set_matrix_source_MHD2D5(matrix,source,ro,te,bx,by,bz)
    double precision,intent(inout):: matrix(ix,jx,n_hc),source(ix,jx)
    double precision,intent(in)::ro(ix,jx),te(ix,jx)
    double precision,intent(in)::bx(ix,jx),by(ix,jx),bz(ix,jx)
    double precision bypx,bymx,bxpy,bxmy,bxp,byp,bxm,bym,b2n,b2e,b2s,b2w,eta
    double precision cne,cnw,cnn,cns,cte,ctw,ctn,cts,ke,kw,kn,ks2
    integer i,j
    eta=gm*(gm-1.0d0)*hc_dt*kapper
    do j=js,je ; do i=is,ie
       bxp=0.5d0*(bx(i,j)+bx(i+1,j))
       bxm=0.5d0*(bx(i-1,j)+bx(i,j))
       bxpy=0.5d0*(bx(i,j+1)+bx(i,j))
       bxmy=0.5d0*(bx(i,j-1)+bx(i,j))
       bypx=0.5d0*(by(i,j)+by(i+1,j))
       bymx=0.5d0*(by(i,j)+by(i-1,j))
       byp=0.5d0*(by(i,j)+by(i,j+1))
       bym=0.5d0*(by(i,j-1)+by(i,j))
       b2n=byp**2+bxpy**2+((bz(i,j)+bz(i,j+1))/2.0d0)**2
       b2e=bxp**2+bypx**2+((bz(i,j)+bz(i+1,j))/2.0d0)**2
       b2s=bym**2+bxmy**2+((bz(i,j)+bz(i,j-1))/2.0d0)**2
       b2w=bxm**2+bymx**2+((bz(i,j)+bz(i-1,j))/2.0d0)**2
       !! normal (cn) and cross (ct) field factors of each face; isotropic where B^2 is
       !! below hc_bb_iso (as the explicit flux, cal_coef_hc)
       cne=1.d0 ; cte=0.d0 ; cnw=1.d0 ; ctw=0.d0 ; cnn=1.d0 ; ctn=0.d0 ; cns=1.d0 ; cts=0.d0
       if(b2e.ge.hc_bb_iso) then ; cne=bxp**2/b2e ; cte=bxp*bypx/b2e ; endif
       if(b2w.ge.hc_bb_iso) then ; cnw=bxm**2/b2w ; ctw=bxm*bymx/b2w ; endif
       if(b2n.ge.hc_bb_iso) then ; cnn=byp**2/b2n ; ctn=byp*bxpy/b2n ; endif
       if(b2s.ge.hc_bb_iso) then ; cns=bym**2/b2s ; cts=bym*bxmy/b2s ; endif
       !! face conductivities (times the saturation factor)
       ke=((te(i+1,j)+te(i,j))/2.0d0)**hc_pow*hc_satf(i,j,1,1)
       kw=((te(i,j)+te(i-1,j))/2.0d0)**hc_pow*hc_satf(i-1,j,1,1)
       kn=((te(i,j+1)+te(i,j))/2.0d0)**hc_pow*hc_satf(i,j,1,2)
       ks2=((te(i,j)+te(i,j-1))/2.0d0)**hc_pow*hc_satf(i,j-1,1,2)
       source(i,j)=te(i,j)+eta/ro(i,j)/dxc(i)/dyc(j)*(  &
            ke*cte*((te(i,j+1)+te(i+1,j+1)-te(i,j-1)-te(i+1,j-1))/4.0d0)  - &
            kw*ctw*((te(i-1,j+1)+te(i,j+1)-te(i-1,j-1)-te(i,j-1))/4.0d0)  + &
            kn*ctn*((te(i+1,j)+te(i+1,j+1)-te(i-1,j)-te(i-1,j+1))/4.0d0)  - &
            ks2*cts*((te(i+1,j-1)+te(i+1,j)-te(i-1,j-1)-te(i-1,j))/4.0d0))
       matrix(i,j,2)=-eta/(dx(i-1)*dxc(i))/ro(i,j)*kw*cnw
       matrix(i,j,3)=-eta/(dx(i)*dxc(i))/ro(i,j)*ke*cne
       matrix(i,j,4)=-eta/(dy(j-1)*dyc(j))/ro(i,j)*ks2*cns
       matrix(i,j,5)=-eta/(dy(j)*dyc(j))/ro(i,j)*kn*cnn
       matrix(i,j,1)=1.0-(matrix(i,j,2)+matrix(i,j,3)+matrix(i,j,4)+matrix(i,j,5))
    enddo;enddo
  end subroutine set_matrix_source_MHD2D5

  subroutine set_matrix_source_MHD2D9(matrix,source,ro,te,bx,by,bz)
    double precision,intent(inout):: matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision,intent(in)::ro(ix,jx,kx),te(ix,jx,kx)
    double precision,intent(in)::bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision ::bxl,bxr,bxd,bxu,byl,byr,byd,byu,tnorm,nyl,nyr,nyu,nyd
    double precision ::bxxl,bxxr,byyd,byyu,bxyl,bxyr,byxd,byxu,nxl,nxr,nxu,nxd
    double precision ::bzl,bzr,bzd,bzu,res0,eta
    double precision ::te_xm,te_xp,te_ym,te_yp
    double precision ::te_xm25,te_xp25,te_ym25,te_yp25
    integer i,j,k
    !set matrix and source term-----------------------------------------
    source=te
    
    do k=ks,ke;do j=js,je ;do i=is,ie          

       eta=kapper*hc_dt*(gm-1.0d0)/ro(i,j,k)*gm
!       bxl=bx(i-1,j,k) ; bxr=bx(i,j,k)
!       bxd=(bx(i-1,j-1,k)+bx(i,j-1,k)+bx(i-1,j,k)+bx(i,j,k))/4.0d0
!       bxu=(bx(i-1,j,k)+bx(i,j,k)+bx(i-1,j+1,k)+bx(i,j+1,k))/4.0d0

!       byl=(by(i-1,j-1,k)+by(i,j-1,k)+by(i-1,j,k)+by(i,j,k))/4.0d0
!       byr=(by(i,j-1,k)+by(i+1,j-1,k)+by(i,j,k)+by(i+1,j,k))/4.0d0
!       byd=by(i,j-1,k) ; byu=by(i,j,k)
       
       bxl=(bx(i-1,j,k)+bx(i,j,k))/2.0d0
       bxr=(bx(i+1,j,k)+bx(i,j,k))/2.0d0
       bxd=(bx(i,j-1,k)+bx(i,j,k))/2.0d0
       bxu=(bx(i,j+1,k)+bx(i,j,k))/2.0d0

       byl=(by(i-1,j,k)+by(i,j,k))/2.0d0
       byr=(by(i+1,j,k)+by(i,j,k))/2.0d0
       byd=(by(i,j-1,k)+by(i,j,k))/2.0d0
       byu=(by(i,j+1,k)+by(i,j,k))/2.0d0

       bzl=(bz(i-1,j,k)+bz(i,j,k))/2.0d0
       bzr=(bz(i+1,j,k)+bz(i,j,k))/2.0d0
       bzd=(bz(i,j-1,k)+bz(i,j,k))/2.0d0
       bzu=(bz(i,j+1,k)+bz(i,j,k))/2.0d0
       
       nxl=bxl/(max(sqrt(bxl**2+byl**2+bzl**2),epsi))
       nxr=bxr/(max(sqrt(bxr**2+byr**2+bzr**2),epsi))
       nxd=bxd/(max(sqrt(bxd**2+byd**2+bzd**2),epsi))
       nxu=bxu/(max(sqrt(bxu**2+byu**2+bzu**2),epsi))

       nyl=byl/(max(sqrt(bxl**2+byl**2+bzl**2),epsi))
       nyr=byr/(max(sqrt(bxr**2+byr**2+bzr**2),epsi))
       nyd=byd/(max(sqrt(bxd**2+byd**2+bzd**2),epsi))
       nyu=byu/(max(sqrt(bxu**2+byu**2+bzu**2),epsi))   
       !! isotropic where B^2 < hc_bb_iso (as the explicit flux): x-faces n=(1,0), y-faces n=(0,1)
       if(bxl**2+byl**2+bzl**2.lt.hc_bb_iso) then ; nxl=1.d0 ; nyl=0.d0 ; endif
       if(bxr**2+byr**2+bzr**2.lt.hc_bb_iso) then ; nxr=1.d0 ; nyr=0.d0 ; endif
       if(bxd**2+byd**2+bzd**2.lt.hc_bb_iso) then ; nxd=0.d0 ; nyd=1.d0 ; endif
       if(bxu**2+byu**2+bzu**2.lt.hc_bb_iso) then ; nxu=0.d0 ; nyu=1.d0 ; endif

       te_xm=0.5d0*(te(i,j,k)+te(i-1,j,k))
       te_xp=0.5d0*(te(i,j,k)+te(i+1,j,k))
       te_ym=0.5d0*(te(i,j,k)+te(i,j-1,k))
       te_yp=0.5d0*(te(i,j,k)+te(i,j+1,k))
       
       te_xm25=te_xm*te_xm*sqrt(te_xm)
       te_xp25=te_xp*te_xp*sqrt(te_xp)
       te_ym25=te_ym*te_ym*sqrt(te_ym)
       te_yp25=te_yp*te_yp*sqrt(te_yp)
       if(hc_type.eq.0) then   !(constant conductivity)
          te_xm25=1.d0 ; te_xp25=1.d0 ; te_ym25=1.d0 ; te_yp25=1.d0
       endif
       te_xm25=te_xm25*hc_satf(i-1,j,k,1) ; te_xp25=te_xp25*hc_satf(i,j,k,1)
       te_ym25=te_ym25*hc_satf(i,j-1,k,2) ; te_yp25=te_yp25*hc_satf(i,j,k,2)
    
       bxxl=-eta*te_xm25*nxl*nxl/dxc(i)/dx(i-1)
       bxxr=-eta*te_xp25*nxr*nxr/dxc(i)/dx(i)
       byyd=-eta*te_ym25*nyd*nyd/dyc(j)/dy(j-1)
       byyu=-eta*te_yp25*nyu*nyu/dyc(j)/dy(j)

       bxyl=-eta/4.0d0/dxc(i)/dyc(j)*nxl*nyl*te_xm25
       bxyr=-eta/4.0d0/dxc(i)/dyc(j)*nxr*nyr*te_xp25
       byxd=-eta/4.0d0/dxc(i)/dyc(j)*nyd*nxd*te_ym25
       byxu=-eta/4.0d0/dxc(i)/dyc(j)*nyu*nxu*te_yp25

!       bxxl=-eta*(0.5d0*(te(i,j,k)+te(i-1,j,k))* &
!            (0.5d0*(te(i,j,k)+te(i-1,j,k)))* &
!            sqrt(0.5d0*(te(i,j,k)+te(i-1,j,k)))) &
!            *nxl*nxl/dxc(i)/dx(i-1)
!       bxxr=-eta*(0.5d0*(te(i,j,k)+te(i+1,j,k)))**2.5d0*nxr**2/dxc(i)/dx(i)
!       byyd=-eta*(0.5d0*(te(i,j,k)+te(i,j-1,k)))**2.5d0*nyd**2/dyc(j)/dy(j-1)
!       byyu=-eta*(0.5d0*(te(i,j,k)+te(i,j+1,k)))**2.5d0*nyu**2/dyc(j)/dy(j)
       
!       bxyl=-eta/4.0d0/dxc(i)/dyc(j)*nxl*nyl*(0.5d0*(te(i,j,k)+te(i-1,j,k)))**2.5d0
!       bxyr=-eta/4.0d0/dxc(i)/dyc(j)*nxr*nyr*(0.5d0*(te(i,j,k)+te(i+1,j,k)))**2.5d0
!       byxd=-eta/4.0d0/dxc(i)/dyc(j)*nyd*nxd*(0.5d0*(te(i,j,k)+te(i,j-1,k)))**2.5d0
!       byxu=-eta/4.0d0/dxc(i)/dyc(j)*nyu*nxu*(0.5d0*(te(i,j,k)+te(i,j+1,k)))**2.5d0

       matrix(i,j,k,2)=bxxl-(byxu-byxd)
       matrix(i,j,k,3)=bxxr+(byxu-byxd)
       matrix(i,j,k,4)=byyd-(bxyr-bxyl)
       matrix(i,j,k,5)=byyu+(bxyr-bxyl)

       matrix(i,j,k,6)=bxyl+byxd
       matrix(i,j,k,7)=-(bxyr+byxd)
       matrix(i,j,k,8)=-(bxyl+byxu)
       matrix(i,j,k,9)=bxyr+byxu
       matrix(i,j,k,1)=1.0-(matrix(i,j,k,2)+matrix(i,j,k,3)+matrix(i,j,k,4)+matrix(i,j,k,5))

    enddo;enddo;enddo

    !--------------------------------------------------------------------
  end subroutine set_matrix_source_MHD2D9


  subroutine set_matrix_source_MHD2D9_limiter(matrix,source,ro,te,bx,by,bz)
    double precision,intent(inout):: matrix(ix,jx,kx,n_hc),source(ix,jx,kx)
    double precision,intent(in)::ro(ix,jx,kx),te(ix,jx,kx)
    double precision,intent(in)::bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision ::bxl,bxr,bxd,bxu,byl,byr,byd,byu,tnorm,nyl,nyr,nyu,nyd
    double precision ::bxxl,bxxr,byyd,byyu,bxyl,bxyr,byxd,byxu,nxl,nxr,nxu,nxd
    double precision ::bzl,bzr,bzd,bzu,res0,eta
    double precision ::te_xm,te_xp,te_ym,te_yp
    double precision ::te_xm25,te_xp25,te_ym25,te_yp25
    double precision ::lim_l,lim_r,lim_d,lim_u
    double precision ::F_l,F_r,F_d,F_u
    double precision ::F_sat_l,F_sat_r,F_sat_d,F_sat_u
    double precision ::dTdx_l,dTdx_r,dTdx_d,dTdx_u
    double precision ::dTdy_l,dTdy_r,dTdy_d,dTdy_u
    integer i,j,k
    !set matrix and source term-----------------------------------------
    source=te
    
    do k=ks,ke;do j=js,je ;do i=is,ie          

       eta=kapper*dt*(gm-1.0d0)/ro(i,j,k)*gm
       
       bxl=(bx(i-1,j,k)+bx(i,j,k))/2.0d0
       bxr=(bx(i+1,j,k)+bx(i,j,k))/2.0d0
       bxd=(bx(i,j-1,k)+bx(i,j,k))/2.0d0
       bxu=(bx(i,j+1,k)+bx(i,j,k))/2.0d0

       byl=(by(i-1,j,k)+by(i,j,k))/2.0d0
       byr=(by(i+1,j,k)+by(i,j,k))/2.0d0
       byd=(by(i,j-1,k)+by(i,j,k))/2.0d0
       byu=(by(i,j+1,k)+by(i,j,k))/2.0d0

       bzl=(bz(i-1,j,k)+bz(i,j,k))/2.0d0
       bzr=(bz(i+1,j,k)+bz(i,j,k))/2.0d0
       bzd=(bz(i,j-1,k)+bz(i,j,k))/2.0d0
       bzu=(bz(i,j+1,k)+bz(i,j,k))/2.0d0
       
       nxl=bxl/(max(sqrt(bxl**2+byl**2+bzl**2),epsi))
       nxr=bxr/(max(sqrt(bxr**2+byr**2+bzr**2),epsi))
       nxd=bxd/(max(sqrt(bxd**2+byd**2+bzd**2),epsi))
       nxu=bxu/(max(sqrt(bxu**2+byu**2+bzu**2),epsi))

       nyl=byl/(max(sqrt(bxl**2+byl**2+bzl**2),epsi))
       nyr=byr/(max(sqrt(bxr**2+byr**2+bzr**2),epsi))
       nyd=byd/(max(sqrt(bxd**2+byd**2+bzd**2),epsi))
       nyu=byu/(max(sqrt(bxu**2+byu**2+bzu**2),epsi))   

       te_xm=0.5d0*(te(i,j,k)+te(i-1,j,k))
       te_xp=0.5d0*(te(i,j,k)+te(i+1,j,k))
       te_ym=0.5d0*(te(i,j,k)+te(i,j-1,k))
       te_yp=0.5d0*(te(i,j,k)+te(i,j+1,k))
       

!    kc_sat = 5.d0*ro*te*sqrt(te) !! for saturation flux (defined at i,j,k)
       F_sat_l=2.5d0*(ro(i-1,j,k)+ro(i,j,k))*te_xm*sqrt(te_xm)
       F_sat_r=2.5d0*(ro(i+1,j,k)+ro(i,j,k))*te_xp*sqrt(te_xp)
       F_sat_d=2.5d0*(ro(i,j-1,k)+ro(i,j,k))*te_ym*sqrt(te_ym)
       F_sat_u=2.5d0*(ro(i,j+1,k)+ro(i,j,k))*te_yp*sqrt(te_yp)       
       
       te_xm25=te_xm*te_xm*sqrt(te_xm)
       te_xp25=te_xp*te_xp*sqrt(te_xp)
       te_ym25=te_ym*te_ym*sqrt(te_ym)
       te_yp25=te_yp*te_yp*sqrt(te_yp)
       if(hc_type.eq.0) then   !(constant conductivity)
          te_xm25=1.d0 ; te_xp25=1.d0 ; te_ym25=1.d0 ; te_yp25=1.d0
       endif

       dTdx_l=(te(i,j,k)-te(i-1,j,k))/dx(i-1)
       dTdx_r=(te(i+1,j,k)-te(i,j,k))/dx(i)
       dTdx_d=(te(i+1,j-1,k)+te(i+1,j,k)-te(i-1,j-1,k)-te(i-1,j,k))/(4.0d0*dxc(i))
       dTdx_u=(te(i+1,j+1,k)+te(i+1,j,k)-te(i-1,j+1,k)-te(i-1,j,k))/(4.0d0*dxc(i))

       dTdy_l=(te(i-1,j+1,k)+te(i,j+1,k)-te(i-1,j-1,k)-te(i,j-1,k))/(4.0d0*dyc(j))
       dTdy_r=(te(i+1,j+1,k)+te(i,j+1,k)-te(i+1,j-1,k)-te(i,j-1,k))/(4.0d0*dyc(j))
       dTdy_d=(te(i,j,k)-te(i,j-1,k))/dy(j-1)
       dTdy_u=(te(i,j+1,k)-te(i,j,k))/dy(j)
    
       F_l=te_xm25*kapper*sqrt(dTdx_l**2+dTdy_l**2)
       F_r=te_xp25*kapper*sqrt(dTdx_r**2+dTdy_r**2)
       F_d=te_ym25*kapper*sqrt(dTdx_d**2+dTdy_d**2)
       F_u=te_yp25*kapper*sqrt(dTdx_u**2+dTdy_u**2)
       
       lim_l=max(0.0d0,min(1.0d0,1.0d0-0.5d0*F_l/F_sat_l))
       lim_r=max(0.0d0,min(1.0d0,1.0d0-0.5d0*F_r/F_sat_r))
       lim_d=max(0.0d0,min(1.0d0,1.0d0-0.5d0*F_d/F_sat_d))
       lim_u=max(0.0d0,min(1.0d0,1.0d0-0.5d0*F_u/F_sat_u))

       

       F_sat_l=F_sat_l*sign(1.0d0,-nxl*dTdx_l-nyl*dTdy_l)
       F_sat_r=F_sat_r*sign(1.0d0,-nxr*dTdx_r-nyr*dTdy_r)
       F_sat_d=F_sat_d*sign(1.0d0,-nxd*dTdx_d-nyd*dTdy_d)
       F_sat_u=F_sat_u*sign(1.0d0,-nxu*dTdx_u-nyu*dTdy_u)


       source(i,j,k)=source(i,j,k)&
            -dt*(((1.0d0-lim_r)*F_sat_r*nxr-(1.0d0-lim_l)*F_sat_l*nxl)/dxc(i) &
            +((1.0d0-lim_u)*F_sat_u*nyu-(1.0d0-lim_d)*F_sat_d*nyd)/dyc(j))
       

       bxxl=-eta*te_xm25*nxl*nxl/dxc(i)/dx(i-1)*lim_l
       bxxr=-eta*te_xp25*nxr*nxr/dxc(i)/dx(i)*lim_r
       byyd=-eta*te_ym25*nyd*nyd/dyc(j)/dy(j-1)*lim_d
       byyu=-eta*te_yp25*nyu*nyu/dyc(j)/dy(j)*lim_u

       bxyl=-eta/4.0d0/dxc(i)/dyc(j)*nxl*nyl*te_xm25*lim_l
       bxyr=-eta/4.0d0/dxc(i)/dyc(j)*nxr*nyr*te_xp25*lim_r
       byxd=-eta/4.0d0/dxc(i)/dyc(j)*nyd*nxd*te_ym25*lim_d
       byxu=-eta/4.0d0/dxc(i)/dyc(j)*nyu*nxu*te_yp25*lim_u

       matrix(i,j,k,2)=bxxl-(byxu-byxd)
       matrix(i,j,k,3)=bxxr+(byxu-byxd)
       matrix(i,j,k,4)=byyd-(bxyr-bxyl)
       matrix(i,j,k,5)=byyu+(bxyr-bxyl)

       matrix(i,j,k,6)=bxyl+byxd
       matrix(i,j,k,7)=-(bxyr+byxd)
       matrix(i,j,k,8)=-(bxyl+byxu)
       matrix(i,j,k,9)=bxyr+byxu
       matrix(i,j,k,1)=1.0-(matrix(i,j,k,2)+matrix(i,j,k,3)+matrix(i,j,k,4)+matrix(i,j,k,5))

    enddo;enddo;enddo
  
    !--------------------------------------------------------------------
  end subroutine set_matrix_source_MHD2D9_limiter

  
  subroutine mpiBND(var,n_margin)
    integer,intent(in)::n_margin
    double precision,intent(inout)::var(ix,jx,kx)
    double precision recvx(n_margin,jx,kx),sendx(n_margin,jx,kx)
    double precision recvy(ix,n_margin,kx),sendy(ix,n_margin,kx)
    double precision recvz(ix,jx,n_margin),sendz(ix,jx,n_margin)    
    integer nsend,nrecv,xcount,ycount,zcount
    xcount=jx*kx*n_margin
    ycount=ix*kx*n_margin
    zcount=ix*jx*n_margin

    !x-direction
    if(mpi_siz(1).gt.1) then
       !x-plus
       sendx=var(ix-margin(1)-n_margin+1:ix-margin(1),:,:)
       nsend=neighbor(2)
       nrecv=neighbor(1)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null

       call mpi_SendRecv(sendx,xcount,mpi_double_precision,nsend,0, &
            recvx,xcount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)
       if(neighbor(1).ne.-1) then
          var(margin(1)-n_margin+1:margin(1),:,:)=recvx
       endif
       !x-minus
       sendx=var(margin(1)+1:margin(1)+n_margin,:,:)
       nsend=neighbor(1)
       nrecv=neighbor(2)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null
       call mpi_SendRecv(sendx,xcount,mpi_double_precision,nsend,0, &
            recvx,xcount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)
       if(neighbor(2).ne.-1) then
          var(ix-margin(1)+1:ix-margin(1)+n_margin,:,:)=recvx
       endif
    endif
    !y-direction
    if(mpi_siz(2).gt.1) then
       !=============================================================
       !y-plus
       sendy=var(:,jx-margin(2)-n_margin+1:jx-margin(2),:)      
       nsend=neighbor(4)
       nrecv=neighbor(3)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null
       call mpi_SendRecv(sendy,ycount,mpi_double_precision,nsend,0, &
            recvy,ycount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)       
       if(neighbor(3).ne.-1) then          
          var(:,margin(2)-n_margin+1:margin(2),:)=recvy
       endif

       !=============================================================
       !y-minus
       sendy=var(:,margin(2)+1:margin(2)+n_margin,:)
       nsend=neighbor(3)
       nrecv=neighbor(4)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null
       call mpi_SendRecv(sendy,ycount,mpi_double_precision,nsend,0, &
            recvy,ycount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)       
       if(neighbor(4).ne.-1) then
          var(:,jx-margin(2)+1:jx-margin(2)+n_margin,:)=recvy
       endif
    endif
    !for z-direction
    if(mpi_siz(3).gt.1) then
       !=============================================================
       !z-plus
       sendz=var(:,:,kx-margin(3)-n_margin+1:kx-margin(3))
       nsend=neighbor(6)
       nrecv=neighbor(5)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null
       call mpi_SendRecv(sendz,zcount,mpi_double_precision,nsend,0, &
            recvz,zcount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)       
       if(neighbor(5).ne.-1) then
          var(:,:,1+margin(3)-n_margin:margin(3))=recvz(:,:,:)
       endif

       !=============================================================
       !right-boundary of z-direction
       sendz=var(:,:,margin(3)+1:margin(3)+n_margin)
       nsend=neighbor(5)
       nrecv=neighbor(6)       
       if(nsend.eq.-1) nsend=mpi_proc_null
       if(nrecv.eq.-1) nrecv=mpi_proc_null
       call mpi_SendRecv(sendz,zcount,mpi_double_precision,nsend,0, &
            recvz,zcount,mpi_double_precision,nrecv,0,mpi_comm_world,status,ierr)
       
       if(neighbor(6).ne.-1) then
          var(:,:,kx-margin(3)+1:kx-margin(3)+n_margin)=recvz
       endif
    endif
  end subroutine mpiBND

  !! A second-order accurate in time Super Timestepping method
  !! for (anisotropic) heat conduction (Ref: Meyer+2012, MNRS)
  subroutine HC_STS(U,nvar,dt,mhd,flag_sts)
    double precision,intent(inout) :: U(ix,jx,kx,nvar)
    double precision,intent(inout) :: dt
    integer, intent(in) :: nvar,mhd,flag_sts
    integer :: sub,j
    double precision :: tau
    double precision :: sol0(ix,jx,kx),sol1(ix,jx,kx),sol2(ix,jx,kx) &
         ,sol_new(ix,jx,kx)
    double precision, allocatable :: b_sts(:),mu_sts(:),mut_sts(:),nu_sts(:),gmt_sts(:)
    double precision :: bb(ix,jx,kx),vv(ix,jx,kx)
    double precision :: ro(ix,jx,kx),vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx),pr(ix,jx,kx) &
         ,bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx),te(ix,jx,kx),roc(ix,jx,kx)
    double precision :: jd,subd,cond_func0(ix,jx,kx)
    double precision :: coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3)
    double precision :: nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3),nbz_int(ix,jx,kx,3)
    
    select case(mhd)
    case(0) !! HD (isotropic conduction)
       call cq2pv_hd(ro,vx,vy,vz,pr,U)       
       te=gm*(pr/ro)
       bb = 0.d0
       vv = vx**2 + vy**2 + vz**2
       bx = 0.d0; by = 0.d0; bz = 0.d0
    case(1) !! MHD (anisotropic. Switch to isotropic cond when B is very small)
       call cq2pv_mhd(ro,vx,vy,vz,pr,bx,by,bz,U)
       te=gm*(pr/ro)    
       bb = bx**2 + by**2 + bz**2
       vv = vx**2 + vy**2 + vz**2
    end select
    !! heat capacity with NEI feedback (roc=ro otherwise)
    call hc_rho_c(U,nvar,ro,roc)
    if(mhd.eq.1) te=gm*(pr/roc)

    !! calculate the coefficients that depend on the magnetic field    
    call cal_coef_hc(coef_hc,nbvec,nbx_int,nby_int,nbz_int,bx,by,bz,bb)
    
    !! timestep    
    tau = 0.5d0*dt    
    call cal_dt_cnd(dt_cnd,roc,te)
    sub = int(0.5d0 * (sqrt(9.d0+16.d0*tau/dt_cnd)-1.d0) +1.d0) !! +1 is necessary
    if(mod(sub,2)==0) sub = sub + 1
    !! avoid unphysical solutions resulting from
    !! the large difference in size between dt_cnd and dt_mhd
    if(flag_sts .eq. 0 .and. sub .ge. nsub_max) then
       sub = nsub_max
!       dt  = dble(nsub_max) * dt_cnd !! decrease dt_mhd
       tau = 0.25d0*dble(nsub_max*nsub_max+nsub_max-2) * dt_cnd !! Meyer+2012 eq(18)
       dt = 2.d0 * tau !! recalculate dt
    endif
    
    !! Preparation of the coefficients for STS
    allocate(b_sts(0:sub),mu_sts(0:sub),mut_sts(0:sub),nu_sts(0:sub) &
         ,gmt_sts(0:sub))
    b_sts = 0.d0; mu_sts = 0.d0; mut_sts = 0.d0; nu_sts = 0.d0; gmt_sts = 0.d0

    b_sts(0) = 1.d0/3.d0
    b_sts(1) = 1.d0/3.d0
    subd = dble(sub)
    do j = 2,sub
       jd = dble(j)
       b_sts(j) = (jd**2+jd-2.d0)/(2.d0*jd*(jd+1.d0))
    enddo
    mut_sts(1) = 4.d0 / (3.d0*(subd**2+subd-2.d0))
    do j = 2,sub
       jd = dble(j)
       mu_sts(j)  = (2.d0*jd-1.d0)*b_sts(j)/(jd*b_sts(j-1))
       nu_sts(j)  = -(jd-1.d0)*b_sts(j)/(jd*b_sts(j-2))
       mut_sts(j) = (4.d0*(2.d0*jd-1.d0)*b_sts(j)) &
            / (jd*(subd**2+subd-2.d0)*b_sts(j-1))
       gmt_sts(j) = -(1.d0-b_sts(j-1))*mut_sts(j)
    enddo
    
    !! Start subcycle (Total energy is conserved)
    sol0 = U(:,:,:,5)
    j = 1
    cond_func0 = cond_func(sol0,ro,roc,vv,bb,coef_hc,nbvec,nbx_int,nby_int,nbz_int)
    sol1 = sol0 + mut_sts(j) * tau * cond_func0    
    call bnd_energy(sol1)
    
    
    j = 2
    sol2 = mu_sts(j)*sol1 + nu_sts(j)*sol0 &
         + (1.d0-mu_sts(j)-nu_sts(j))*sol0 &
         + mut_sts(j)*tau*cond_func(sol1,ro,roc,vv,bb,coef_hc,nbvec,nbx_int,nby_int,nbz_int) &
         + gmt_sts(j)*tau*cond_func0
    call bnd_energy(sol2)

    do j=3,sub
       sol_new = mu_sts(j)*sol2 + nu_sts(j)*sol1 &
            + (1.d0-mu_sts(j)-nu_sts(j))*sol0 &
            + mut_sts(j)*tau*cond_func(sol2,ro,roc,vv,bb,coef_hc,nbvec,nbx_int,nby_int,nbz_int) &
            + gmt_sts(j)*tau*cond_func0
       call bnd_energy(sol_new)

       sol1 = sol2
       sol2 = sol_new
    enddo

    U(:,:,:,5) = sol_new
    
    deallocate(b_sts,mu_sts,mut_sts,nu_sts,gmt_sts)

    if(flag_sts.eq.0) total_iter = sub
  end subroutine HC_STS



  !! Subcycling
  subroutine HC_SUBCYCLE(U,nvar,dt,mhd)
    double precision,intent(inout) :: U(ix,jx,kx,nvar)
    double precision,intent(inout) :: dt
    integer, intent(in) :: nvar,mhd
    integer :: sub,j
    double precision :: tau,dt_sub
    double precision :: sol0(ix,jx,kx),sol1(ix,jx,kx),sol2(ix,jx,kx) &
         ,sol_new(ix,jx,kx)
    double precision, allocatable :: b_sts(:)
    double precision :: bb(ix,jx,kx),vv(ix,jx,kx)
    double precision :: ro(ix,jx,kx),vx(ix,jx,kx),vy(ix,jx,kx),vz(ix,jx,kx),pr(ix,jx,kx) &
         ,bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx),te(ix,jx,kx),roc(ix,jx,kx)
    double precision :: dummy(ix,jx,kx,nvar)    
    double precision :: coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3)
    double precision :: nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3),nbz_int(ix,jx,kx,3)
    
    select case(mhd)
    case(0) !! HD (isotropic conduction)
       call cq2pv_hd(ro,vx,vy,vz,pr,U)       
       te=gm*(pr/ro)
       bb = 0.d0
       vv = vx**2 + vy**2 + vz**2
       bx = 0.d0; by = 0.d0; bz = 0.d0
    case(1) !! MHD (anisotropic. Switch to isotropic cond when B is very small)
       call cq2pv_mhd(ro,vx,vy,vz,pr,bx,by,bz,U)
       te=gm*(pr/ro)    
       bb = bx**2 + by**2 + bz**2
       vv = vx**2 + vy**2 + vz**2
    end select
    !! heat capacity with NEI feedback (roc=ro otherwise)
    call hc_rho_c(U,nvar,ro,roc)
    if(mhd.eq.1) te=gm*(pr/roc)

    !! calculate the coefficients that depend on the magnetic field    
    call cal_coef_hc(coef_hc,nbvec,nbx_int,nby_int,nbz_int,bx,by,bz,bb)

    call cal_dt_cnd(dt_cnd,roc,te)
    sub = ceiling(dt/dt_cnd)
    !! avoid unphysical solutions resulting from
    !! the large difference in size between dt_cnd and dt_mhd
    if(sub .ge. nsub_max) then
       sub = nsub_max
       dt  = dble(nsub_max) * dt_cnd !! decrease dt_mhd
       tau = dt !! recalculate tau
    endif
    dt_sub = dt/dble(sub)

    !! Start subcycle (Total energy is conserved)
    sol_new = U(:,:,:,5)
    do j=1,sub
       sol_new = sol_new &
            + dt_sub * cond_func(sol_new,ro,roc,vv,bb,coef_hc,nbvec,nbx_int,nby_int,nbz_int)
       call bnd_energy(sol_new)
    enddo

    U(:,:,:,5) = sol_new
    
    total_iter = sub       
  end subroutine HC_SUBCYCLE

  

  subroutine cal_dt_cnd(dt_cnd,ro,te)
    double precision, intent(in) :: ro(ix,jx,kx)
    double precision, intent(inout) :: te(ix,jx,kx)
    double precision, intent(out) :: dt_cnd
    double precision :: kc(ix,jx,kx),kappa0(ix,jx,kx)
    double precision :: gmin,dtq,c_p
    integer :: i,j,k
    
    dt_cnd = 999999.d0
    c_p = 1.d0 / (gm-1.d0)
    
    select case(hc_type)
    case(0) ! Constant-type
       kc(:,:,:) = kapper
    case(1) ! Spitzer-type
       call cal_kc_spitzer(kc,te)
    end select


    kappa0 = kc / c_p / max(ro,tiny)

    do k=margin(3)+1,kx-margin(3)
       do j=margin(2)+1,jx-margin(2)
          do i=margin(1)+1,ix-margin(1)
             gmin=min(dx(i),dy(j),dz(k))
             dtq = safety_cnd * 0.5d0 * gmin**2 / kappa0(i,j,k)
             dt_cnd = min(dt_cnd,dtq)
          enddo
       enddo
    enddo

    if(flag_mpi.eq.1) then
       dt_cnd=mpi_double_interface(dt_cnd,1)
    endif
    
  end subroutine cal_dt_cnd


  subroutine cal_kc_spitzer(kc1,te)
    double precision, intent(in) :: te(ix,jx,kx)
    double precision, intent(out) :: kc1(ix,jx,kx)

    !    kc1 = kapper * te**2.5
    kc1 = kapper * te*te*sqrt(te)    
    
  end subroutine cal_kc_spitzer


  !! Calculate -div F_cond [ Delta dot (kappa_para*Delta_para*T) ]
  !! roc: density setting the heat capacity (hc_rho_c); ro: mass density
  function cond_func(sol,ro,roc,vv,bb,coef_hc,nbvec,nbx_int,nby_int,nbz_int) result(res)
    double precision, intent(in) :: sol(ix,jx,kx) !! total energy
    double precision, intent(in) :: ro(ix,jx,kx),roc(ix,jx,kx),vv(ix,jx,kx),bb(ix,jx,kx) &
         ,coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3)
    double precision, intent(in) :: nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3),nbz_int(ix,jx,kx,3)
    double precision :: res(ix,jx,kx)    
    double precision :: te(ix,jx,kx),kc(ix,jx,kx)
    double precision :: flux_hc(ix,jx,kx,3)
    integer :: i,j,k

    te = gm*(gm-1.d0)/roc*(sol-0.5d0*ro*vv-0.5d0*bb)
    te = max(te,tiny)    

    select case(hc_type)
    case(0) ! Constant-type
       kc = kapper
    case(1) ! Spitzer-type
       call cal_kc_spitzer(kc,te)
    end select
    
    !! NB:
    !! x-component of flux_hc is defined at i+1/2,j,k
    !! y-component of flux_hc is defined at i,j+1/2,k
    !! z-component of flux_hc is defined at i,j,k+1/2
    call cal_hc_flux(flux_hc,ro,te,kc,coef_hc,nbvec,nbx_int,nby_int,nbz_int)

    do k=1,kx; do j=1,jx; do i=2,ix
       res(i,j,k) = - (flux_hc(i,j,k,1)-flux_hc(i-1,j,k,1))/dx(i)
    enddo;enddo;enddo
    if(flag_cyl.eq.1) then
       do k=1,kx; do j=1,jx; do i=2,ix
          res(i,j,k) = res(i,j,k) - 0.5d0*(flux_hc(i-1,j,k,1)+flux_hc(i,j,k,1))/x(i)
       enddo;enddo;enddo
    endif

    if (ndim .ge. 2) then
       do k=1,kx; do j=2,jx; do i=1,ix
          res(i,j,k) = res(i,j,k) - (flux_hc(i,j,k,2)-flux_hc(i,j-1,k,2))/dy(j)
       enddo;enddo;enddo
       if (ndim .ge. 3) then
          do k=2,kx; do j=1,jx; do i=1,ix
             res(i,j,k) = res(i,j,k) - (flux_hc(i,j,k,3)-flux_hc(i,j,k-1,3))/dz(k)
          enddo;enddo;enddo
       endif
    endif
    
  end function cond_func


  !! Currently second-order accurate in space 
  !! Isotropic conduction is used in the region where B is very small or zero
  !! Limiter proposed by Sharma & Hammett 2007 is adopted (minmod is used)
  !! [[ Set upper limit on the heat conduction flux (Ref: Cowie & McKee 1977) ]]
  subroutine cal_hc_flux(flux_hc_net,ro,te,kc,coef_hc,nbvec,nbx_int,nby_int,nbz_int)
    double precision, parameter :: bb_lim = 1d-14
    double precision, intent(inout) :: flux_hc_net(ix,jx,kx,3)
    double precision, intent(in) :: ro(ix,jx,kx),te(ix,jx,kx),kc(ix,jx,kx) &
         ,coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3)
    double precision, intent(in) :: nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3),nbz_int(ix,jx,kx,3)
    double precision :: flux_hc(ix,jx,kx,3)
    double precision :: dtedx(ix,jx,kx),dtedx_ys(ix,jx,kx),dtedx_zs(ix,jx,kx)
    double precision :: dtedy_xs(ix,jx,kx),dtedy(ix,jx,kx),dtedy_zs(ix,jx,kx)
    double precision :: dtedz_xs(ix,jx,kx),dtedz_ys(ix,jx,kx),dtedz(ix,jx,kx)    
    double precision :: kc_xs(ix,jx,kx),kc_ys(ix,jx,kx),kc_zs(ix,jx,kx)
    double precision :: kc_sat(ix,jx,kx)
    double precision :: kc_sat_xs(ix,jx,kx),kc_sat_ys(ix,jx,kx),kc_sat_zs(ix,jx,kx)
    double precision :: ro_xs(ix,jx,kx),ro_ys(ix,jx,kx),ro_zs(ix,jx,kx)
    double precision :: te_xs(ix,jx,kx),te_ys(ix,jx,kx),te_zs(ix,jx,kx)
    double precision :: flux_sat(ix,jx,kx,3),ratio_flux(ix,jx,kx)
    double precision :: sign_sat(ix,jx,kx),coef_sat(ix,jx,kx),g_lim0(ix,jx,kx)
    double precision :: temp1(ix,jx,kx),temp2(ix,jx,kx)
    integer :: i,j,k,n

!    kc_sat = 5.d0*ro*te*sqrt(te) !! for saturation flux (defined at i,j,k)

    !! ndim=1
    !! defined at i+1/2,j,k
    do k=1,kx; do j=1,jx; do i=1,ix-1
       dtedx(i,j,k) = (te(i+1,j,k)-te(i,j,k))/dx(i)
       kc_xs(i,j,k) = 2.d0*kc(i+1,j,k)*kc(i,j,k) &
            /max((kc(i+1,j,k)+kc(i,j,k)),tiny) !! harmonic mean
       ! ro_xs(i,j,k) = 2.d0*ro(i+1,j,k)*ro(i,j,k) &
       !      /max(ro(i+1,j,k)+ro(i,j,k),tiny) !! harmonic mean
       ! te_xs(i,j,k) = 2.d0*te(i+1,j,k)*te(i,j,k) &
       !      /max(te(i+1,j,k)+te(i,j,k),tiny) !! harmonic mean
       ! kc_sat_xs(i,j,k) = 2.d0*kc_sat(i+1,j,k)*kc_sat(i,j,k) &
       !      /max(kc_sat(i+1,j,k)+kc_sat(i,j,k),tiny) !! harmonic mean
    enddo; enddo; enddo

    flux_hc(:,:,:,1) = - kc_xs * coef_hc(:,:,:,1,1) * dtedx !! defined at i+1/2,j,k

    ! !! Preparation to set upper limit
    ! kc_sat_xs = 5.d0*ro_xs*te_xs*sqrt(te_xs)
    ! flux_sat(:,:,:,1) = -kc_sat_xs * nbvec(:,:,:,1) !! defined at i+1/2,j,k
    
    !! ndim=2 or 3
    if (ndim .ge. 2) then
       !! defined at i,j+1/2,k
       do k=1,kx; do j=1,jx-1; do i=1,ix
          dtedy(i,j,k) = (te(i,j+1,k)-te(i,j,k))/dy(j) 
          kc_ys(i,j,k) = 2.d0*kc(i,j+1,k)*kc(i,j,k) &
               /max((kc(i,j+1,k)+kc(i,j,k)),tiny) !! harmonic mean
          ! ro_ys(i,j,k) = 2.d0*ro(i,j+1,k)*ro(i,j,k) &
          !      /max(ro(i,j+1,k)+ro(i,j,k),tiny) !! harmonic mean
          ! te_ys(i,j,k) = 2.d0*te(i,j+1,k)*te(i,j,k) &
          !      /max(te(i,j+1,k)+te(i,j,k),tiny) !! harmonic mean
          ! ! kc_sat_ys(i,j,k) = 2.d0*kc_sat(i,j+1,k)*kc_sat(i,j,k) &
          ! !      /max(kc_sat(i,j+1,k)+kc_sat(i,j,k),tiny) !! harmonic mean
       enddo;enddo;enddo

       !! defined at i+1/2,j,k
       temp1 = 0.d0 ; temp2 = 0.d0
       temp1(:,2:jx,:)      = minmod_two(dtedy(:,1:jx-1,:),dtedy(:,2:jx,:),ix,jx-1,kx)
       temp2(1:ix-1,2:jx,:) = minmod_two(dtedy(2:ix,1:jx-1,:),dtedy(2:ix,2:jx,:),ix-1,jx-1,kx)
       dtedy_xs = minmod_two(temp1,temp2,ix,jx,kx)       
       ! do k=1,kx; do j=2,jx-1; do i=1,ix-1
       !    dtedy_xs(i,j,k) = 0.25d0*( dtedy(i,j,k)   + dtedy(i+1,j,k) &
       !                              +dtedy(i,j-1,k) + dtedy(i+1,j-1,k) )
       ! enddo;enddo;enddo

       !! defined at i,j+1/2,k
       temp1 = 0.d0 ; temp2 = 0.d0
       temp1(2:ix,:,:)      = minmod_two(dtedx(1:ix-1,:,:),dtedx(2:ix,:,:),ix-1,jx,kx)
       temp2(2:ix,1:jx-1,:) = minmod_two(dtedx(1:ix-1,2:jx,:),dtedx(2:ix,2:jx,:),ix-1,jx-1,kx)
       dtedx_ys = minmod_two(temp1,temp2,ix,jx,kx)
       ! do k=1,kx; do j=1,jx-1; do i=2,ix
       !    dtedx_ys(i,j,k) = 0.25d0*( dtedx(i-1,j+1,k) + dtedx(i,j+1,k) &
       !                              +dtedx(i-1,j,k)   + dtedx(i,j,k))
       ! enddo;enddo;enddo
       
       flux_hc(:,:,:,1) = flux_hc(:,:,:,1)     &
            - kc_xs * coef_hc(:,:,:,2,1) * dtedy_xs  !! defined at i+1/2,j,k
       flux_hc(:,:,:,2) = &
            - kc_ys * ( coef_hc(:,:,:,1,2) * dtedx_ys + coef_hc(:,:,:,2,2) * dtedy )   !! defined at i,j+1/2,k
            
       ! !! Preparation to set upper limit
       ! kc_sat_ys = 5.d0*ro_ys*te_ys*sqrt(te_ys)
       ! flux_sat(:,:,:,2) = -kc_sat_ys * nbvec(:,:,:,2)
       
       if (ndim .ge. 3) then
          !! defined at i,j,k+1/2
          do k=1,kx-1
             dtedz(:,:,k) = (te(:,:,k+1)-te(:,:,k))/dz(k) 
             kc_zs(:,:,k) = 2.d0*kc(:,:,k+1)*kc(:,:,k) &
                  /max((kc(:,:,k+1)+kc(:,:,k)),tiny) !! harmonic mean
             ! ro_zs(:,:,k) = 2.d0*ro(:,:,k+1)*ro(:,:,k) &
             !      /max((ro(:,:,k+1)+ro(:,:,k)),tiny) !! harmonic mean
             ! te_zs(:,:,k) = 2.d0*te(:,:,k+1)*te(:,:,k) &
             !      /max((te(:,:,k+1)+te(:,:,k)),tiny) !! harmonic mean
             ! ! kc_sat_zs(:,:,k) = 2.d0*kc_sat(:,:,k+1)*kc_sat(:,:,k) &
             ! !      /max((kc_sat(:,:,k+1)+kc_sat(:,:,k)),tiny) !! harmonic mean
          enddo

          !! defined at i+1/2,j,k
          temp1 = 0.d0 ; temp2 = 0.d0
          temp1(:,:,2:kx)      = minmod_two(dtedz(:,:,1:kx-1),dtedz(:,:,2:kx),ix,jx,kx-1)
          temp2(1:ix-1,:,2:kx) = minmod_two(dtedz(2:ix,:,1:kx-1),dtedz(2:ix,:,2:kx),ix-1,jx,kx-1)
          dtedz_xs = minmod_two(temp1,temp2,ix,jx,kx)
          ! do k=2,kx; do j=1,jx; do i=1,ix-1
          !    dtedz_xs(i,j,k) = 0.25d0*( dtedz(i+1,j,k-1) + dtedz(i+1,j,k) &
          !                              +dtedz(i,j,k-1)   + dtedz(i,j,k))
          ! enddo;enddo;enddo

          !! defined at i,j+1/2,k
          temp1 = 0.d0 ; temp2 = 0.d0
          temp1(:,:,2:kx)      = minmod_two(dtedz(:,:,1:kx-1),dtedz(:,:,2:kx),ix,jx,kx-1)
          temp2(:,1:jx-1,2:kx) = minmod_two(dtedz(:,2:jx,1:kx-1),dtedz(:,2:jx,2:kx),ix,jx-1,kx-1)
          dtedz_ys = minmod_two(temp1,temp2,ix,jx,kx)
          ! do k=2,kx; do j=1,jx; do i=1,ix-1
          !    dtedz_ys(i,j,k) = 0.25d0*( dtedz(i,j+1,k-1) + dtedz(i,j+1,k) &
          !                              +dtedz(i,j,k-1)   + dtedz(i,j,k))
          ! enddo;enddo;enddo

          !! defined at i,j,k+1/2
          temp1 = 0.d0 ; temp2 = 0.d0
          temp1(2:ix,:,:)      = minmod_two(dtedx(1:ix-1,:,:),dtedx(2:ix,:,:),ix-1,jx,kx)
          temp2(2:ix,:,1:kx-1) = minmod_two(dtedx(1:ix-1,:,2:kx),dtedx(2:ix,:,2:kx),ix-1,jx,kx-1)
          dtedx_zs = minmod_two(temp1,temp2,ix,jx,kx)
          ! do k=1,kx-1; do j=1,jx; do i=2,ix
          !    dtedx_zs(i,j,k) = 0.25d0*( dtedx(i-1,j,k)   + dtedx(i,j,k) &
          !                              +dtedx(i-1,j,k+1) + dtedx(i,j,k+1))
          ! enddo;enddo;enddo

          !! defined at i,j,k+1/2
          temp1 = 0.d0 ; temp2 = 0.d0
          temp1(:,2:jx,:)      = minmod_two(dtedy(:,1:jx-1,:),dtedy(:,2:jx,:),ix,jx-1,kx)
          temp2(:,2:jx,1:kx-1) = minmod_two(dtedy(:,1:jx-1,2:kx),dtedy(:,2:jx,2:kx),ix,jx-1,kx-1)
          dtedy_zs = minmod_two(temp1,temp2,ix,jx,kx)
          ! do k=1,kx-1; do j=2,jx; do i=1,ix
          !    dtedy_zs(i,j,k) = 0.25d0*( dtedy(i,j-1,k)   + dtedy(i,j,k) &
          !                              +dtedy(i,j-1,k+1) + dtedy(i,j,k+1))
          ! enddo;enddo;enddo
          
          
          flux_hc(:,:,:,1) = flux_hc(:,:,:,1) &
               - kc_xs * coef_hc(:,:,:,3,1) * dtedz_xs  !! defined at i+1/2,j,k
          flux_hc(:,:,:,2) = flux_hc(:,:,:,2) &
               - kc_ys * coef_hc(:,:,:,3,2) * dtedz_ys  !! defined at i,j+1/2,k
          flux_hc(:,:,:,3) = &
               - kc_zs * ( coef_hc(:,:,:,1,3) * dtedx_zs &
                         + coef_hc(:,:,:,2,3) * dtedy_zs &
                         + coef_hc(:,:,:,3,3) * dtedz ) !! defined at i,j,k+1/2

          ! !! Preparation to set upper limit
          ! kc_sat_zs = 5.d0*ro_zs*te_zs*sqrt(te_zs)
          ! flux_sat(:,:,:,3) = -kc_sat_zs * nbvec(:,:,:,3)
          
       endif
    endif

    ! !! set upper limit
    ! select case(ndim)
    ! case(1)
    !    sign_sat = sign(1.d0,nbx_int(:,:,:,1)*dtedx)
    !    flux_sat(:,:,:,1) = flux_sat(:,:,:,1) * sign_sat
    ! case(2)
    !    sign_sat = sign(1.d0,nbx_int(:,:,:,1)*dtedx &
    !                        +nby_int(:,:,:,1)*dtedy_xs)
    !    flux_sat(:,:,:,1) = flux_sat(:,:,:,1) * sign_sat

    !    sign_sat = sign(1.d0,nbx_int(:,:,:,2)*dtedx_ys &
    !                        +nby_int(:,:,:,2)*dtedy)
    !    flux_sat(:,:,:,2) = flux_sat(:,:,:,2) * sign_sat
    ! case(3)
    !    sign_sat = sign(1.d0,nbx_int(:,:,:,1)*dtedx &
    !                        +nby_int(:,:,:,1)*dtedy_xs &
    !                        +nbz_int(:,:,:,1)*dtedz_xs)          
    !    flux_sat(:,:,:,1) = flux_sat(:,:,:,1) * sign_sat

    !    sign_sat = sign(1.d0,nbx_int(:,:,:,2)*dtedx_ys &
    !                        +nby_int(:,:,:,2)*dtedy &
    !                        +nbz_int(:,:,:,2)*dtedz_ys)          
    !    flux_sat(:,:,:,2) = flux_sat(:,:,:,2) * sign_sat
       
    !    sign_sat = sign(1.d0,nbx_int(:,:,:,3)*dtedx_zs &
    !                        +nby_int(:,:,:,3)*dtedy_zs &
    !                        +nbz_int(:,:,:,3)*dtedz)          
    !    flux_sat(:,:,:,3) = flux_sat(:,:,:,3) * sign_sat
    ! end select

    ! !! NB:
    ! !! Fclas = | Fclas_vec*b_vec | = kc*(b_vec*nabla(T))
    ! !! Fsat  = | Fsat_vec*b_vec |  = 5*rho*Cs^3
    ! !! => Fclas/Fsat = kc*(b_vec*nabla(T)) / ( 5*rho*Cs^3 )
    ! !! The number of the non-zero terms in nabla(T) depends on ndim.    
    ! select case(ndim)
    ! case(1)
    !    !! x-component (defined at i+1/2,j,k)
    !    ratio_flux = abs(kc_xs * nbx_int(:,:,:,1)*dtedx) / kc_sat_xs
    !    g_lim0 = g_lim(ratio_flux) 
    !    flux_hc_net(:,:,:,1) = g_lim0 * flux_hc(:,:,:,1) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,1)
    ! case(2)
    !    !! x-component (defined at i+1/2,j,k)
    !    ratio_flux = abs(kc_xs * ( nbx_int(:,:,:,1)*dtedx &
    !                             + nby_int(:,:,:,1)*dtedy_xs )) &
    !                             / kc_sat_xs
    !    g_lim0 = g_lim(ratio_flux)
    !    flux_hc_net(:,:,:,1) = g_lim0 * flux_hc(:,:,:,1) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,1)
    !    !! y-component (defined at i,j+1/2,k)
    !    ratio_flux = abs(kc_ys * ( nbx_int(:,:,:,2)*dtedx_ys &
    !                             + nby_int(:,:,:,2)*dtedy )) &
    !                             / kc_sat_ys
    !    g_lim0 = g_lim(ratio_flux)
    !    flux_hc_net(:,:,:,2) = g_lim0 * flux_hc(:,:,:,2) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,2)       
    ! case(3)
    !    !! x-component (defined at i+1/2,j,k)
    !    ratio_flux = abs(kc_xs * ( nbx_int(:,:,:,1)*dtedx &
    !                             + nby_int(:,:,:,1)*dtedy_xs &
    !                             + nbz_int(:,:,:,1)*dtedz_xs )) &            
    !                             / kc_sat_xs
    !    g_lim0 = g_lim(ratio_flux)
    !    flux_hc_net(:,:,:,1) = g_lim0 * flux_hc(:,:,:,1) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,1)
    !    !! y-component (defined at i,j+1/2,k)
    !    ratio_flux = abs(kc_ys * ( nbx_int(:,:,:,2)*dtedx_ys &
    !                             + nby_int(:,:,:,2)*dtedy  &
    !                             + nbz_int(:,:,:,2)*dtedz_ys )) &            
    !                             / kc_sat_ys
    !    g_lim0 = g_lim(ratio_flux)
    !    flux_hc_net(:,:,:,2) = g_lim0 * flux_hc(:,:,:,2) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,2)       
    !    !! z-component (defined at i,j,k+1/2)
    !    ratio_flux = abs(kc_zs * ( nbx_int(:,:,:,3)*dtedx_zs &
    !                             + nby_int(:,:,:,3)*dtedy_zs  &
    !                             + nbz_int(:,:,:,3)*dtedz )) &            
    !                             / kc_sat_zs
    !    g_lim0 = g_lim(ratio_flux)
    !    flux_hc_net(:,:,:,3) = g_lim0 * flux_hc(:,:,:,3) &
    !         + (1.d0-g_lim0) * flux_sat(:,:,:,3)       
    ! end select

    !! Saturation (Cowie & McKee 1977, hc_sat = phi > 0): F -> F/(1 + q/q_sat), with q the
    !! field-aligned flux at the face (|grad T| where conduction is isotropic) and
    !!   q_sat = phi 0.4 (2 k T/(pi m_e))^(1/2) n_e k T
    !!         = phi 0.4 sqrt((2/pi)(m_p/m_e) te/(2 gm)) rho te/(2 gm)   (code units,
    !! te = gm p/rho = 2T/T0, n_e = n_H: fully ionised hydrogen). The factors are kept in
    !! hc_satf for the implicit matrices.
    hc_satf=1.d0
    if(hc_sat.gt.0.d0) then
       do n=1,ndim
          select case(n)
          case(1)
             do k=1,kx; do j=1,jx; do i=1,ix-1
                temp1(i,j,k)=0.5d0*(te(i,j,k)+te(i+1,j,k)) ; temp2(i,j,k)=0.5d0*(ro(i,j,k)+ro(i+1,j,k))
             enddo; enddo; enddo
             temp1(ix,:,:)=te(ix,:,:) ; temp2(ix,:,:)=ro(ix,:,:)
             if(ndim.eq.1) then
                ratio_flux=kc_xs*abs(dtedx)
             else
                where(coef_hc(:,:,:,1,1).ge.1.d0)
                   ratio_flux=kc_xs*sqrt(dtedx**2+dtedy_xs**2)
                elsewhere
                   ratio_flux=kc_xs*abs(nbx_int(:,:,:,1)*dtedx+nby_int(:,:,:,1)*dtedy_xs)
                end where
                if(ndim.ge.3) ratio_flux=sqrt(ratio_flux**2+(kc_xs*nbz_int(:,:,:,1)*dtedz_xs)**2)
             endif
          case(2)
             do k=1,kx; do j=1,jx-1; do i=1,ix
                temp1(i,j,k)=0.5d0*(te(i,j,k)+te(i,j+1,k)) ; temp2(i,j,k)=0.5d0*(ro(i,j,k)+ro(i,j+1,k))
             enddo; enddo; enddo
             temp1(:,jx,:)=te(:,jx,:) ; temp2(:,jx,:)=ro(:,jx,:)
             where(coef_hc(:,:,:,2,2).ge.1.d0)
                ratio_flux=kc_ys*sqrt(dtedy**2+dtedx_ys**2)
             elsewhere
                ratio_flux=kc_ys*abs(nbx_int(:,:,:,2)*dtedx_ys+nby_int(:,:,:,2)*dtedy)
             end where
          case(3)
             do k=1,kx-1
                temp1(:,:,k)=0.5d0*(te(:,:,k)+te(:,:,k+1)) ; temp2(:,:,k)=0.5d0*(ro(:,:,k)+ro(:,:,k+1))
             enddo
             temp1(:,:,kx)=te(:,:,kx) ; temp2(:,:,kx)=ro(:,:,kx)
             where(coef_hc(:,:,:,3,3).ge.1.d0)
                ratio_flux=kc_zs*sqrt(dtedz**2+dtedx_zs**2+dtedy_zs**2)
             elsewhere
                ratio_flux=kc_zs*abs(nbx_int(:,:,:,3)*dtedx_zs+nby_int(:,:,:,3)*dtedy_zs+nbz_int(:,:,:,3)*dtedz)
             end where
          end select
          temp1=max(temp1,tiny)
          kc_sat=hc_sat*0.4d0*sqrt(2.d0/acos(-1.d0)*1836.15267343d0*temp1/(2.d0*gm)) &
               *max(temp2,tiny)*temp1/(2.d0*gm)
          hc_satf(:,:,:,n)=1.d0/(1.d0+ratio_flux/kc_sat)
          flux_hc(:,:,:,n)=flux_hc(:,:,:,n)*hc_satf(:,:,:,n)
       enddo
    endif
    flux_hc_net = flux_hc !! for test
    !    flux_hc_net = flux_sat !! for test    
    
  end subroutine cal_hc_flux
  

  function g_lim(ratio) result(res)
    double precision, intent(in) :: ratio(ix,jx,kx)
    double precision :: res(ix,jx,kx)

    res = max(0.d0,min(1.d0,1.d0-0.5d0*ratio))

  end function g_lim


  !! NB:
  !! coef_hc(:,:,:,1:3,1) : defined at i+1/2,j,k
  !! coef_hc(:,:,:,1:3,2) : defined at i,j+1/2,k
  !! coef_hc(:,:,:,1:3,3) : defined at i,j,k+1/2
  !! nbvec(:,:,:,1) : defined at i+1/2,j,k
  !! nbvec(:,:,:,2) : defined at i,j+1/2,k
  !! nbvec(:,:,:,3) : defined at i,j,k+1/2
  subroutine cal_coef_hc(coef_hc,nbvec,nbx_int,nby_int,nbz_int,bx,by,bz,bb)
    double precision, intent(out) :: coef_hc(ix,jx,kx,3,3),nbvec(ix,jx,kx,3)
    double precision, intent(out) :: nbx_int(ix,jx,kx,3),nby_int(ix,jx,kx,3),nbz_int(ix,jx,kx,3)
    double precision, intent(in) :: bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx),bb(ix,jx,kx)
    double precision :: bx_xs(ix,jx,kx),bx_ys(ix,jx,kx),bx_zs(ix,jx,kx)
    double precision :: by_xs(ix,jx,kx),by_ys(ix,jx,kx),by_zs(ix,jx,kx)
    double precision :: bz_xs(ix,jx,kx),bz_ys(ix,jx,kx),bz_zs(ix,jx,kx)
    double precision :: bb_xs(ix,jx,kx),bb_ys(ix,jx,kx),bb_zs(ix,jx,kx)
    double precision :: bbi_xs(ix,jx,kx),bbi_ys(ix,jx,kx),bbi_zs(ix,jx,kx)
    double precision :: rbbi_xs(ix,jx,kx),rbbi_ys(ix,jx,kx),rbbi_zs(ix,jx,kx)    

    double precision, parameter :: bb_lim = 1.d-10
    integer :: i,j,k
    
    !! initialization
    coef_hc = 0.d0 ; nbvec = 0.d0

    !! coefficients for x-component of the conduction flux
    do k=1,kx; do j=1,jx; do i=1,ix-1
       bx_xs(i,j,k) = 0.5d0*(bx(i,j,k)+bx(i+1,j,k))
       by_xs(i,j,k) = 0.5d0*(by(i,j,k)+by(i+1,j,k))
       bz_xs(i,j,k) = 0.5d0*(bz(i,j,k)+bz(i+1,j,k))       
    enddo;enddo;enddo
    bb_xs  = bx_xs*bx_xs+by_xs*by_xs+bz_xs*bz_xs
    bbi_xs = 1.d0/max(bb_xs,tiny)
    rbbi_xs = sqrt(bbi_xs)
    
    coef_hc(:,:,:,1,1) = bx_xs*bx_xs * bbi_xs
    where(bb_xs.lt.bb_lim) coef_hc(:,:,:,1,1) = 1.d0 !! for isotropic conduction
    nbvec(:,:,:,1) = bx_xs * rbbi_xs
    nbx_int(:,:,:,1) = bx_xs * rbbi_xs
    nby_int(:,:,:,1) = by_xs * rbbi_xs
    nbz_int(:,:,:,1) = bz_xs * rbbi_xs
    
    if(ndim.ge.2) then
       do k=1,kx; do j=1,jx-1; do i=1,ix
          bx_ys(i,j,k) = 0.5d0*(bx(i,j,k)+bx(i,j+1,k))
          by_ys(i,j,k) = 0.5d0*(by(i,j,k)+by(i,j+1,k))
          bz_ys(i,j,k) = 0.5d0*(bz(i,j,k)+bz(i,j+1,k))
       enddo;enddo;enddo
       bb_ys = bx_ys*bx_ys + by_ys*by_ys + bz_ys*bz_ys
       bbi_ys= 1.d0/max(bb_ys,tiny)
       rbbi_ys = sqrt(bbi_ys)
       
       coef_hc(:,:,:,2,1) = bx_xs*by_xs * bbi_xs
       coef_hc(:,:,:,1,2) = bx_ys*by_ys * bbi_ys
       coef_hc(:,:,:,2,2) = by_ys*by_ys * bbi_ys
       where(bb_xs.lt.bb_lim) !! for isotropic conduction
          coef_hc(:,:,:,2,1) = 0.d0
       end where
       where(bb_ys.lt.bb_lim) !! for isotropic conduction
          coef_hc(:,:,:,1,2) = 0.d0
          coef_hc(:,:,:,2,2) = 1.d0
       end where
       nbvec(:,:,:,2) = by_ys * rbbi_ys
       nbx_int(:,:,:,2) = bx_ys * rbbi_ys
       nby_int(:,:,:,2) = by_ys * rbbi_ys
       nbz_int(:,:,:,2) = bz_ys * rbbi_ys

       if(ndim.ge.3) then
          do k=1,kx-1
             bx_zs(:,:,k) = 0.5d0*(bx(:,:,k)+bx(:,:,k+1))
             by_zs(:,:,k) = 0.5d0*(by(:,:,k)+by(:,:,k+1))
             bz_zs(:,:,k) = 0.5d0*(bz(:,:,k)+bz(:,:,k+1))
          enddo
          bb_zs = bx_zs*bx_zs + by_zs*by_zs + bz_zs*bz_zs
          bbi_zs= 1.d0/max(bb_zs,tiny)
          rbbi_zs = sqrt(bbi_zs)
          
          coef_hc(:,:,:,3,1) = bx_xs*bz_xs * bbi_xs
          coef_hc(:,:,:,3,2) = by_ys*bz_ys * bbi_ys
          coef_hc(:,:,:,1,3) = bx_zs*bz_zs * bbi_zs
          coef_hc(:,:,:,2,3) = by_zs*bz_zs * bbi_zs
          coef_hc(:,:,:,3,3) = bz_zs*bz_zs * bbi_zs
          where(bb_xs.lt.bb_lim)
             coef_hc(:,:,:,3,1) = 0.d0
          end where
          where(bb_ys.lt.bb_lim)
             coef_hc(:,:,:,3,2) = 0.d0
          end where
          where(bb_zs.lt.bb_lim)
             coef_hc(:,:,:,1,3) = 0.d0
             coef_hc(:,:,:,2,3) = 0.d0
             coef_hc(:,:,:,3,3) = 1.d0
          end where
          nbvec(:,:,:,3) = bz_zs * rbbi_zs
          nbx_int(:,:,:,3) = bx_zs * rbbi_zs
          nby_int(:,:,:,3) = by_zs * rbbi_zs
          nbz_int(:,:,:,3) = bz_zs * rbbi_zs

       endif
    endif
          
  end subroutine cal_coef_hc

  function minmod_two(a,b,ix1,jx1,kx1) result(res)
    double precision,intent(in) :: a(ix1,jx1,kx1),b(ix1,jx1,kx1)
    integer,intent(in) :: ix1,jx1,kx1
    double precision :: res(ix1,jx1,kx1)

    res = sign(1.d0,a)*max(0.d0,min(abs(a),sign(1.d0,a)*b))

  end function minmod_two

  
end module HC_rot
