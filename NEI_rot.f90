module NEI_rot
!====================================================================
! Non-equilibrium ionisation (NEI) of hydrogen as passive tracers in
! single-fluid MHD (flag_eqs=MHD, flag_nei=1).
!
! Tracers k=1..n_levels are the bound levels of hydrogen and
! k=n_levels+1 the protons, stored as rho*X_k in U_m(:,:,:,i_tr0+k-1)
! (rho*X_k = n_k/n0 in code units). They are advected by the Riemann
! solver (HLL_rot set_tracer_fluxes) and updated here once per time
! step, operator split, by a backward-Euler solve of the level rate
! equations in each cell:
!     (I - dt*M) X_new = X_old,  M_ab = R_ba - delta_ab sum_c R_ac
! with R_ab the rate a->b per particle. Collisional rates: Johnson
! (1972) (PIP_rot get_col_ion_coeff); radiative rates with flag_rad>=2
! (PIP_rot get_radrat_fixed). Backward Euler is stable for any dt,
! keeps X>=0 and conserves sum X.
!
! The tracers are passive: the MHD equation of state still assumes
! fully ionised hydrogen, and there is no energy exchange.
!
! Units (T_norm, n_norm, L_norm in setting.txt):
!   T   = T0 * Te,  Te = 0.5*gm*p/rho (get_Te_MHD)          [K]
!   n_H = rho * n0                                         [m^-3]
!   n_e = X_p * n_H   (proton tracer, self-consistent NEI)
!   V0  = sqrt(gm k_B T0 / m_p) (so that T=T0 <=> Te=1),  t0 = L0/V0  [s]
!====================================================================
  use globalvar,only:ix,jx,kx,nvar_m,gm,T0,n0,L0,n_levels,n_tracer,i_tr0,&
       flag_nei,flag_rad,rad_temp,colrat,radrat,Nexcite,flag_mpi,my_rank
  use scheme_rot,only:get_Te_MHD
  use PIP_rot,only:get_col_ion_coeff,get_radrat_fixed,expintread
  implicit none
  private
  public :: initialize_nei,nei_update,nei_set_equilibrium,nei_set_equilibrium_T,&
       nei_t0,nei_v0,nei_T_floor

  double precision,parameter :: kboltz=1.380649d-23, m_proton=1.67262192d-27
  !! Rates are evaluated at T >= nei_T_floor: the collisional tables
  !! (expintcalc/colexp.dat) stop at E/kT=108 (1460 K for the ground state)
  !! and the detailed-balance factor exp(E/kT) overflows at a few hundred K.
  double precision,parameter :: nei_T_floor=1500.d0
  double precision,save :: nei_t0=0.d0, nei_v0=0.d0

contains

  subroutine initialize_nei
    integer :: nl
    if(flag_nei.le.0) return
    nl=n_levels+1
    nei_v0=sqrt(gm*kboltz*T0/m_proton)
    nei_t0=L0/nei_v0
    if(.not.allocated(colrat)) allocate(colrat(ix,jx,kx,nl,nl))
    if(.not.allocated(Nexcite)) allocate(Nexcite(ix,jx,kx,nl))
    if(flag_rad.ge.2 .and. .not.allocated(radrat)) allocate(radrat(ix,jx,kx,nl,nl))
    colrat=0.d0 ; Nexcite=0.d0
    if(flag_rad.ge.2) radrat=0.d0
    call expintread
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       print*,'NEI hydrogen: levels (bound + continuum) =',nl,' tracers from index',i_tr0
       print*,'NEI units: T0[K]=',T0,' n0[m^-3]=',n0,' L0[m]=',L0
       print*,'NEI units: V0[m/s]=',nei_v0,' t0[s]=',nei_t0
       if(flag_rad.ge.2) print*,'NEI: radiative rates on, T_rad=',rad_temp
    endif
  end subroutine initialize_nei

  !! Physical temperature [K] (floored) and hydrogen density [m^-3]
  subroutine nei_phys(U,Tphys,nH)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Tphys(ix,jx,kx),nH(ix,jx,kx)
    call get_Te_MHD(U,Tphys)
    Tphys=max(Tphys*T0,nei_T_floor)
    nH=U(:,:,:,1)*n0
  end subroutine nei_phys

  !! Rates R(a,b) [s^-1] for all cells into colrat (+radrat)
  subroutine nei_rates(Tphys,ne)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    double precision::g1(ix,jx,kx),g2(ix,jx,kx)
    call get_col_ion_coeff(Tphys,ne,g1,g2)
    if(flag_rad.ge.2) call get_radrat_fixed(rad_temp,Tphys,Tphys,ne,g1,g2)
  end subroutine nei_rates

  !! Fractions X from the conserved tracers: clipped at 0, sum normalised to 1
  subroutine nei_get_X(U,X)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::X(ix,jx,kx,n_levels+1)
    double precision::s(ix,jx,kx)
    integer::n
    do n=1,n_levels+1
       X(:,:,:,n)=max(U(:,:,:,i_tr0+n-1),0.d0)
    enddo
    s=sum(X,dim=4)
    do n=1,n_levels+1
       where(s.gt.0.d0)
          X(:,:,:,n)=X(:,:,:,n)/s
       elsewhere
          X(:,:,:,n)=0.d0
       end where
    enddo
    where(s.le.0.d0) X(:,:,:,n_levels+1)=1.d0
  end subroutine nei_get_X

  subroutine nei_put_X(U,X)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::X(ix,jx,kx,n_levels+1)
    integer::n
    do n=1,n_levels+1
       U(:,:,:,i_tr0+n-1)=U(:,:,:,1)*X(:,:,:,n)
    enddo
  end subroutine nei_put_X

  !! Rate matrix of one cell in code units (rates times t0)
  subroutine cell_rates(i,j,k,R)
    integer,intent(in)::i,j,k
    double precision,intent(out)::R(n_levels+1,n_levels+1)
    integer::a
    R=colrat(i,j,k,:,:)
    if(flag_rad.ge.2) R=R+radrat(i,j,k,:,:)
    do a=1,n_levels+1
       R(a,a)=0.d0
    enddo
    R=R*nei_t0
  end subroutine cell_rates

  !! One operator-split step of the level populations (call once per step)
  subroutine nei_update(U,dt)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::dt
    double precision::Tphys(ix,jx,kx),nH(ix,jx,kx),X(ix,jx,kx,n_levels+1)
    double precision::R(n_levels+1,n_levels+1),Amat(n_levels+1,n_levels+1),b(n_levels+1)
    integer::i,j,k,a,nl
    if(flag_nei.le.0) return
    nl=n_levels+1
    call nei_phys(U,Tphys,nH)
    call nei_get_X(U,X)
    Nexcite=X
    call nei_rates(Tphys,X(:,:,:,nl)*nH)
    do k=1,kx; do j=1,jx; do i=1,ix
       call cell_rates(i,j,k,R)
       do a=1,nl
          Amat(a,:)=-dt*R(:,a)
          Amat(a,a)=1.d0+dt*sum(R(a,:))
       enddo
       b=X(i,j,k,:)
       call gauss_solve(nl,Amat,b)
       b=max(b,0.d0)
       X(i,j,k,:)=b/sum(b)
    enddo; enddo; enddo
    call nei_put_X(U,X)
  end subroutine nei_update

  !! Statistical equilibrium at the local temperature and density
  subroutine nei_set_equilibrium(U)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision::Tphys(ix,jx,kx),nH(ix,jx,kx)
    if(flag_nei.le.0) return
    call nei_phys(U,Tphys,nH)
    call nei_set_equilibrium_T(U,Tphys)
  end subroutine nei_set_equilibrium

  !! Statistical equilibrium at a given temperature Tphys [K] (e.g. to start
  !! a relaxation test out of equilibrium). n_e = X_p n_H is iterated to
  !! self-consistency with a geometric-mean update of X_p.
  subroutine nei_set_equilibrium_T(U,Tphys_in)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::Tphys_in(ix,jx,kx)
    double precision::Tphys(ix,jx,kx),nH(ix,jx,kx),xp(ix,jx,kx),xp_new(ix,jx,kx)
    double precision::X(ix,jx,kx,n_levels+1)
    double precision::R(n_levels+1,n_levels+1),Amat(n_levels+1,n_levels+1),b(n_levels+1)
    double precision::change
    integer::i,j,k,a,nl,it
    integer,parameter::itmax=500
    if(flag_nei.le.0) return
    nl=n_levels+1
    Tphys=max(Tphys_in,nei_T_floor)
    nH=U(:,:,:,1)*n0
    xp=0.5d0
    do it=1,itmax
       call nei_rates(Tphys,xp*nH)
       do k=1,kx; do j=1,jx; do i=1,ix
          call cell_rates(i,j,k,R)
          !! steady state sum_b (R_ba - delta_ab sum_c R_ac) X_b = 0, last row: sum X = 1
          do a=1,nl
             Amat(a,:)=R(:,a)
             Amat(a,a)=-sum(R(a,:))
          enddo
          Amat(nl,:)=1.d0
          b=0.d0 ; b(nl)=1.d0
          call gauss_solve(nl,Amat,b)
          b=max(b,0.d0)
          X(i,j,k,:)=b/sum(b)
       enddo; enddo; enddo
       xp_new=max(X(:,:,:,nl),1.d-30)
       change=maxval(abs(log(xp_new/xp)))
       xp=sqrt(xp*xp_new)
       if(change.lt.1.d-12) exit
    enddo
    if(it.gt.itmax .and. (flag_mpi.eq.0 .or. my_rank.eq.0)) &
         print*,'NEI equilibrium: not converged, max |dln x_p| =',change
    Nexcite=X
    call nei_put_X(U,X)
  end subroutine nei_set_equilibrium_T

  !! Solve Amat x = b (small dense system) by Gaussian elimination with
  !! partial pivoting; the solution is returned in b
  subroutine gauss_solve(n,Amat,b)
    integer,intent(in)::n
    double precision,intent(inout)::Amat(n,n),b(n)
    double precision::fac,tmp,row(n)
    integer::ia,ic,ip
    do ic=1,n
       ip=ic
       do ia=ic+1,n
          if(abs(Amat(ia,ic)).gt.abs(Amat(ip,ic))) ip=ia
       enddo
       if(ip.ne.ic) then
          row=Amat(ic,:); Amat(ic,:)=Amat(ip,:); Amat(ip,:)=row
          tmp=b(ic); b(ic)=b(ip); b(ip)=tmp
       endif
       do ia=ic+1,n
          fac=Amat(ia,ic)/Amat(ic,ic)
          Amat(ia,ic:n)=Amat(ia,ic:n)-fac*Amat(ic,ic:n)
          b(ia)=b(ia)-fac*b(ic)
       enddo
    enddo
    do ia=n,1,-1
       b(ia)=(b(ia)-sum(Amat(ia,ia+1:n)*b(ia+1:n)))/Amat(ia,ia)
    enddo
  end subroutine gauss_solve

end module NEI_rot
