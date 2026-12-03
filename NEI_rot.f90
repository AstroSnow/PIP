module NEI_rot
!====================================================================
! Non-equilibrium ionisation (NEI) of hydrogen in single-fluid MHD
! (flag_eqs=MHD, flag_nei=1).
!
! Tracers k=1..n_levels are the bound levels of hydrogen and
! k=n_levels+1 the protons, stored as rho*X_k in U_m(:,:,:,i_tr0+k-1)
! (rho*X_k = n_k/n0 in code units). They are advected by the Riemann
! solver (HLL_rot set_tracer_fluxes) and updated here once per time
! step, operator split, by a backward-Euler solve of the level rate
! equations in each cell:
!     (I - h*M) X_new = X_old,  M_ab = R_ba - delta_ab sum_c R_ac
! with R_ab the rate a->b per particle. Collisional rates: Johnson
! (1972) (PIP_rot get_col_ion_coeff); radiative rates with flag_rad>=2
! (PIP_rot get_radrat_fixed). Backward Euler is stable for any h,
! keeps X>=0 and conserves sum X.
!
! flag_nei_fb=0: passive tracers (T from the fully ionised EOS, no
!                energy exchange).
! flag_nei_fb=1: feedback on the plasma
!   - equation of state: p = (1+X_p) n_H k T, so T = T0*Te*2/(1+X_p);
!   - energy: the potential energy E_pot = n_H sum_k X_k eps_k
!     (eps_k = 13.6 eV - E_ion,k for bound levels, 13.6 eV for
!     protons) is exchanged with the thermal energy (U_m(:,:,:,5)), so
!     thermal + potential energy is conserved. E_pot is carried by the
!     advected tracers.
!
! Time integration (nei_order):
!   1: Lie splitting (reactions after the MHD step), backward Euler.
!   2 (default): Strang splitting (dt/2 reactions, MHD step, dt/2
!      reactions; main.f90) with TR-BDF2 for the reactions: second order.
! The reaction stages are implicit in X, T and n_e (damped fixed-point
! iteration); if they do not converge, or with feedback the thermal
! energy would become negative, the step is split into substeps.
!
! Output (flag_nei>=1): tracers nh1..nhN, nhii (rho*X), and diagnostics
! T_nei [K] and ne_nei [m^-3] (nei_diagnostics; not read on restart).
!
! Units (T_norm, n_norm, L_norm in setting.txt):
!   Te  = 0.5*gm*p/rho (get_Te_MHD), T = T0*Te (passive) or
!         T = T0*Te*2/(1+X_p) (feedback)                    [K]
!   n_H = rho * n0                                         [m^-3]
!   n_e = X_p * n_H
!   V0  = sqrt(gm k_B T0 / m_p), t0 = L0/V0                 [m/s], [s]
!   energy density unit n0*m_p*V0^2 = n0*gm*k_B*T0
!
! TODO / future work:
!   - radiative rates (flag_rad>=2): currently the existing optically
!     thin, fixed-T_rad rates (get_radrat_fixed); to be revisited (Lyman
!     continuum optical thickness, photo-heating/cooling energy terms are
!     not in the feedback yet).
!   - heat conduction uses the NEI temperature with feedback (HC_rot
!     hc_rho_c); any new temperature-dependent module must do the same
!     (T from p = (1+x_p) n_H k T). Conductivity is still Spitzer.
!====================================================================
  use globalvar,only:ix,jx,kx,nvar_m,gm,T0,n0,L0,n_levels,n_tracer,i_tr0,&
       flag_nei,flag_nei_fb,nei_order,nei_tab,flag_rad,rad_temp,colrat,radrat,Nexcite,flag_mpi,my_rank,&
       pr_lim
  use PIP_rot,only:get_col_ion_coeff,get_radrat_fixed,expintread
  use Boundary_rot,only:PIPbnd
  implicit none
  private
  public :: initialize_nei,nei_update,nei_set_equilibrium,nei_set_equilibrium_T,&
       nei_diagnostics,nei_rates,nei_complete,nei_dt_pending,&
       nei_t0,nei_v0,nei_T_floor,nei_eps_code

  double precision,parameter :: kboltz=1.380649d-23, m_proton=1.67262192d-27
  double precision,parameter :: eV=1.602176634d-19
  !! Rates are evaluated at T >= nei_T_floor: the collisional tables
  !! (expintcalc/colexp.dat) stop at E/kT=108 (1460 K for the ground state)
  !! and the detailed-balance factor exp(E/kT) overflows at a few hundred K.
  double precision,parameter :: nei_T_floor=1500.d0
  !! fixed-point iteration of the implicit feedback step
  integer,parameter :: fb_itmax=40, fb_undamped=6, fb_maxsub=4096
  double precision,parameter :: fb_tol=1.d-9
  double precision,save :: nei_t0=0.d0, nei_v0=0.d0
  !! Reaction time still owed after the MHD step (Strang splitting with merged
  !! half steps, nei_merge=1): added to the next step's first half step, and
  !! completed by nei_complete before every output and at the end of the run.
  double precision,save :: nei_dt_pending=0.d0
  !! potential energy of each level relative to the ground state, in code
  !! units per unit rho: E_pot(code) = rho * sum_k X_k nei_eps_code(k)
  double precision,allocatable,save :: nei_eps_code(:)
  !! Table of the collisional rates (nei_tab=1): R_ab = n_e*tab_A(a,b,T)
  !! for excitation, de-excitation and ionisation, and n_e^2*tab_A(a,b,T)
  !! for (three-body) recombination a=continuum; interpolated linearly on a
  !! uniform ln T grid from nei_T_floor to tab_Tmax (relative interpolation
  !! error ~ (E/kT dlnT)^2/8: 1e-4 at 1500 K, 7e-6 at 6000 K, below the
  !! numerical noise of the direct evaluation of the ionisation rates).
  integer,parameter :: tab_n=40000
  double precision,parameter :: tab_Tmax=1.d8
  double precision,allocatable,save :: tab_A(:,:,:)
  double precision,save :: tab_lnT0, tab_dlnT

contains

  subroutine initialize_nei
    integer :: nl,k
    double precision :: Eion(5)
    if(flag_nei.le.0) return
    nl=n_levels+1
    nei_v0=sqrt(gm*kboltz*T0/m_proton)
    nei_t0=L0/nei_v0
    !! same level energies as get_col_ion_coeff / IRgetionpot
    Eion=[13.6d0,3.4d0,1.51d0,0.85d0,0.54d0]
    allocate(nei_eps_code(nl))
    do k=1,n_levels
       nei_eps_code(k)=(Eion(1)-Eion(k))*eV/(gm*kboltz*T0)
    enddo
    nei_eps_code(nl)=Eion(1)*eV/(gm*kboltz*T0)
    if(.not.allocated(colrat)) allocate(colrat(ix,jx,kx,nl,nl))
    if(.not.allocated(Nexcite)) allocate(Nexcite(ix,jx,kx,nl))
    if(flag_rad.ge.2 .and. .not.allocated(radrat)) allocate(radrat(ix,jx,kx,nl,nl))
    colrat=0.d0 ; Nexcite=0.d0
    if(flag_rad.ge.2) radrat=0.d0
    call expintread
    if(nei_tab.ge.1) call nei_build_table
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       print*,'NEI hydrogen: levels (bound + continuum) =',nl,' tracers from index',i_tr0
       if(nei_tab.ge.1) then
          print*,'NEI: tabulated collisional rates,',tab_n,' points,',nei_T_floor,' -',tab_Tmax,' K'
       else
          print*,'NEI: collisional rates evaluated directly'
       endif
       print*,'NEI units: T0[K]=',T0,' n0[m^-3]=',n0,' L0[m]=',L0
       print*,'NEI units: V0[m/s]=',nei_v0,' t0[s]=',nei_t0
       if(flag_nei_fb.ge.1) then
          print*,'NEI: feedback on (EOS with X_p, ionisation/excitation energy)'
       else
          print*,'NEI: passive tracers (no feedback)'
       endif
       if(nei_order.ge.2) then
          print*,'NEI: second order in time (Strang splitting, TR-BDF2)'
       else
          print*,'NEI: first order in time (Lie splitting, backward Euler)'
       endif
       if(flag_rad.ge.2) print*,'NEI: radiative rates on, T_rad=',rad_temp
    endif
  end subroutine initialize_nei

  !! Thermal energy density (code units)
  subroutine nei_eth(U,eth)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::eth(ix,jx,kx)
    eth=U(:,:,:,5)-0.5d0*(U(:,:,:,2)**2+U(:,:,:,3)**2+U(:,:,:,4)**2)/U(:,:,:,1) &
         -0.5d0*(U(:,:,:,6)**2+U(:,:,:,7)**2+U(:,:,:,8)**2)
  end subroutine nei_eth

  !! Physical temperature [K] (floored) from the thermal energy density and the
  !! proton fraction (EOS p = (1+x_p) n_H k T with feedback, x_p=1 otherwise)
  subroutine nei_temperature(rho,eth,xp,Tphys)
    double precision,intent(in)::rho(ix,jx,kx),eth(ix,jx,kx),xp(ix,jx,kx)
    double precision,intent(out)::Tphys(ix,jx,kx)
    !! Te = 0.5*gm*p/rho with p=(gm-1)*eth
    Tphys=T0*0.5d0*gm*(gm-1.d0)*eth/rho
    if(flag_nei_fb.ge.1) Tphys=Tphys*2.d0/(1.d0+xp)
    Tphys=max(Tphys,nei_T_floor)
  end subroutine nei_temperature

  !! Diagnostics for output: temperature [K] (not floored; EOS with x_p when
  !! flag_nei_fb>=1, fully ionised otherwise) and electron density x_p n_H [m^-3]
  subroutine nei_diagnostics(U,Tphys,ne)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    double precision::eth(ix,jx,kx),X(ix,jx,kx,n_levels+1)
    call nei_get_X(U,X)
    call nei_eth(U,eth)
    Tphys=T0*0.5d0*gm*(gm-1.d0)*eth/U(:,:,:,1)
    if(flag_nei_fb.ge.1) Tphys=Tphys*2.d0/(1.d0+X(:,:,:,n_levels+1))
    ne=X(:,:,:,n_levels+1)*U(:,:,:,1)*n0
  end subroutine nei_diagnostics

  !! Rates R(a,b) [s^-1] for all cells into colrat (+radrat)
  !! act (optional): only these cells are needed (used by the table path;
  !! the direct evaluation always does the whole grid)
  subroutine nei_rates(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::g1(ix,jx,kx),g2(ix,jx,kx)
    if(nei_tab.ge.1) then
       call nei_rates_table(Tphys,ne,act)
    else
       call get_col_ion_coeff(Tphys,ne,g1,g2)
    endif
    if(flag_rad.ge.2) call get_radrat_fixed(rad_temp,Tphys,Tphys,ne,g1,g2)
  end subroutine nei_rates

  !! Tabulate ln of the collisional rate coefficients (get_col_ion_coeff with
  !! n_e=1: rates per n_e, recombination per n_e^2) on a uniform ln T grid
  subroutine nei_build_table
    double precision::Tarr(ix,jx,kx),ones(ix,jx,kx),g1(ix,jx,kx),g2(ix,jx,kx)
    double precision::lnT(tab_n)
    integer::nl,ncell,n0c,m,i,j,k,c,a,b
    nl=n_levels+1
    allocate(tab_A(nl,nl,tab_n))
    tab_lnT0=log(nei_T_floor)
    tab_dlnT=(log(tab_Tmax)-tab_lnT0)/dble(tab_n-1)
    do m=1,tab_n
       lnT(m)=tab_lnT0+dble(m-1)*tab_dlnT
    enddo
    ones=1.d0
    ncell=ix*jx*kx
    do n0c=1,tab_n,ncell
       !! fill the grid-shaped temperature array with the next ncell table points
       c=0
       do k=1,kx; do j=1,jx; do i=1,ix
          Tarr(i,j,k)=exp(lnT(min(n0c+c,tab_n)))
          c=c+1
       enddo; enddo; enddo
       call get_col_ion_coeff(Tarr,ones,g1,g2)
       c=0
       do k=1,kx; do j=1,jx; do i=1,ix
          m=n0c+c
          if(m.le.tab_n) then
             do a=1,nl; do b=1,nl
                tab_A(a,b,m)=0.d0
                if(a.ne.b) tab_A(a,b,m)=max(colrat(i,j,k,a,b),0.d0)
             enddo; enddo
          endif
          c=c+1
       enddo; enddo; enddo
    enddo
    colrat=0.d0
  end subroutine nei_build_table

  !! Collisional rates into colrat from the table
  subroutine nei_rates_table(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::u,w,fac
    integer::i,j,k,a,b,m,nl
    nl=n_levels+1
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       u=(log(min(max(Tphys(i,j,k),nei_T_floor),tab_Tmax))-tab_lnT0)/tab_dlnT
       m=min(max(int(u)+1,1),tab_n-1)
       w=u-dble(m-1)
       do a=1,nl
          fac=ne(i,j,k)
          if(a.eq.nl) fac=ne(i,j,k)*ne(i,j,k)
          do b=1,nl
             colrat(i,j,k,a,b)=fac*((1.d0-w)*tab_A(a,b,m)+w*tab_A(a,b,m+1))
          enddo
       enddo
    enddo; enddo; enddo
  end subroutine nei_rates_table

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

  !! Potential energy per unit rho (code units): sum_k X_k eps_k
  subroutine nei_epot(X,ep)
    double precision,intent(in)::X(ix,jx,kx,n_levels+1)
    double precision,intent(out)::ep(ix,jx,kx)
    integer::n
    ep=0.d0
    do n=1,n_levels+1
       ep=ep+X(:,:,:,n)*nei_eps_code(n)
    enddo
  end subroutine nei_epot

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

  !! Linear stage in all cells with the rates in colrat: (I - hc*M) X = rhs,
  !! then X clipped at 0 and normalised (sum rhs = 1 and M conserves the sum)
  !! act (optional): only these cells are solved (the others keep X)
  subroutine lin_stage(hc,rhs,X,act)
    double precision,intent(in)::hc,rhs(ix,jx,kx,n_levels+1)
    double precision,intent(inout)::X(ix,jx,kx,n_levels+1)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::R(n_levels+1,n_levels+1),Amat(n_levels+1,n_levels+1),b(n_levels+1)
    integer::i,j,k,a,nl
    nl=n_levels+1
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       call cell_rates(i,j,k,R)
       do a=1,nl
          Amat(a,:)=-hc*R(:,a)
          Amat(a,a)=1.d0+hc*sum(R(a,:))
       enddo
       b=rhs(i,j,k,:)
       call gauss_solve(nl,Amat,b)
       b=max(b,0.d0)
       X(i,j,k,:)=b/sum(b)
    enddo; enddo; enddo
  end subroutine lin_stage

  !! F = M X in all cells with the rates in colrat (code units)
  subroutine rate_apply(X,F)
    double precision,intent(in)::X(ix,jx,kx,n_levels+1)
    double precision,intent(out)::F(ix,jx,kx,n_levels+1)
    double precision::R(n_levels+1,n_levels+1)
    integer::i,j,k,a
    do k=1,kx; do j=1,jx; do i=1,ix
       call cell_rates(i,j,k,R)
       do a=1,n_levels+1
          F(i,j,k,a)=sum(R(:,a)*X(i,j,k,:))-X(i,j,k,a)*sum(R(a,:))
       enddo
    enddo; enddo; enddo
  end subroutine rate_apply

  !! Rates (colrat) for the state X: n_e = x_p n_H and T from the thermal energy
  !! eth = eth0 - rho*(epot(X)-epot0) with feedback, eth = eth0 otherwise.
  !! ok=.false. if the thermal energy would not stay positive.
  subroutine state_rates(X,rho,eth0,ep0,ok,act)
    double precision,intent(in)::X(ix,jx,kx,n_levels+1),rho(ix,jx,kx)
    double precision,intent(in)::eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(out)::ok
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::eth(ix,jx,kx),ep(ix,jx,kx),Tphys(ix,jx,kx)
    integer::nl
    nl=n_levels+1
    ok=.true.
    eth=eth0
    if(flag_nei_fb.ge.1) then
       call nei_epot(X,ep)
       eth=eth0-rho*(ep-ep0)
       if(minval(eth).le.pr_lim/(gm-1.d0)) then
          ok=.false.
          return
       endif
    endif
    call nei_temperature(rho,eth,X(:,:,:,nl),Tphys)
    if(nei_tab.le.0) Nexcite=X   !(only used by the direct rate evaluation)
    call nei_rates(Tphys,X(:,:,:,nl)*rho*n0,act)
  end subroutine state_rates

  !! Implicit stage X = rhs + hc*M(T(X),n_e(X)) X, solved by (damped)
  !! fixed-point iteration on the rates starting from Xguess.
  !! single=.true.: one pass with the rates at Xguess (linearly implicit).
  !! rates_ready (optional): colrat already holds the rates at Xguess.
  subroutine implicit_stage(hc,rhs,Xguess,rho,eth0,ep0,single,X,ok,rates_ready)
    double precision,intent(in)::hc,rhs(ix,jx,kx,n_levels+1),Xguess(ix,jx,kx,n_levels+1)
    double precision,intent(in)::rho(ix,jx,kx),eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(in)::single
    logical,intent(in),optional::rates_ready
    double precision,intent(out)::X(ix,jx,kx,n_levels+1)
    logical,intent(out)::ok
    double precision::Xnew(ix,jx,kx,n_levels+1),change(ix,jx,kx),w
    logical::act(ix,jx,kx)
    integer::it,n
    !! Converged cells drop out of the iteration (act=.false.); with the
    !! direct rate evaluation the rates are still computed on the whole grid.
    X=Xguess
    Xnew=Xguess
    act=.true.
    do it=1,fb_itmax
       ok=.true.
       if(it.gt.1 .or. .not.present(rates_ready)) then
          call state_rates(X,rho,eth0,ep0,ok,act)
       else if(.not.rates_ready) then
          call state_rates(X,rho,eth0,ep0,ok,act)
       endif
       if(.not.ok) return
       call lin_stage(hc,rhs,Xnew,act)
       if(single) then
          X=Xnew
          return
       endif
       change=0.d0
       do n=1,n_levels+1
          where(act) change=max(change,abs(Xnew(:,:,:,n)-X(:,:,:,n))/max(Xnew(:,:,:,n),1.d-6))
       enddo
       w=1.d0
       if(it.gt.fb_undamped) w=0.5d0
       do n=1,n_levels+1
          where(act) X(:,:,:,n)=(1.d0-w)*X(:,:,:,n)+w*Xnew(:,:,:,n)
       enddo
       act=act .and. (change.ge.fb_tol)
       if(.not.any(act)) return
    enddo
    ok=.false.
  end subroutine implicit_stage

  !! Advance the level populations over dt (nei_order=1: call once per step
  !! after the MHD step; nei_order=2: call with dt/2 before and after it).
  !! Substeps are used if a step fails (no convergence, or with feedback a
  !! thermal energy that would become negative).
  subroutine nei_update(U,dt)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::dt
    double precision::Utmp(ix,jx,kx,nvar_m)
    integer::nsub,isub
    logical::ok
    if(flag_nei.le.0) return
    nsub=1
    do
       Utmp=U
       ok=.true.
       do isub=1,nsub
          call nei_step(Utmp,dt/dble(nsub),ok)
          if(.not.ok) exit
       enddo
       if(ok) exit
       nsub=2*nsub
       if(nsub.gt.fb_maxsub) then
          print*,'NEI reaction step failed with',fb_maxsub,' substeps on rank',my_rank
          stop
       endif
    enddo
    U=Utmp
  end subroutine nei_update

  !! Complete the pending reaction half step (before an output or the end)
  subroutine nei_complete(U_h,U_m)
    double precision,intent(inout)::U_h(:,:,:,:),U_m(ix,jx,kx,nvar_m)
    if(flag_nei.le.0 .or. nei_dt_pending.le.0.d0) return
    call nei_update(U_m,nei_dt_pending)
    nei_dt_pending=0.d0
    call PIPbnd(U_h,U_m,0)
  end subroutine nei_complete

  !! One reaction step over h:
  !!  nei_order=1: backward Euler, X1 = X0 + h f(X1)
  !!    (passive: rates at the start state; feedback: fully implicit in X,T,n_e)
  !!  nei_order=2: TR-BDF2 (Bank et al. 1985), L-stable and second order,
  !!    g = 2-sqrt(2):
  !!    X* = X0 + (g h/2) (f(X0) + f(X*))
  !!    X1 = [X* - (1-g)^2 X0]/(g(2-g)) + h (1-g)/(2-g) f(X1)
  !!  f(X) = M(T(X),n_e(X)) X. Both keep sum X = 1. With feedback the thermal
  !!  energy changes by -rho*(epot(X1)-epot(X0)), conserving the total energy.
  subroutine nei_step(U,h,ok)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::h
    logical,intent(out)::ok
    double precision::X0(ix,jx,kx,n_levels+1),Xs(ix,jx,kx,n_levels+1),X1(ix,jx,kx,n_levels+1)
    double precision::rhs(ix,jx,kx,n_levels+1),F0(ix,jx,kx,n_levels+1)
    double precision::eth0(ix,jx,kx),ep0(ix,jx,kx),ep(ix,jx,kx),rho(ix,jx,kx),g
    rho=U(:,:,:,1)
    call nei_get_X(U,X0)
    call nei_eth(U,eth0)
    call nei_epot(X0,ep0)
    if(nei_order.le.1) then
       call implicit_stage(h,X0,X0,rho,eth0,ep0,flag_nei_fb.le.0,X1,ok)
       if(.not.ok) return
    else
       g=2.d0-sqrt(2.d0)
       call state_rates(X0,rho,eth0,ep0,ok)
       if(.not.ok) return
       call rate_apply(X0,F0)
       rhs=X0+0.5d0*g*h*F0
       call implicit_stage(0.5d0*g*h,rhs,X0,rho,eth0,ep0,.false.,Xs,ok,rates_ready=.true.)
       if(.not.ok) return
       rhs=(Xs-(1.d0-g)**2*X0)/(g*(2.d0-g))
       call implicit_stage(h*(1.d0-g)/(2.d0-g),rhs,Xs,rho,eth0,ep0,.false.,X1,ok)
       if(.not.ok) return
    endif
    if(flag_nei_fb.ge.1) then
       call nei_epot(X1,ep)
       if(minval(eth0-rho*(ep-ep0)).le.pr_lim/(gm-1.d0)) then
          ok=.false.
          return
       endif
       U(:,:,:,5)=U(:,:,:,5)-rho*(ep-ep0)
    endif
    call nei_put_X(U,X1)
  end subroutine nei_step

  !! Statistical equilibrium at the local thermal state. With feedback the
  !! temperature from the (fixed) thermal energy depends on x_p and is iterated
  !! with it; the thermal energy itself is not changed.
  subroutine nei_set_equilibrium(U)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision::eth(ix,jx,kx)
    if(flag_nei.le.0) return
    call nei_eth(U,eth)
    call nei_equilibrium_core(U,eth=eth)
  end subroutine nei_set_equilibrium

  !! Statistical equilibrium at a given temperature Tphys [K]
  subroutine nei_set_equilibrium_T(U,Tphys_in)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::Tphys_in(ix,jx,kx)
    if(flag_nei.le.0) return
    call nei_equilibrium_core(U,Tfix=Tphys_in)
  end subroutine nei_set_equilibrium_T

  !! n_e = x_p n_H (and T(x_p) with feedback, given eth) iterated to
  !! self-consistency with a geometric-mean update of x_p.
  subroutine nei_equilibrium_core(U,Tfix,eth)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in),optional::Tfix(ix,jx,kx),eth(ix,jx,kx)
    double precision::Tphys(ix,jx,kx),nH(ix,jx,kx),xp(ix,jx,kx),xp_new(ix,jx,kx)
    double precision::X(ix,jx,kx,n_levels+1)
    double precision::R(n_levels+1,n_levels+1),Amat(n_levels+1,n_levels+1),b(n_levels+1)
    double precision::change
    integer::i,j,k,a,nl,it
    integer,parameter::itmax=500
    nl=n_levels+1
    nH=U(:,:,:,1)*n0
    xp=0.5d0
    do it=1,itmax
       if(present(Tfix)) then
          Tphys=max(Tfix,nei_T_floor)
       else
          call nei_temperature(U(:,:,:,1),eth,xp,Tphys)
       endif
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
  end subroutine nei_equilibrium_core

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
