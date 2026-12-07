module NEI_rot
!====================================================================
! Non-equilibrium ionisation (NEI) in single-fluid MHD (flag_eqs=MHD,
! flag_nei=1): hydrogen (n_levels bound levels + protons) and, with
! nei_he=1, helium (He I, He II, He III, ground states).
!
! Tracers (U_m(:,:,:,i_tr0:)), stored as rho*fraction within each element:
!   hydrogen  k=1..n_levels bound levels, k=n_levels+1 protons (X_k, sum 1)
!   helium    He I, He II, He III (y_1, y_2, y_3, sum 1), if nei_he=1
! They are advected by the Riemann solver (HLL_rot set_tracer_fluxes, with
! the fractions of each element normalised at the faces) and updated here,
! operator split, by implicit solves of the rate equations of each element
! in each cell:
!     (I - h*M) Z_new = rhs,  M_ab = R_ba - delta_ab sum_c R_ac
! with R_ab the rate a->b per particle. The elements are coupled through
! n_e and T. Rates: hydrogen collisional, Johnson (1972) (PIP_rot
! get_col_ion_coeff; radiative with flag_rad>=2); helium collisional
! ionisation and radiative + dielectronic recombination from CHIANTI 10.0.2
! (table atomic/he_rates.dat, low-density limit; see KNOWN_ISSUES.md).
!
! Composition: A = he_abund = n_He/n_H (helium only with nei_he=1, else 0).
!   n_H = rho*n0 (n_norm is the hydrogen density at rho=1), mass density
!   unit m_p n0 (1+4A). Electrons per H atom q = x_p + A (y_2 + 2 y_3),
!   n_e = q n_H; particles per H atom N = 1 + A + q.
!
! flag_nei_fb=0: passive tracers (T from the fully ionised EOS, N = 2+3A,
!                no energy exchange).
! flag_nei_fb=1: feedback on the plasma
!   - equation of state: p = N n_H k T;
!   - energy: the potential energy (excitation/ionisation energy of H, and
!     24.587 / 54.418 eV for He) is exchanged with the thermal energy
!     (U_m(:,:,:,5)), so thermal + potential energy is conserved; it is
!     carried by the advected tracers.
!   Temperature: T = T0*gm*p/rho*(1+4A)/N (= T0*0.5*gm*p/rho*2/(1+x_p) for
!   hydrogen only).
!
! Time integration (nei_order):
!   1: Lie splitting (reactions after the MHD step), backward Euler.
!   2 (default): Strang splitting (dt/2 reactions, MHD step, dt/2
!      reactions; main.f90) with TR-BDF2 for the reactions: second order.
! The reaction stages are implicit in Z, T and n_e (damped fixed-point
! iteration); if they do not converge, or with feedback the thermal
! energy would become negative, the step is split into substeps.
!
! Output (flag_nei>=1): tracers nh1..nhN, nhii (and he1, he2, he3), as
! rho*fraction, and diagnostics T_nei [K] and ne_nei [m^-3]
! (nei_diagnostics; not read on restart).
!
! Units (T_norm, n_norm, L_norm in setting.txt):
!   V0 = sqrt(gm k_B T0 / m_p), t0 = L0/V0                  [m/s], [s]
!   energy density unit n0*(1+4A)*m_p*V0^2 = n0*(1+4A)*gm*k_B*T0
!
! TODO / future work:
!   - radiative rates (flag_rad>=2): currently the existing optically
!     thin, fixed-T_rad rates for hydrogen (get_radrat_fixed); to be
!     revisited (Lyman continuum optical thickness, photo-heating/cooling
!     energy terms are not in the feedback yet).
!   - heat conduction uses the NEI temperature (HC_rot hc_rho_c); any new
!     temperature-dependent module must do the same. Conductivity is
!     still Spitzer.
!====================================================================
  use globalvar,only:ix,jx,kx,nvar_m,gm,T0,n0,L0,n_levels,n_tracer,i_tr0,&
       flag_nei,flag_nei_fb,nei_order,nei_tab,flag_rad,rad_temp,colrat,radrat,Nexcite,flag_mpi,my_rank,&
       pr_lim,nei_he,he_abund
  use PIP_rot,only:get_col_ion_coeff,get_radrat_fixed,expintread
  use Boundary_rot,only:PIPbnd
  implicit none
  private
  public :: initialize_nei,nei_update,nei_set_equilibrium,nei_set_equilibrium_T,&
       nei_diagnostics,nei_rates,nei_complete,nei_dt_pending,nei_electrons_per_H,&
       nei_t0,nei_v0,nei_T_floor,nei_eps_code

  double precision,parameter :: kboltz=1.380649d-23, m_proton=1.67262192d-27
  double precision,parameter :: eV=1.602176634d-19
  !! helium ionisation energies [eV] (He I -> He II, He II -> He III)
  double precision,parameter :: chi_he1=24.587d0, chi_he2=54.418d0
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
  !! state vector: hydrogen 1..nh, helium nh+1..nh+3 (nz = nh or nh+3)
  integer,save :: nh=0, nz=0
  logical,save :: he_on=.false.
  double precision,save :: abund=0.d0
  !! potential energy of each state relative to the neutral ground state, in
  !! code units per unit rho: E_pot(code) = rho * sum_k Z_k nei_eps_code(k)
  double precision,allocatable,save :: nei_eps_code(:)
  !! Table of the hydrogen collisional rates (nei_tab=1): R_ab = n_e*tab_A(a,b,T)
  !! for excitation, de-excitation and ionisation, and n_e^2*tab_A(a,b,T)
  !! for (three-body) recombination a=continuum; interpolated linearly on a
  !! uniform ln T grid from nei_T_floor to tab_Tmax (relative interpolation
  !! error ~ (E/kT dlnT)^2/8: 1e-4 at 1500 K, 7e-6 at 6000 K, below the
  !! numerical noise of the direct evaluation of the ionisation rates).
  integer,parameter :: tab_n=40000
  double precision,parameter :: tab_Tmax=1.d8
  double precision,allocatable,save :: tab_A(:,:,:)
  double precision,save :: tab_lnT0, tab_dlnT
  !! Helium rate table (atomic/he_rates.dat): log10 of the rate coefficients
  !! [m^3 s^-1] S1, S2 (ionisation), A2, A3 (recombination) on a uniform
  !! log10 T grid; interpolated linearly in log10 T.
  integer,save :: he_n=0
  double precision,save :: he_lgT0, he_dlgT
  double precision,allocatable,save :: he_lg(:,:)
  !! helium rates per particle [s^-1] in each cell: 1 He I->II, 2 He II->III,
  !! 3 He II->I, 4 He III->II
  double precision,allocatable,save :: herat(:,:,:,:)

contains

  subroutine initialize_nei
    integer :: k
    double precision :: Eion(5)
    if(flag_nei.le.0) return
    nh=n_levels+1
    he_on=(nei_he.ge.1)
    nz=nh
    abund=0.d0
    if(he_on) then
       nz=nh+3
       abund=he_abund
    endif
    nei_v0=sqrt(gm*kboltz*T0/m_proton)
    nei_t0=L0/nei_v0
    !! same level energies as get_col_ion_coeff / IRgetionpot
    Eion=[13.6d0,3.4d0,1.51d0,0.85d0,0.54d0]
    allocate(nei_eps_code(nz))
    do k=1,n_levels
       nei_eps_code(k)=(Eion(1)-Eion(k))*eV/(gm*kboltz*T0)
    enddo
    nei_eps_code(nh)=Eion(1)*eV/(gm*kboltz*T0)
    if(he_on) then
       !! per unit rho: hydrogen weighted by 1/(1+4A), helium by A/(1+4A)
       nei_eps_code(1:nh)=nei_eps_code(1:nh)/(1.d0+4.d0*abund)
       nei_eps_code(nh+1)=0.d0
       nei_eps_code(nh+2)=chi_he1*eV/(gm*kboltz*T0)*abund/(1.d0+4.d0*abund)
       nei_eps_code(nh+3)=(chi_he1+chi_he2)*eV/(gm*kboltz*T0)*abund/(1.d0+4.d0*abund)
       allocate(herat(ix,jx,kx,4))
       herat=0.d0
       call nei_read_he_table
    endif
    if(.not.allocated(colrat)) allocate(colrat(ix,jx,kx,nh,nh))
    if(.not.allocated(Nexcite)) allocate(Nexcite(ix,jx,kx,nh))
    if(flag_rad.ge.2 .and. .not.allocated(radrat)) allocate(radrat(ix,jx,kx,nh,nh))
    colrat=0.d0 ; Nexcite=0.d0
    if(flag_rad.ge.2) radrat=0.d0
    call expintread
    if(nei_tab.ge.1) call nei_build_table
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       print*,'NEI hydrogen: levels (bound + continuum) =',nh,' tracers from index',i_tr0
       if(he_on) print*,'NEI helium: He I, He II, He III, tracers from index',i_tr0+nh,&
            ' n_He/n_H =',abund,' rate table points',he_n
       if(nei_tab.ge.1) then
          print*,'NEI: tabulated collisional rates,',tab_n,' points,',nei_T_floor,' -',tab_Tmax,' K'
       else
          print*,'NEI: collisional rates evaluated directly'
       endif
       print*,'NEI units: T0[K]=',T0,' n0[m^-3]=',n0,' L0[m]=',L0
       print*,'NEI units: V0[m/s]=',nei_v0,' t0[s]=',nei_t0
       if(flag_nei_fb.ge.1) then
          print*,'NEI: feedback on (EOS with the ionisation state, ionisation/excitation energy)'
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

  !! Read atomic/he_rates.dat (comment lines start with '#'; first data line:
  !! number of points, log10 T of the first point, step in log10 T)
  subroutine nei_read_he_table
    character(len=256) :: line
    double precision :: v(5)
    integer :: u,m,ios
    open(newunit=u,file='atomic/he_rates.dat',status='old',action='read',iostat=ios)
    if(ios.ne.0) then
       print*,'NEI helium: cannot open atomic/he_rates.dat (needed with nei_he=1)'
       stop
    endif
    do
       read(u,'(a)') line
       if(line(1:1).ne.'#' .and. len_trim(line).gt.0) exit
    enddo
    read(line,*) he_n,he_lgT0,he_dlgT
    allocate(he_lg(4,he_n))
    m=0
    do while(m.lt.he_n)
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) then
          print*,'NEI helium: atomic/he_rates.dat ends after',m,' of',he_n,' points'
          stop
       endif
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       read(line,*) v
       m=m+1
       !! cm^3 s^-1 -> m^3 s^-1, log10 (floored)
       he_lg(:,m)=log10(max(v(2:5)*1.d-6,1.d-300))
    enddo
    close(u)
  end subroutine nei_read_he_table

  !! Helium rates per particle [s^-1] into herat
  subroutine nei_he_rates(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::u,w
    integer::i,j,k,m
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       u=(log10(max(Tphys(i,j,k),1.d0))-he_lgT0)/he_dlgT
       u=min(max(u,0.d0),dble(he_n-1))
       m=min(int(u)+1,he_n-1)
       w=u-dble(m-1)
       herat(i,j,k,:)=ne(i,j,k)*10.d0**((1.d0-w)*he_lg(:,m)+w*he_lg(:,m+1))
    enddo; enddo; enddo
  end subroutine nei_he_rates

  !! Thermal energy density (code units)
  subroutine nei_eth(U,eth)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::eth(ix,jx,kx)
    eth=U(:,:,:,5)-0.5d0*(U(:,:,:,2)**2+U(:,:,:,3)**2+U(:,:,:,4)**2)/U(:,:,:,1) &
         -0.5d0*(U(:,:,:,6)**2+U(:,:,:,7)**2+U(:,:,:,8)**2)
  end subroutine nei_eth

  !! Electrons per hydrogen atom q = x_p + A (y_2 + 2 y_3) of the state Z
  subroutine nei_q(Z,q)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    double precision,intent(out)::q(ix,jx,kx)
    q=Z(:,:,:,nh)
    if(he_on) q=q+abund*(Z(:,:,:,nh+2)+2.d0*Z(:,:,:,nh+3))
  end subroutine nei_q

  !! Temperature [K] (not floored) from the thermal energy density and the
  !! electrons per H atom q: T = T0*gm*p/rho*(1+4A)/N with N = 1+A+q (feedback)
  !! or 2+3A (passive). Hydrogen only: T0*0.5*gm*p/rho (*2/(1+x_p)).
  subroutine nei_T_raw(rho,eth,q,Tphys)
    double precision,intent(in)::rho(ix,jx,kx),eth(ix,jx,kx),q(ix,jx,kx)
    double precision,intent(out)::Tphys(ix,jx,kx)
    if(he_on) then
       if(flag_nei_fb.ge.1) then
          Tphys=T0*gm*(gm-1.d0)*eth/rho*(1.d0+4.d0*abund)/(1.d0+abund+q)
       else
          Tphys=T0*gm*(gm-1.d0)*eth/rho*(1.d0+4.d0*abund)/(2.d0+3.d0*abund)
       endif
    else
       !! Te = 0.5*gm*p/rho with p=(gm-1)*eth
       Tphys=T0*0.5d0*gm*(gm-1.d0)*eth/rho
       if(flag_nei_fb.ge.1) Tphys=Tphys*2.d0/(1.d0+q)
    endif
  end subroutine nei_T_raw

  !! Temperature for the rates (floored at nei_T_floor)
  subroutine nei_temperature(rho,eth,q,Tphys)
    double precision,intent(in)::rho(ix,jx,kx),eth(ix,jx,kx),q(ix,jx,kx)
    double precision,intent(out)::Tphys(ix,jx,kx)
    call nei_T_raw(rho,eth,q,Tphys)
    Tphys=max(Tphys,nei_T_floor)
  end subroutine nei_temperature

  !! Electrons per H atom from the conserved tracers (for initial conditions)
  subroutine nei_electrons_per_H(U,q)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::q(ix,jx,kx)
    double precision::Z(ix,jx,kx,nz)
    call nei_get_X(U,Z)
    call nei_q(Z,q)
  end subroutine nei_electrons_per_H

  !! Diagnostics for output: temperature [K] (not floored; EOS with the
  !! ionisation state when flag_nei_fb>=1, fully ionised otherwise) and
  !! electron density q n_H [m^-3]
  subroutine nei_diagnostics(U,Tphys,ne)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    double precision::eth(ix,jx,kx),Z(ix,jx,kx,nz),q(ix,jx,kx)
    call nei_get_X(U,Z)
    call nei_q(Z,q)
    call nei_eth(U,eth)
    call nei_T_raw(U(:,:,:,1),eth,q,Tphys)
    ne=q*U(:,:,:,1)*n0
  end subroutine nei_diagnostics

  !! Rates R(a,b) [s^-1] for all cells into colrat (+radrat) and herat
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
    if(he_on) call nei_he_rates(Tphys,ne,act)
  end subroutine nei_rates

  !! Tabulate the hydrogen collisional rate coefficients (get_col_ion_coeff with
  !! n_e=1: rates per n_e, recombination per n_e^2) on a uniform ln T grid
  subroutine nei_build_table
    double precision::Tarr(ix,jx,kx),ones(ix,jx,kx),g1(ix,jx,kx),g2(ix,jx,kx)
    double precision::lnT(tab_n)
    integer::ncell,n0c,m,i,j,k,c,a,b
    allocate(tab_A(nh,nh,tab_n))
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
             do a=1,nh; do b=1,nh
                tab_A(a,b,m)=0.d0
                if(a.ne.b) tab_A(a,b,m)=max(colrat(i,j,k,a,b),0.d0)
             enddo; enddo
          endif
          c=c+1
       enddo; enddo; enddo
    enddo
    colrat=0.d0
  end subroutine nei_build_table

  !! Hydrogen collisional rates into colrat from the table
  subroutine nei_rates_table(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::u,w,fac
    integer::i,j,k,a,b,m
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       u=(log(min(max(Tphys(i,j,k),nei_T_floor),tab_Tmax))-tab_lnT0)/tab_dlnT
       m=min(max(int(u)+1,1),tab_n-1)
       w=u-dble(m-1)
       do a=1,nh
          fac=ne(i,j,k)
          if(a.eq.nh) fac=ne(i,j,k)*ne(i,j,k)
          do b=1,nh
             colrat(i,j,k,a,b)=fac*((1.d0-w)*tab_A(a,b,m)+w*tab_A(a,b,m+1))
          enddo
       enddo
    enddo; enddo; enddo
  end subroutine nei_rates_table

  !! Fractions from the conserved tracers: clipped at 0, normalised to 1
  !! within each element
  subroutine nei_get_X(U,Z)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Z(ix,jx,kx,nz)
    double precision::s(ix,jx,kx)
    integer::n
    do n=1,nz
       Z(:,:,:,n)=max(U(:,:,:,i_tr0+n-1),0.d0)
    enddo
    s=sum(Z(:,:,:,1:nh),dim=4)
    do n=1,nh
       where(s.gt.0.d0)
          Z(:,:,:,n)=Z(:,:,:,n)/s
       elsewhere
          Z(:,:,:,n)=0.d0
       end where
    enddo
    where(s.le.0.d0) Z(:,:,:,nh)=1.d0
    if(he_on) then
       s=sum(Z(:,:,:,nh+1:nh+3),dim=4)
       do n=nh+1,nh+3
          where(s.gt.0.d0)
             Z(:,:,:,n)=Z(:,:,:,n)/s
          elsewhere
             Z(:,:,:,n)=0.d0
          end where
       enddo
       where(s.le.0.d0) Z(:,:,:,nh+1)=1.d0
    endif
  end subroutine nei_get_X

  subroutine nei_put_X(U,Z)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    integer::n
    do n=1,nz
       U(:,:,:,i_tr0+n-1)=U(:,:,:,1)*Z(:,:,:,n)
    enddo
  end subroutine nei_put_X

  !! Potential energy per unit rho (code units): sum_k Z_k eps_k
  subroutine nei_epot(Z,ep)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    double precision,intent(out)::ep(ix,jx,kx)
    integer::n
    ep=0.d0
    do n=1,nz
       ep=ep+Z(:,:,:,n)*nei_eps_code(n)
    enddo
  end subroutine nei_epot

  !! Hydrogen rate matrix of one cell in code units (rates times t0)
  subroutine cell_rates(i,j,k,R)
    integer,intent(in)::i,j,k
    double precision,intent(out)::R(nh,nh)
    integer::a
    R=colrat(i,j,k,:,:)
    if(flag_rad.ge.2) R=R+radrat(i,j,k,:,:)
    do a=1,nh
       R(a,a)=0.d0
    enddo
    R=R*nei_t0
  end subroutine cell_rates

  !! Helium rate matrix of one cell in code units
  subroutine cell_rates_he(i,j,k,R)
    integer,intent(in)::i,j,k
    double precision,intent(out)::R(3,3)
    R=0.d0
    R(1,2)=herat(i,j,k,1)
    R(2,3)=herat(i,j,k,2)
    R(2,1)=herat(i,j,k,3)
    R(3,2)=herat(i,j,k,4)
    R=R*nei_t0
  end subroutine cell_rates_he

  !! Solve (I - hc*M) z = b for one element block of size m, clip at 0, normalise
  subroutine block_solve(m,hc,R,b)
    integer,intent(in)::m
    double precision,intent(in)::hc,R(m,m)
    double precision,intent(inout)::b(m)
    double precision::Amat(m,m)
    integer::a
    do a=1,m
       Amat(a,:)=-hc*R(:,a)
       Amat(a,a)=1.d0+hc*sum(R(a,:))
    enddo
    call gauss_solve(m,Amat,b)
    b=max(b,0.d0)
    b=b/sum(b)
  end subroutine block_solve

  !! Linear stage in all cells with the current rates: (I - hc*M) Z = rhs per
  !! element, then clipped at 0 and normalised (sum rhs = 1 in each element
  !! and M conserves the sums). act (optional): only these cells are solved
  subroutine lin_stage(hc,rhs,Z,act)
    double precision,intent(in)::hc,rhs(ix,jx,kx,nz)
    double precision,intent(inout)::Z(ix,jx,kx,nz)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::R(nh,nh),b(nh),R3(3,3),b3(3)
    integer::i,j,k
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       call cell_rates(i,j,k,R)
       b=rhs(i,j,k,1:nh)
       call block_solve(nh,hc,R,b)
       Z(i,j,k,1:nh)=b
       if(he_on) then
          call cell_rates_he(i,j,k,R3)
          b3=rhs(i,j,k,nh+1:nh+3)
          call block_solve(3,hc,R3,b3)
          Z(i,j,k,nh+1:nh+3)=b3
       endif
    enddo; enddo; enddo
  end subroutine lin_stage

  !! F = M Z in all cells with the current rates (code units)
  subroutine rate_apply(Z,F)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    double precision,intent(out)::F(ix,jx,kx,nz)
    double precision::R(nh,nh),R3(3,3)
    integer::i,j,k,a
    do k=1,kx; do j=1,jx; do i=1,ix
       call cell_rates(i,j,k,R)
       do a=1,nh
          F(i,j,k,a)=sum(R(:,a)*Z(i,j,k,1:nh))-Z(i,j,k,a)*sum(R(a,:))
       enddo
       if(he_on) then
          call cell_rates_he(i,j,k,R3)
          do a=1,3
             F(i,j,k,nh+a)=sum(R3(:,a)*Z(i,j,k,nh+1:nh+3))-Z(i,j,k,nh+a)*sum(R3(a,:))
          enddo
       endif
    enddo; enddo; enddo
  end subroutine rate_apply

  !! Rates for the state Z: n_e = q n_H and T from the thermal energy
  !! eth = eth0 - rho*(epot(Z)-epot0) with feedback, eth = eth0 otherwise.
  !! ok=.false. if the thermal energy would not stay positive.
  subroutine state_rates(Z,rho,eth0,ep0,ok,act)
    double precision,intent(in)::Z(ix,jx,kx,nz),rho(ix,jx,kx)
    double precision,intent(in)::eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(out)::ok
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::eth(ix,jx,kx),ep(ix,jx,kx),Tphys(ix,jx,kx),q(ix,jx,kx)
    ok=.true.
    eth=eth0
    if(flag_nei_fb.ge.1) then
       call nei_epot(Z,ep)
       eth=eth0-rho*(ep-ep0)
       if(minval(eth).le.pr_lim/(gm-1.d0)) then
          ok=.false.
          return
       endif
    endif
    call nei_q(Z,q)
    call nei_temperature(rho,eth,q,Tphys)
    if(nei_tab.le.0) Nexcite=Z(:,:,:,1:nh)   !(only used by the direct rate evaluation)
    call nei_rates(Tphys,q*rho*n0,act)
  end subroutine state_rates

  !! Implicit stage Z = rhs + hc*M(T(Z),n_e(Z)) Z, solved by (damped)
  !! fixed-point iteration on the rates starting from Zguess.
  !! single=.true.: one pass with the rates at Zguess (linearly implicit).
  !! rates_ready (optional): the rates at Zguess are already set.
  subroutine implicit_stage(hc,rhs,Zguess,rho,eth0,ep0,single,Z,ok,rates_ready)
    double precision,intent(in)::hc,rhs(ix,jx,kx,nz),Zguess(ix,jx,kx,nz)
    double precision,intent(in)::rho(ix,jx,kx),eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(in)::single
    logical,intent(in),optional::rates_ready
    double precision,intent(out)::Z(ix,jx,kx,nz)
    logical,intent(out)::ok
    double precision::Znew(ix,jx,kx,nz),change(ix,jx,kx),w
    logical::act(ix,jx,kx)
    integer::it,n
    !! Converged cells drop out of the iteration (act=.false.); with the
    !! direct rate evaluation the rates are still computed on the whole grid.
    Z=Zguess
    Znew=Zguess
    act=.true.
    do it=1,fb_itmax
       ok=.true.
       if(it.gt.1 .or. .not.present(rates_ready)) then
          call state_rates(Z,rho,eth0,ep0,ok,act)
       else if(.not.rates_ready) then
          call state_rates(Z,rho,eth0,ep0,ok,act)
       endif
       if(.not.ok) return
       call lin_stage(hc,rhs,Znew,act)
       if(single) then
          Z=Znew
          return
       endif
       change=0.d0
       do n=1,nz
          where(act) change=max(change,abs(Znew(:,:,:,n)-Z(:,:,:,n))/max(Znew(:,:,:,n),1.d-6))
       enddo
       w=1.d0
       if(it.gt.fb_undamped) w=0.5d0
       do n=1,nz
          where(act) Z(:,:,:,n)=(1.d0-w)*Z(:,:,:,n)+w*Znew(:,:,:,n)
       enddo
       act=act .and. (change.ge.fb_tol)
       if(.not.any(act)) return
    enddo
    ok=.false.
  end subroutine implicit_stage

  !! Advance the ionisation state over dt (nei_order=1: call once per step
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
  !!  nei_order=1: backward Euler, Z1 = Z0 + h f(Z1)
  !!    (passive: rates at the start state; feedback: fully implicit in Z,T,n_e)
  !!  nei_order=2: TR-BDF2 (Bank et al. 1985), L-stable and second order,
  !!    g = 2-sqrt(2):
  !!    Z* = Z0 + (g h/2) (f(Z0) + f(Z*))
  !!    Z1 = [Z* - (1-g)^2 Z0]/(g(2-g)) + h (1-g)/(2-g) f(Z1)
  !!  f(Z) = M(T(Z),n_e(Z)) Z. Both keep the element sums = 1. With feedback the
  !!  thermal energy changes by -rho*(epot(Z1)-epot(Z0)), conserving the total
  !!  energy.
  subroutine nei_step(U,h,ok)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::h
    logical,intent(out)::ok
    double precision::Z0(ix,jx,kx,nz),Zs(ix,jx,kx,nz),Z1(ix,jx,kx,nz)
    double precision::rhs(ix,jx,kx,nz),F0(ix,jx,kx,nz)
    double precision::eth0(ix,jx,kx),ep0(ix,jx,kx),ep(ix,jx,kx),rho(ix,jx,kx),g
    rho=U(:,:,:,1)
    call nei_get_X(U,Z0)
    call nei_eth(U,eth0)
    call nei_epot(Z0,ep0)
    if(nei_order.le.1) then
       call implicit_stage(h,Z0,Z0,rho,eth0,ep0,flag_nei_fb.le.0,Z1,ok)
       if(.not.ok) return
    else
       g=2.d0-sqrt(2.d0)
       call state_rates(Z0,rho,eth0,ep0,ok)
       if(.not.ok) return
       call rate_apply(Z0,F0)
       rhs=Z0+0.5d0*g*h*F0
       call implicit_stage(0.5d0*g*h,rhs,Z0,rho,eth0,ep0,.false.,Zs,ok,rates_ready=.true.)
       if(.not.ok) return
       rhs=(Zs-(1.d0-g)**2*Z0)/(g*(2.d0-g))
       call implicit_stage(h*(1.d0-g)/(2.d0-g),rhs,Zs,rho,eth0,ep0,.false.,Z1,ok)
       if(.not.ok) return
    endif
    if(flag_nei_fb.ge.1) then
       call nei_epot(Z1,ep)
       if(minval(eth0-rho*(ep-ep0)).le.pr_lim/(gm-1.d0)) then
          ok=.false.
          return
       endif
       U(:,:,:,5)=U(:,:,:,5)-rho*(ep-ep0)
    endif
    call nei_put_X(U,Z1)
  end subroutine nei_step

  !! Statistical equilibrium at the local thermal state. With feedback the
  !! temperature from the (fixed) thermal energy depends on the ionisation and
  !! is iterated with it; the thermal energy itself is not changed.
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

  !! The electrons per H atom q (n_e = q n_H; and T(q) with feedback, given
  !! eth) are iterated to self-consistency with a geometric-mean update of q.
  !! Hydrogen: steady state of the level rate equations; helium: steady state
  !! of the three ion stages.
  subroutine nei_equilibrium_core(U,Tfix,eth)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in),optional::Tfix(ix,jx,kx),eth(ix,jx,kx)
    double precision::Tphys(ix,jx,kx),dens_H(ix,jx,kx),q(ix,jx,kx),q_new(ix,jx,kx)
    double precision::Z(ix,jx,kx,nz)
    double precision::R(nh,nh),Amat(nh,nh),b(nh),R3(3,3),r1,r2,y1
    double precision::change
    integer::i,j,k,a,it
    integer,parameter::itmax=500
    dens_H=U(:,:,:,1)*n0
    q=0.5d0
    do it=1,itmax
       if(present(Tfix)) then
          Tphys=max(Tfix,nei_T_floor)
       else
          call nei_temperature(U(:,:,:,1),eth,q,Tphys)
       endif
       call nei_rates(Tphys,q*dens_H)
       do k=1,kx; do j=1,jx; do i=1,ix
          call cell_rates(i,j,k,R)
          !! steady state sum_b (R_ba - delta_ab sum_c R_ac) X_b = 0, last row: sum X = 1
          do a=1,nh
             Amat(a,:)=R(:,a)
             Amat(a,a)=-sum(R(a,:))
          enddo
          Amat(nh,:)=1.d0
          b=0.d0 ; b(nh)=1.d0
          call gauss_solve(nh,Amat,b)
          b=max(b,0.d0)
          Z(i,j,k,1:nh)=b/sum(b)
          if(he_on) then
             !! y2/y1 = S1/A2, y3/y2 = S2/A3
             call cell_rates_he(i,j,k,R3)
             r1=R3(1,2)/R3(2,1)
             r2=R3(2,3)/R3(3,2)
             y1=1.d0/(1.d0+r1+r1*r2)
             Z(i,j,k,nh+1)=y1
             Z(i,j,k,nh+2)=r1*y1
             Z(i,j,k,nh+3)=r1*r2*y1
          endif
       enddo; enddo; enddo
       call nei_q(Z,q_new)
       q_new=max(q_new,1.d-30)
       change=maxval(abs(log(q_new/q)))
       q=sqrt(q*q_new)
       if(change.lt.1.d-12) exit
    enddo
    if(it.gt.itmax .and. (flag_mpi.eq.0 .or. my_rank.eq.0)) &
         print*,'NEI equilibrium: not converged, max |dln q| =',change
    Nexcite=Z(:,:,:,1:nh)
    call nei_put_X(U,Z)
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
