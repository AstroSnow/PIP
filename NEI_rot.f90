module NEI_rot
!====================================================================
! Non-equilibrium ionisation (NEI) in single-fluid MHD (flag_eqs=MHD,
! flag_nei=1): hydrogen (n_levels bound levels + protons) and a list of
! further elements (NEI_elements: setting nei_elements, e.g. "he,o"),
! each with all its ion stages (ground states).
!
! Tracers (U_m(:,:,:,i_tr0:)), stored as rho*fraction within each element:
!   hydrogen   k=1..n_levels bound levels, k=n_levels+1 protons (X_k, sum 1)
!   element e  stages 1..Z_e+1 (neutral .. bare nucleus) (y_j, sum 1)
! They are advected by the Riemann solver (HLL_rot set_tracer_fluxes, with
! the fractions of each element normalised at the faces) and updated here,
! operator split, by implicit solves of the rate equations of each element
! in each cell:
!     (I - h*M) Z_new = rhs,  M_ab = R_ba - delta_ab sum_c R_ac
! with R_ab the rate a->b per particle. The elements are coupled through
! n_e and T. Hydrogen: dense solve; Johnson (1972) collisional rates
! (PIP_rot get_col_ion_coeff; radiative with flag_rad>=2). Other elements:
! the stage chains are tridiagonal (ionisation j->j+1, recombination
! j->j-1) and column diagonally dominant, solved without pivoting;
! collisional ionisation and radiative + dielectronic recombination from
! CHIANTI 11.0.2 with the official CHIANTI IDL routines 11.0.5 (ioniz_rate,
! recomb_rate; atomic/<el>_rates.dat from atomic/make_rates.sh / make_rates.pro,
! low-density limit).
!
! Composition: A_e = n_e/n_H of element e (abund_<el>; helium he_abund).
!   n_H = rho*n0 (n_norm is the hydrogen density at rho=1); mass density
!   unit m_p n0 mfac, mfac = 1 + sum_e A_e m_e (mass numbers).
!   Electrons per H atom q = x_p + sum_e A_e sum_j (j-1) y_j, n_e = q n_H;
!   particles per H atom N = 1 + sum_e A_e + q.
!
! flag_nei_fb=0: passive tracers (T from the fully ionised EOS,
!                N = Nfull = 2 + sum_e A_e (1+Z_e), no energy exchange).
! flag_nei_fb=1: feedback on the plasma
!   - equation of state: p = N n_H k T;
!   - energy: the potential energy (excitation/ionisation energy of H, and
!     the cumulative ionisation energies of the other elements, CHIANTI) is
!     exchanged with the thermal energy (U_m(:,:,:,5)), so thermal +
!     potential energy is conserved; it is carried by the advected tracers.
!   Temperature: T = T0*gm*p/rho*mfac/N (= T0*0.5*gm*p/rho*2/(1+x_p) for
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
! Output (flag_nei>=1): tracers nh1..nhN, nhii, and <el>1..<el>Z+1 (e.g.
! he1..he3, o1..o9), as rho*fraction, and diagnostics T_nei [K] and
! ne_nei [m^-3] (nei_diagnostics; not read on restart).
!
! Units (T_norm, n_norm, L_norm in setting.txt):
!   V0 = sqrt(gm k_B T0 / m_p), t0 = L0/V0                  [m/s], [s]
!   energy density unit n0*mfac*m_p*V0^2 = n0*mfac*gm*k_B*T0
!
! Radiation (flag_rad=2; nei_rad_init): optically thin, in a fixed external
! field J_nu = rad_dil*B_nu(rad_temp) (rad_field=1) or rad_dil*tabulated
! spectrum (rad_field=2, rad_spec_file): hydrogen bound-bound, photoionisation
! and radiative recombination (as get_radrat_fixed, integrated numerically over
! J); photoionisation of the other elements (Verner et al. 1996). With feedback
! the radiative energy source Q (absorbed - emitted power) changes the thermal +
! potential energy; collisional processes exchange potential and thermal energy.
! Output Q_nei [W m^-3].
!
! TODO / future work:
!   - radiation: no optical depth effects (Lyman lines and continuum are
!     optically thick in the chromosphere); the recombination energy loss of the
!     elements is chi + k T_e per recombination (approximate); no charge
!     exchange; photoionisation from the ground state (outer shell) only.
!   - heat conduction uses the NEI temperature (nei_rho_c); any new
!     temperature-dependent module must do the same. Conductivity is
!     still Spitzer.
!====================================================================
  use globalvar,only:ix,jx,kx,nvar_m,gm,T0,n0,L0,n_levels,n_tracer,i_tr0,&
       flag_nei,flag_nei_fb,nei_order,nei_tab,flag_rad,rad_temp,colrat,radrat,Nexcite,flag_mpi,my_rank,&
       pr_lim,he_abund,rad_dil,rad_field,rad_spec_file,nei_heat_eq,cool_file,nei_eqmode,nei_heat_val,nei_passive_n,x,y,z,&
       pulse_T,pulse_w,pulse_tau,pulse_x0,time,nei_lines,ts_dt,margin,ndim,dx,dy,dz
  use NEI_elements,only:n_el,el_sym,el_Z,el_mass,el_nst,el_off,el_A,nei_abund_setting
  use PIP_rot,only:get_col_ion_coeff,expintread,expint1_scaled
  use Boundary_rot,only:PIPbnd
  use MPI_rot,only:mpi_double_interface
  implicit none
  private
  public :: initialize_nei,nei_update,nei_set_equilibrium,nei_set_equilibrium_T,&
       nei_diagnostics,nei_rates,nei_complete,nei_dt_pending,nei_electrons_per_H,&
       nei_T_fullion,nei_p_factor,nei_p_fullion,nei_rho_c,&
       nei_t0,nei_v0,nei_T_floor,nei_eps_code,nei_rad_on,nei_cool_on,nei_cool_diag,&
       nei_acc_net,nei_acc_heat,nei_eion_sum,nei_composition

  double precision,parameter :: kboltz=1.380649d-23, m_proton=1.67262192d-27
  double precision,parameter :: eV=1.602176634d-19
  !! hydrogen level energies below the continuum [eV] (NIST), the same as the rates in
  !! PIP_rot (get_col_ion_coeff, get_radrat_fixed, set_LTE_saha)
  double precision,parameter :: h_Elev_eV(5)=[13.598433d0,3.399608d0,1.510937d0,0.849902d0,0.543937d0]
  double precision,parameter :: hplanck=6.62607015d-34, clight=299792458.d0, m_elec=9.1093837015d-31
  double precision,parameter :: eps_0=8.8541878128d-12, pi_c=3.14159265358979323846d0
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
  !! state vector: hydrogen 1..nh, then the element blocks (nz in total)
  integer,save :: nh=0, nz=0, smax=0
  !! composition: sum of abundances, mass factor, particles per H when fully ionised
  double precision,save :: asum=0.d0, mfac=1.d0, nfull=2.d0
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
  !! Element rate tables (atomic/<el>_rates.dat): log10 of the rate
  !! coefficients [m^3 s^-1] on uniform log10 T grids, interpolated linearly:
  !! el_lgS(j,m,e) ionisation j->j+1, el_lgA(j,m,e) recombination j+1->j (j=1..Z)
  integer,save :: el_npt(10)=0
  double precision,save :: tab_abund_default=0.d0   !(default abundance read from a table)
  double precision,save :: el_lgT0(10), el_dlgT(10)
  double precision,allocatable,save :: el_lgS(:,:,:), el_lgA(:,:,:)
  !! rates per particle [s^-1] in each cell: el_rion(i,j,k,s,e) stage s -> s+1,
  !! el_rrec(i,j,k,s,e) stage s+1 -> s (s=1..Z_e)
  double precision,allocatable,save :: el_rion(:,:,:,:,:), el_rrec(:,:,:,:,:)
  !! ionisation energies of the element stages [J]: el_chi(s,e) stage s -> s+1
  double precision,allocatable,save :: el_chi(:,:)
  !! ---- Optically thin radiation (flag_rad>=2; nei_rad_init) ----
  !! rad_on: radiative rates; rad_fb: with feedback the radiative energy source
  !! Q (absorbed - emitted power) changes the thermal + potential energy
  logical,save :: rad_on=.false., rad_fb=.false.
  !! photon energy grid of the frequency integrals: E_k = E_th exp(k rad_dl) up to rad_Emax
  double precision,parameter :: rad_dl=5.d-4, rad_Emax=1.d5*1.602176634d-19
  !! tabulated field (rad_field=2): ln E [J] ascending, ln J_nu [W m^-2 Hz^-1 sr^-1]
  integer,save :: spec_n=0
  double precision,allocatable,save :: spec_lnE(:), spec_lnJ(:)
  !! hydrogen: level binding energies h_Eb [J] (as get_col_ion_coeff), statistical
  !! weights, bound-bound + photoionisation rates h_lin(a,b) [s^-1] (independent of
  !! the plasma), absorbed power per atom h_pabs(n) [W], spontaneous recombination
  !! coefficient h_c(n) = 8 pi sigma_n nu_n^3/c^2 [s^-1], and ln of the stimulated
  !! recombination integrals h_lnS(n,m) [s^-1] and their emitted power h_lnSE(n,m) [W]
  !! on a uniform ln T_e grid (rt_n points, nei_T_floor..tab_Tmax)
  integer,parameter :: rt_n=2001
  double precision,save :: rt_lnT0, rt_dlnT
  double precision,save :: h_Eb(5), h_g(5)
  double precision,allocatable,save :: h_lin(:,:), h_pabs(:), h_c(:), h_lnS(:,:), h_lnSE(:,:)
  !! ln of the total recombination coefficient h_c(n) E1s(E_n/kT) + S(n,T) [s^-1] (times the Saha
  !! factor gives the rate), tabulated on the same grid (the exponential integral was ~20% of the run time)
  double precision,allocatable,save :: h_lnR(:,:)
  !! power emitted per proton by radiative recombination to level n [W] (each cell)
  double precision,allocatable,save :: h_erec(:,:,:,:)
  !! elements: photoionisation rate el_gam(s,e) [s^-1] and absorbed power el_pabs(s,e) [W]
  !! of stage s (Verner et al. 1996 cross-sections, outer shell)
  double precision,allocatable,save :: el_gam(:,:), el_pabs(:,:)
  !! temperature [K] of the current rates (for the recombination energy losses)
  double precision,allocatable,save :: nei_Tc(:,:,:)
  !! element line emission (nei_lines=1): ln of the bound-bound power per ion and per electron
  !! P_s(T) [W m^3] of each stage (atomic/<el>_lines.dat, CHIANTI), on a uniform log10 T grid
  double precision,allocatable,save :: el_lnP(:,:,:)
  double precision,save :: lp_lT0=0.d0, lp_dlT=1.d0
  integer,save :: lp_n=0
  !! fixed heating (nei_heat_eq=1, with rad_fb): -Q of the initial state (code units),
  !! set at the first reaction step, so that the initial state is in energy balance
  double precision,allocatable,save :: nei_Hfix(:,:,:)
  !! time-series accounting (ts_dt > 0): cumulative net energy source of the reaction steps
  !! (radiation + heating: change of thermal + ionisation/excitation energy) and cumulative
  !! heating, integrated over this rank's interior cells (code units: energy per unit length in z)
  double precision,save :: nei_acc_net=0.d0, nei_acc_heat=0.d0
  !! heating pulse (pulse_T > 0): rate profile during the pulse and the rate applied in the
  !! present reaction step (code units)
  double precision,allocatable,save :: nei_Hpul(:,:,:),nei_Hp(:,:,:)
  logical,save :: pulse_on=.false.
  !! last failure of a reaction substep: 1/3 thermal energy <= 0, 2 no convergence
  integer,save :: fail_reason=0, fail_ijk(3)=1
  !! cells left by the MHD step at (or within 10x of) the thermal-energy floor
  !! pr_lim/(gm-1): their reactions (and radiation) are frozen for the step
  logical,allocatable,save :: nei_frz(:,:,:)
  integer,save :: nei_nfrz=0
  double precision,save :: fail_val=0.d0
  !! table cooling (cool_file, passive runs): log10 T, log10 Lambda [W m^3], n_e/n_H;
  !! fixed heating (code units)
  logical,save :: cool_on=.false.
  integer,save :: cl_n=0
  double precision,allocatable,save :: cl_lgT(:),cl_lgL(:),cl_ne(:),cool_H(:,:,:)

contains

  logical function nei_cool_on()
    nei_cool_on=cool_on
  end function nei_cool_on

  logical function nei_rad_on()
    nei_rad_on=rad_on
  end function nei_rad_on

  subroutine initialize_nei
    integer :: k,e,j
    double precision :: Eion(5),chi(30),cum
    integer :: mass_file
    if(flag_nei.le.0) return
    nh=n_levels+1
    nz=nh
    smax=0
    do e=1,n_el
       nz=nz+el_nst(e)
       smax=max(smax,el_Z(e))
    enddo
    nei_v0=sqrt(gm*kboltz*T0/m_proton)
    nei_t0=L0/nei_v0
    allocate(nei_eps_code(nz))
    !! same level energies as get_col_ion_coeff / IRgetionpot
    Eion=h_Elev_eV
    do k=1,n_levels
       nei_eps_code(k)=(Eion(1)-Eion(k))*eV/(gm*kboltz*T0)
    enddo
    nei_eps_code(nh)=Eion(1)*eV/(gm*kboltz*T0)
    if(n_el.gt.0) then
       allocate(el_lgS(smax,1001,n_el),el_lgA(smax,1001,n_el))
       el_lgS=-300.d0 ; el_lgA=-300.d0
       allocate(el_rion(ix,jx,kx,smax,n_el),el_rrec(ix,jx,kx,smax,n_el))
       el_rion=0.d0 ; el_rrec=0.d0
       allocate(el_chi(smax,n_el)) ; el_chi=0.d0
       !! abundances and composition
       asum=0.d0 ; mfac=1.d0 ; nfull=2.d0
       do e=1,n_el
          call nei_read_table(e,chi,mass_file)
          el_chi(1:el_Z(e),e)=chi(1:el_Z(e))*eV
          el_A(e)=nei_abund_setting(el_sym(e))
          if(trim(el_sym(e)).eq.'he' .and. el_A(e).lt.0.d0) el_A(e)=he_abund
          if(el_A(e).lt.0.d0) el_A(e)=tab_abund_default
          asum=asum+el_A(e)
          mfac=mfac+el_A(e)*dble(el_mass(e))
          nfull=nfull+el_A(e)*dble(el_Z(e)+1)
          !! cumulative ionisation energies of the stages (stage 1 = 0)
          cum=0.d0
          nei_eps_code(el_off(e))=0.d0
          do j=2,el_nst(e)
             cum=cum+chi(j-1)
             nei_eps_code(el_off(e)+j-1)=cum*eV/(gm*kboltz*T0)
          enddo
       enddo
       !! per unit rho: hydrogen weighted by 1/mfac, element e by A_e/mfac
       nei_eps_code(1:nh)=nei_eps_code(1:nh)/mfac
       do e=1,n_el
          nei_eps_code(el_off(e):el_off(e)+el_nst(e)-1)= &
               nei_eps_code(el_off(e):el_off(e)+el_nst(e)-1)*el_A(e)/mfac
       enddo
    endif
    !! passive EOS with a fixed particle number other than the fully ionised one (nei_passive_n)
    if(nei_passive_n.gt.0.d0) then
       nfull=nei_passive_n
       if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,f10.6)',' NEI: passive EOS, particles per H atom (nei_passive_n)',nfull
    endif
    if(nei_lines.ge.1 .and. n_el.gt.0) call nei_lines_init
    if(.not.allocated(colrat)) allocate(colrat(ix,jx,kx,nh,nh))
    if(.not.allocated(Nexcite)) allocate(Nexcite(ix,jx,kx,nh))
    if(flag_rad.ge.2 .and. .not.allocated(radrat)) allocate(radrat(ix,jx,kx,nh,nh))
    colrat=0.d0 ; Nexcite=0.d0
    if(flag_rad.ge.2) radrat=0.d0
    call expintread
    if(nei_tab.ge.1) call nei_build_table
    call nei_rad_init
    call nei_cool_init
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       print*,'NEI hydrogen: levels (bound + continuum) =',nh,' tracers from index',i_tr0
       do e=1,n_el
          print'(a,a3,a,i3,a,i4,a,es11.4,a,i3)',' NEI element ',el_sym(e),': stages',el_nst(e),&
               ', tracers from index',i_tr0+el_off(e)-1,', n/n_H =',el_A(e),', mass',el_mass(e)
       enddo
       if(n_el.gt.0) print*,'NEI composition: mass factor',mfac,', particles per H fully ionised',nfull
       if(nei_tab.ge.1) then
          print*,'NEI: tabulated hydrogen collisional rates,',tab_n,' points,',nei_T_floor,' -',tab_Tmax,' K'
       else
          print*,'NEI: hydrogen collisional rates evaluated directly'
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
    endif
  end subroutine initialize_nei

  !! Read atomic/<el>_rates.dat (comment lines start with '#'). Data lines:
  !!  1: Z npoints log10T_first dlog10T;  2: ionisation potentials [eV];
  !!  3: mass number, default abundance;  then rows log10T S_1..S_Z A_2..A_Z+1
  subroutine nei_read_table(e,chi,mass_file)
    integer,intent(in)::e
    double precision,intent(out)::chi(30)
    integer,intent(out)::mass_file
    character(len=2048) :: line
    character(len=64) :: fname
    double precision :: v(1+2*30)
    integer :: u,m,ios,zf,nd
    fname='atomic/'//trim(el_sym(e))//'_rates.dat'
    open(newunit=u,file=trim(fname),status='old',action='read',iostat=ios)
    if(ios.ne.0) then
       print*,'NEI: cannot open ',trim(fname)
       stop
    endif
    nd=0
    do while(nd.lt.3)
       read(u,'(a)') line
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       nd=nd+1
       if(nd.eq.1) read(line,*) zf,el_npt(e),el_lgT0(e),el_dlgT(e)
       if(nd.eq.2) read(line,*) chi(1:el_Z(e))
       if(nd.eq.3) read(line,*) mass_file,tab_abund_default
    enddo
    if(zf.ne.el_Z(e) .or. el_npt(e).gt.size(el_lgS,2)) then
       print*,'NEI: ',trim(fname),' does not match element ',el_sym(e),zf,el_npt(e)
       stop
    endif
    m=0
    do while(m.lt.el_npt(e))
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) then
          print*,'NEI: ',trim(fname),' ends after',m,' of',el_npt(e),' points'
          stop
       endif
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       read(line,*) v(1:1+2*el_Z(e))
       m=m+1
       !! cm^3 s^-1 -> m^3 s^-1, log10 (floored)
       el_lgS(1:el_Z(e),m,e)=log10(max(v(2:1+el_Z(e))*1.d-6,1.d-300))
       el_lgA(1:el_Z(e),m,e)=log10(max(v(2+el_Z(e):1+2*el_Z(e))*1.d-6,1.d-300))
    enddo
    close(u)
  end subroutine nei_read_table

  !! Rates per particle [s^-1] of the elements into el_rion, el_rrec
  subroutine nei_el_rates(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::u,w
    integer::i,j,k,m,e,nzz
    do e=1,n_el
       nzz=el_Z(e)
       do k=1,kx; do j=1,jx; do i=1,ix
          if(present(act)) then
             if(.not.act(i,j,k)) cycle
          endif
          u=(log10(max(Tphys(i,j,k),1.d0))-el_lgT0(e))/el_dlgT(e)
          u=min(max(u,0.d0),dble(el_npt(e)-1))
          m=min(int(u)+1,el_npt(e)-1)
          w=u-dble(m-1)
          el_rion(i,j,k,1:nzz,e)=ne(i,j,k)*10.d0**((1.d0-w)*el_lgS(1:nzz,m,e)+w*el_lgS(1:nzz,m+1,e))
          el_rrec(i,j,k,1:nzz,e)=ne(i,j,k)*10.d0**((1.d0-w)*el_lgA(1:nzz,m,e)+w*el_lgA(1:nzz,m+1,e))
       enddo; enddo; enddo
    enddo
  end subroutine nei_el_rates

  !! Thermal energy density (code units)
  subroutine nei_eth(U,eth)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::eth(ix,jx,kx)
    eth=U(:,:,:,5)-0.5d0*(U(:,:,:,2)**2+U(:,:,:,3)**2+U(:,:,:,4)**2)/U(:,:,:,1) &
         -0.5d0*(U(:,:,:,6)**2+U(:,:,:,7)**2+U(:,:,:,8)**2)
  end subroutine nei_eth

  !! Electrons per hydrogen atom q = x_p + sum_e A_e sum_j (j-1) y_j of the state Z
  subroutine nei_q(Z,q)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    double precision,intent(out)::q(ix,jx,kx)
    double precision::s(ix,jx,kx)
    integer::e,j
    q=Z(:,:,:,nh)
    do e=1,n_el
       s=Z(:,:,:,el_off(e)+1)
       do j=3,el_nst(e)
          s=s+dble(j-1)*Z(:,:,:,el_off(e)+j-1)
       enddo
       q=q+el_A(e)*s
    enddo
  end subroutine nei_q

  !! Temperature [K] (not floored) from the thermal energy density and the
  !! electrons per H atom q: T = T0*gm*p/rho*mfac/N with N = 1+asum+q (feedback)
  !! or nfull (passive). Hydrogen only: T0*0.5*gm*p/rho (*2/(1+x_p)).
  subroutine nei_T_raw(rho,eth,q,Tphys)
    double precision,intent(in)::rho(ix,jx,kx),eth(ix,jx,kx),q(ix,jx,kx)
    double precision,intent(out)::Tphys(ix,jx,kx)
    if(n_el.gt.0) then
       if(flag_nei_fb.ge.1) then
          Tphys=T0*gm*(gm-1.d0)*eth/rho*mfac/(1.d0+asum+q)
       else
          Tphys=T0*gm*(gm-1.d0)*eth/rho*mfac/nfull
       endif
    else
       !! T = gm*p/rho/N with p=(gm-1)*eth, N = 1+x_p (feedback) or nfull (passive; 2 = fully ionised)
       if(flag_nei_fb.ge.1) then
          Tphys=T0*gm*(gm-1.d0)*eth/rho/(1.d0+q)
       else
          Tphys=T0*gm*(gm-1.d0)*eth/rho/nfull
       endif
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

  !! Fully ionised (passive-EOS) temperature [K] of pressure p and density rho
  !! (code units): T0*0.5*gm*p/rho for hydrogen only, T0*gm*p/rho*mfac/nfull
  subroutine nei_T_fullion(rho,p,Tphys)
    double precision,intent(in)::rho(ix,jx,kx),p(ix,jx,kx)
    double precision,intent(out)::Tphys(ix,jx,kx)
    if(n_el.gt.0) then
       Tphys=T0*gm*p/rho*mfac/nfull
    else
       Tphys=T0*gm*p/rho/nfull
    endif
  end subroutine nei_T_fullion

  !! Pressure (code units) of the fully ionised gas at temperature Tphys [K]
  subroutine nei_p_fullion(rho,Tphys,p)
    double precision,intent(in)::rho(ix,jx,kx),Tphys(ix,jx,kx)
    double precision,intent(out)::p(ix,jx,kx)
    if(n_el.gt.0) then
       p=Tphys/T0*rho*nfull/(gm*mfac)
    else
       p=Tphys/T0*rho*nfull/gm
    endif
  end subroutine nei_p_fullion

  !! Ratio of the particle numbers N(ionisation state)/Nfull: the pressure of the
  !! partially ionised gas at the same temperature is p_fullion*f
  !! (hydrogen only: 0.5*(1+x_p))
  subroutine nei_p_factor(U,f)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::f(ix,jx,kx)
    double precision::q(ix,jx,kx)
    if(n_el.gt.0) then
       call nei_electrons_per_H(U,q)
       f=(1.d0+asum+q)/nfull
    else
       f=(1.d0+U(:,:,:,i_tr0+n_levels)/U(:,:,:,1))/nfull
    endif
  end subroutine nei_p_factor

  !! Density that sets the heat capacity for heat conduction: rho_c =
  !! rho*N/(2*mfac), so that te = gm*p/rho_c is the true temperature (in the
  !! usual te units, te = 2T/T0) and the thermal energy is rho_c*te/(gm*(gm-1)).
  !! N = 1+asum+q with feedback, nfull without; hydrogen only: rho*(1+x_p)/2
  !! with feedback, rho otherwise. The ionisation state is frozen.
  subroutine nei_rho_c(U,nvar,ro,roc)
    integer,intent(in)::nvar
    double precision,intent(in)::U(ix,jx,kx,nvar),ro(ix,jx,kx)
    double precision,intent(out)::roc(ix,jx,kx)
    double precision::q(ix,jx,kx),Zs(ix,jx,kx,nz)
    integer::n
    roc=ro
    if(flag_nei.lt.1 .or. nvar.lt.i_tr0+n_tracer-1) return
    if(n_el.gt.0) then
       if(flag_nei_fb.ge.1) then
          do n=1,nz
             Zs(:,:,:,n)=U(:,:,:,i_tr0+n-1)/U(:,:,:,1)
          enddo
          call nei_q(Zs,q)
          roc=ro*(1.d0+asum+q)/(2.d0*mfac)
       else
          roc=ro*nfull/(2.d0*mfac)
       endif
    else if(flag_nei_fb.ge.1) then
       roc=ro*0.5d0*(1.d0+U(:,:,:,i_tr0+n_levels)/U(:,:,:,1))
    else
       roc=ro*nfull/2.d0
    endif
  end subroutine nei_rho_c

  !! Diagnostics for output: temperature [K] (not floored; EOS with the
  !! ionisation state when flag_nei_fb>=1, fully ionised otherwise) and
  !! electron density q n_H [m^-3]
  !! Qrad (optional, flag_rad>=2): radiative energy source (absorbed - emitted
  !! power) [W m^-3] (with feedback it changes the thermal + potential energy)
  subroutine nei_diagnostics(U,Tphys,ne,Qrad)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    double precision,intent(out),optional::Qrad(ix,jx,kx)
    double precision::eth(ix,jx,kx),Z(ix,jx,kx,nz),q(ix,jx,kx)
    call nei_get_X(U,Z)
    call nei_q(Z,q)
    call nei_eth(U,eth)
    call nei_T_raw(U(:,:,:,1),eth,q,Tphys)
    ne=q*U(:,:,:,1)*n0
    if(present(Qrad)) then
       Qrad=0.d0
       if(.not.rad_on) return
       if(nei_tab.le.0) Nexcite=Z(:,:,:,1:nh)
       call nei_rates(max(Tphys,nei_T_floor),ne)
       call q_apply(Z,U(:,:,:,1),Qrad)
       Qrad=Qrad*n0*mfac*gm*kboltz*T0/nei_t0
    endif
  end subroutine nei_diagnostics

  !! Rates R(a,b) [s^-1] for all cells into colrat (+radrat) and the element rates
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
    if(rad_on) then
       call nei_h_radrates(Tphys,ne,act)
       nei_Tc=Tphys
    endif
    if(n_el.gt.0) call nei_el_rates(Tphys,ne,act)
  end subroutine nei_rates

  !! ===================== Optically thin radiation (flag_rad>=2) =====================
  !! Radiation field: rad_field=1 J_nu = rad_dil*B_nu(rad_temp); rad_field=2
  !! J_nu = rad_dil*(spectrum of rad_spec_file). The plasma is optically thin: J is
  !! the same everywhere and is not changed by the plasma.
  !! Hydrogen (n_levels bound levels): the formulas of get_radrat_fixed (PIP_rot),
  !! evaluated for a general J by numerical integration over frequency:
  !!  - bound-bound: R_lu = B_lu J(nu_lu), R_ul = (g_l/g_u) B_lu (2 h nu^3/c^2 + J)
  !!    (= A_ul + B_ul J), Goldwire (1968) oscillator strengths;
  !!  - photoionisation: R_nc = 4 pi int sigma_n J/(h nu) dnu, Kramers sigma_n
  !!    propto nu^-3 with threshold Gaunt factors;
  !!  - radiative recombination (Milne relation, spontaneous + stimulated):
  !!    R_cn = (n_n/n_p)*_Saha(T_e,n_e) 4 pi int sigma_n/(h nu) (2 h nu^3/c^2 + J) exp(-h nu/k T_e) dnu
  !!    = s_n [h_c(n) exp(x_e) E1(x_e) + S_n(T_e)], s_n = (n_n/n_p)* exp(-x_e).
  !! Other elements: photoionisation of the ground state of each stage (outer shell,
  !! Verner et al. 1996, atomic/verner_short.txt from CHIANTI) added to the
  !! collisional ionisation; recombination is CHIANTI's (radiative + dielectronic).
  !! Energy (feedback, rad_fb): radiative processes exchange energy with the radiation,
  !!   Q = sum (absorbed - emitted power) per unit volume:
  !!   hydrogen lines h nu_lu (n_l R_lu - n_u R_ul); photoionisation 4 pi int sigma J dnu
  !!   per atom; recombination the emitted photon energy (Milne, exact for the Kramers
  !!   cross-sections); elements: photoionisation 4 pi int sigma J dnu per ion,
  !!   recombination chi + k T_e per recombination (an approximation: the kinetic
  !!   energy carried away by the recombining electron is ~0.5-1 k T_e for radiative
  !!   recombination and different for dielectronic recombination).
  !!   Collisional processes exchange the potential energy with the thermal energy.
  subroutine nei_rad_init
    double precision::fosc(5,5),gaunt(5),blu,nu,Jl,sig,kT,S,SE,Tm,Eth
    double precision,allocatable::Eg(:),sg(:),Jg(:),wk(:),f1(:),f2(:)
    integer::a,b,n,m,e,st,ng,ngT,kk
    integer::vn,u,ios
    integer,allocatable::vz(:),vne(:)
    double precision,allocatable::vp(:,:)
    character(len=256)::line
    double precision::rr(10)
    rad_on=flag_rad.ge.2
    rad_fb=rad_on .and. flag_nei_fb.ge.1
    if(.not.rad_on) return
    if(flag_rad.ge.3) then
       print*,'NEI: flag_rad=3 (T_rad = T_neutral for Lyman) is not supported with flag_nei; use flag_rad=2'
       stop
    endif
    if(rad_field.ge.2) call nei_read_spectrum
    allocate(nei_Tc(ix,jx,kx)) ; nei_Tc=nei_T_floor
    !! ---- hydrogen ----
    h_Eb=h_Elev_eV*eV
    do n=1,5
       h_g(n)=2.d0*dble(n)**2
    enddo
    fosc=0.d0
    fosc(1,2)=4.1619672d-1 ; fosc(1,3)=7.9101563d-2 ; fosc(1,4)=2.8991029d-2 ; fosc(1,5)=1.3938344d-2
    fosc(2,3)=6.4074704d-1 ; fosc(2,4)=1.1932114d-1 ; fosc(2,5)=4.4670295d-2
    fosc(3,4)=8.4209639d-1 ; fosc(3,5)=1.5058408d-1 ; fosc(4,5)=1.0377363d0
    gaunt=[0.7973d0,0.8858d0,0.9213d0,0.9408d0,0.9531d0]
    allocate(h_lin(nh,nh),h_pabs(n_levels),h_c(n_levels),h_lnS(n_levels,rt_n),h_lnSE(n_levels,rt_n))
    allocate(h_lnR(n_levels,rt_n))
    allocate(h_erec(ix,jx,kx,n_levels)) ; h_erec=0.d0
    h_lin=0.d0
    do a=1,n_levels
       do b=a+1,n_levels
          nu=(h_Eb(a)-h_Eb(b))/hplanck
          blu=(4.d0*pi_c/hplanck/nu)*(pi_c*eV**2/(4.d0*pi_c*eps_0*m_elec*clight))*fosc(a,b)
          Jl=rad_J(hplanck*nu)
          h_lin(a,b)=blu*Jl
          h_lin(b,a)=h_g(a)/h_g(b)*blu*(2.d0*hplanck*nu**3/clight**2+Jl)
       enddo
    enddo
    rt_lnT0=log(nei_T_floor)
    rt_dlnT=(log(tab_Tmax)-rt_lnT0)/dble(rt_n-1)
    do n=1,n_levels
       Eth=h_Eb(n)
       nu=Eth/hplanck
       sig=2.815d29*gaunt(n)/dble(n)**5/nu**3*1.d-4    !(Kramers, threshold [m^2])
       h_c(n)=8.d0*pi_c*sig*nu**3/clight**2
       call rad_grid(Eth,ng,Eg,Jg)
       allocate(sg(ng),wk(ng),f1(ng),f2(ng))
       sg=sig*(Eth/Eg)**3
       f1=sg*Jg/Eg ; f2=sg*Jg
       h_lin(n,nh)=4.d0*pi_c/hplanck*eint(ng,Eg,f1)
       h_pabs(n)=4.d0*pi_c/hplanck*eint(ng,Eg,f2)
       !! stimulated recombination: 4 pi int sigma J/(h nu) exp(-(E-E_th)/k T_e) dnu (and power)
       do m=1,rt_n
          Tm=exp(rt_lnT0+dble(m-1)*rt_dlnT)
          kT=kboltz*Tm
          ngT=ng
          do kk=1,ng
             wk(kk)=(Eg(kk)-Eth)/kT
             if(wk(kk).gt.700.d0) then
                ngT=max(kk,2)
                exit
             endif
          enddo
          wk(1:ngT)=exp(-wk(1:ngT))
          S=4.d0*pi_c/hplanck*eint(ngT,Eg(1:ngT),f1(1:ngT)*wk(1:ngT))
          SE=4.d0*pi_c/hplanck*eint(ngT,Eg(1:ngT),f2(1:ngT)*wk(1:ngT))
          h_lnS(n,m)=log(max(S,1.d-300))
          h_lnSE(n,m)=log(max(SE,1.d-300))
          h_lnR(n,m)=log(max(h_c(n)*expint1_scaled(h_Eb(n)/kT)+S,1.d-300))
       enddo
       deallocate(Eg,Jg,sg,wk,f1,f2)
    enddo
    !! ---- other elements: Verner et al. (1996) ----
    if(n_el.gt.0) then
       allocate(el_gam(smax,n_el),el_pabs(smax,n_el)) ; el_gam=0.d0 ; el_pabs=0.d0
       open(newunit=u,file='atomic/verner_short.txt',status='old',action='read',iostat=ios)
       if(ios.ne.0) then
          print*,'NEI: cannot open atomic/verner_short.txt'
          stop
       endif
       allocate(vz(1000),vne(1000),vp(6,1000))
       vn=0
       do
          read(u,'(a)',iostat=ios) line
          if(ios.ne.0) exit
          if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
          read(line,*,iostat=ios) rr(1:10)
          if(ios.ne.0) cycle
          vn=vn+1
          vz(vn)=nint(rr(1)) ; vne(vn)=nint(rr(2)) ; vp(:,vn)=rr(5:10)
       enddo
       close(u)
       do e=1,n_el
          do st=1,el_Z(e)
             !! stage st has Z-st+1 electrons
             m=0
             do a=1,vn
                if(vz(a).eq.el_Z(e) .and. vne(a).eq.el_Z(e)-st+1) m=a
             enddo
             if(m.eq.0) then
                print*,'NEI: no Verner cross-section for ',el_sym(e),st
                stop
             endif
             Eth=vp(1,m)*eV
             call rad_grid(Eth,ng,Eg,Jg)
             allocate(sg(ng),f1(ng))
             do kk=1,ng
                sg(kk)=verner_sigma(Eg(kk),vp(:,m))
             enddo
             f1=sg*Jg/Eg
             el_gam(st,e)=4.d0*pi_c/hplanck*eint(ng,Eg,f1)
             f1=sg*Jg
             el_pabs(st,e)=4.d0*pi_c/hplanck*eint(ng,Eg,f1)
             deallocate(Eg,Jg,sg,f1)
          enddo
       enddo
       deallocate(vz,vne,vp)
    endif
    if(flag_mpi.eq.0 .or. my_rank.eq.0) then
       if(rad_field.ge.2) then
          print*,'NEI radiation: tabulated field ',trim(rad_spec_file),' x',rad_dil
       else
          print*,'NEI radiation: J = W*B_nu(T_rad), T_rad=',rad_temp,' W=',rad_dil
       endif
       if(rad_fb) then
          print*,'NEI radiation: radiative energy exchange (heating/losses) on'
       else
          print*,'NEI radiation: rates only (passive tracers: no energy exchange)'
       endif
       do n=1,n_levels
          print'(a,i2,a,es17.9e3,a,f8.3,a)',' NEI H level',n,': photoionisation',h_lin(n,nh),' s^-1, <h nu> =',&
               h_pabs(n)/max(h_lin(n,nh),1.d-300)/eV,' eV'
       enddo
       do e=1,n_el
          do st=1,el_Z(e)
             print'(a,a3,i3,a,es17.9e3,a,f9.3,a)',' NEI ',el_sym(e),st,': photoionisation',el_gam(st,e),&
                  ' s^-1, <h nu> =',el_pabs(st,e)/max(el_gam(st,e),1.d-300)/eV,' eV'
          enddo
       enddo
    endif
  end subroutine nei_rad_init

  !! Read the tabulated field (rad_field=2): lines 'lambda[A] J_lambda[erg s^-1 cm^-2 sr^-1 A^-1]'
  !! ('#' comments), any order of lambda; outside the table J=0. Interpolated log-log.
  subroutine nei_read_spectrum
    double precision,allocatable::lam(:),jl(:)
    double precision::v(2),t1,t2
    character(len=512)::line
    integer::u,ios,n,a,b
    if(len_trim(rad_spec_file).eq.0 .or. trim(rad_spec_file).eq.'none') then
       print*,'NEI: rad_field=2 needs rad_spec_file'
       stop
    endif
    open(newunit=u,file=trim(rad_spec_file),status='old',action='read',iostat=ios)
    if(ios.ne.0) then
       print*,'NEI: cannot open rad_spec_file ',trim(rad_spec_file)
       stop
    endif
    n=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) exit
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       n=n+1
    enddo
    allocate(lam(n),jl(n),spec_lnE(n),spec_lnJ(n))
    rewind(u)
    n=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) exit
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       read(line,*) v
       n=n+1
       lam(n)=v(1) ; jl(n)=v(2)
    enddo
    close(u)
    if(n.lt.2) then
       print*,'NEI: rad_spec_file has fewer than 2 points'
       stop
    endif
    spec_n=n
    !! E = h c/lambda [J]; J_nu = J_lambda lambda^2/c, J_lambda [erg s^-1 cm^-2 sr^-1 A^-1] = 1e7 W m^-3 sr^-1
    do a=1,n
       spec_lnE(a)=log(hplanck*clight/(lam(a)*1.d-10))
       spec_lnJ(a)=log(max(jl(a)*1.d7*(lam(a)*1.d-10)**2/clight,1.d-300))
    enddo
    !! sort by energy (insertion sort)
    do a=2,n
       t1=spec_lnE(a) ; t2=spec_lnJ(a)
       b=a-1
       do while(b.ge.1)
          if(spec_lnE(b).le.t1) exit
          spec_lnE(b+1)=spec_lnE(b) ; spec_lnJ(b+1)=spec_lnJ(b)
          b=b-1
       enddo
       spec_lnE(b+1)=t1 ; spec_lnJ(b+1)=t2
    enddo
    deallocate(lam,jl)
  end subroutine nei_read_spectrum

  !! Mean intensity J_nu [W m^-2 Hz^-1 sr^-1] at photon energy E [J]
  double precision function rad_J(E)
    double precision,intent(in)::E
    double precision::x,w,lE
    integer::lo,hi,mid
    rad_J=0.d0
    if(rad_field.le.1) then
       x=E/(kboltz*rad_temp)
       if(x.lt.700.d0) then
          if(x.lt.1.d-5) then
             rad_J=rad_dil*2.d0*E**3/(hplanck*clight)**2/(x*(1.d0+0.5d0*x))
          else
             rad_J=rad_dil*2.d0*E**3/(hplanck*clight)**2/(exp(x)-1.d0)
          endif
       endif
    else
       lE=log(E)
       if(lE.lt.spec_lnE(1) .or. lE.gt.spec_lnE(spec_n)) return
       lo=1 ; hi=spec_n
       do while(hi-lo.gt.1)
          mid=(lo+hi)/2
          if(spec_lnE(mid).le.lE) then
             lo=mid
          else
             hi=mid
          endif
       enddo
       w=(lE-spec_lnE(lo))/max(spec_lnE(hi)-spec_lnE(lo),1.d-300)
       rad_J=rad_dil*exp((1.d0-w)*spec_lnJ(lo)+w*spec_lnJ(hi))
    endif
  end function rad_J

  !! Photon energy grid from the threshold Eth [J]: E_k = Eth exp((k-1) rad_dl) up to
  !! rad_Emax, truncated where J is negligible; Jg = J(E_k)
  subroutine rad_grid(Eth,ng,Eg,Jg)
    double precision,intent(in)::Eth
    integer,intent(out)::ng
    double precision,allocatable,intent(out)::Eg(:),Jg(:)
    double precision::jmax
    integer::kk,nlast
    ng=max(int(log(rad_Emax/Eth)/rad_dl)+1,2)
    allocate(Eg(ng),Jg(ng))
    do kk=1,ng
       Eg(kk)=Eth*exp(dble(kk-1)*rad_dl)
       Jg(kk)=rad_J(Eg(kk))
    enddo
    jmax=maxval(Jg*Eg)
    nlast=2
    do kk=ng,2,-1
       if(Jg(kk)*Eg(kk).gt.1.d-30*jmax) then
          nlast=min(kk+1,ng)
          exit
       endif
    enddo
    if(nlast.lt.ng) then
       Eg=Eg(1:nlast) ; Jg=Jg(1:nlast)   !(reallocated on assignment)
       ng=nlast
    endif
  end subroutine rad_grid

  !! int f dx on the nodes x(1:n), with ln f linear in x on each interval (exact
  !! for exponential tails); trapezoid where f is not positive
  double precision function eint(n,x,f)
    integer,intent(in)::n
    double precision,intent(in)::x(n),f(n)
    double precision::r,dx
    integer::kk
    eint=0.d0
    do kk=1,n-1
       dx=x(kk+1)-x(kk)
       if(f(kk).gt.0.d0 .and. f(kk+1).gt.0.d0) then
          r=log(f(kk+1)/f(kk))
          if(abs(r).gt.1.d-6) then
             eint=eint+dx*(f(kk+1)-f(kk))/r
          else
             eint=eint+0.5d0*dx*(f(kk)+f(kk+1))
          endif
       else
          eint=eint+0.5d0*dx*(f(kk)+f(kk+1))
       endif
    enddo
  end function eint

  !! Verner et al. (1996) cross-section [m^2] at photon energy E [J];
  !! p = Eth[eV], E0[eV], sigma0[Mb], ya, P, yw
  double precision function verner_sigma(E,p)
    double precision,intent(in)::E,p(6)
    double precision::x
    verner_sigma=0.d0
    if(E.lt.p(1)*eV) return
    x=E/(p(2)*eV)
    verner_sigma=p(3)*1.d-22*((x-1.d0)**2+p(6)**2)*x**(0.5d0*p(5)-5.5d0)*(1.d0+sqrt(x/p(4)))**(-p(5))
  end function verner_sigma

  !! Hydrogen radiative rates [s^-1] into radrat (and the recombination power h_erec)
  subroutine nei_h_radrates(Tphys,ne,act)
    double precision,intent(in)::Tphys(ix,jx,kx),ne(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::u,w,kT,fT,sahainv,SE
    integer::i,j,k,m,n
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       radrat(i,j,k,:,:)=h_lin
       u=(log(min(max(Tphys(i,j,k),nei_T_floor),tab_Tmax))-rt_lnT0)/rt_dlnT
       m=min(max(int(u)+1,1),rt_n-1)
       w=u-dble(m-1)
       kT=kboltz*Tphys(i,j,k)
       !! (n_n/n_p)*_Saha exp(-x_e) = n_e g_n/(2 g_p) (h^2/(2 pi m_e k T_e))^(3/2), g_p=1
       fT=ne(i,j,k)*0.5d0*(hplanck*hplanck/(2.d0*pi_c*m_elec*kT))**1.5d0
       do n=1,n_levels
          sahainv=fT*h_g(n)
          radrat(i,j,k,nh,n)=sahainv*exp((1.d0-w)*h_lnR(n,m)+w*h_lnR(n,m+1))
          SE=exp((1.d0-w)*h_lnSE(n,m)+w*h_lnSE(n,m+1))
          !! spontaneous: 4 pi int sigma (2 h nu^3/c^2) exp(-(h nu - E_n)/k T) dnu = h_c k T
          h_erec(i,j,k,n)=sahainv*(h_c(n)*kT+SE)
       enddo
    enddo; enddo; enddo
  end subroutine nei_h_radrates

  !! Radiative energy source Q (code units: energy density per code time) of the
  !! state Zc of one cell with the current rates: absorbed - emitted power
  double precision function cell_Q(i,j,k,Zc,rho)
    integer,intent(in)::i,j,k
    double precision,intent(in)::Zc(nz),rho
    double precision::qs,qe
    integer::a,b,e,o,s
    qs=0.d0
    do a=1,n_levels
       do b=a+1,n_levels
          qs=qs+(h_Eb(a)-h_Eb(b))*(Zc(a)*h_lin(a,b)-Zc(b)*h_lin(b,a))
       enddo
       qs=qs+Zc(a)*h_pabs(a)-Zc(nh)*h_erec(i,j,k,a)
    enddo
    do e=1,n_el
       o=el_off(e)
       qe=0.d0
       do s=1,el_Z(e)
          qe=qe+Zc(o+s-1)*el_pabs(s,e)-Zc(o+s)*el_rrec(i,j,k,s,e)*(el_chi(s,e)+kboltz*nei_Tc(i,j,k))
       enddo
       qs=qs+el_A(e)*qe
    enddo
    !! free-free emission of all ions (always), and element line emission (nei_lines=1):
    !! - n_e [sum_i z_i^2 n_i/n_H cff sqrt(T) + sum_e A_e sum_s y_s P_s(T)] per H atom
    qs=qs-cell_lines(nei_Tc(i,j,k),Zc,rho)
    !! per H atom [W] -> code units: n_H = rho n0, energy unit n0 mfac gm k T0, time t0
    cell_Q=rho*qs*nei_t0/(mfac*gm*kboltz*T0)
  end function cell_Q

  !! Free-free emission of all ions per H atom [W], n_e sum_i z_i^2 n_i 1.426e-40 g_ff sqrt(T) [W m^-3]
  !! with a mean Gaunt factor g_ff = 1.2 (dominant for fully ionised gas above ~1e6 K), always;
  !! plus, when the line tables are loaded (nei_lines=1), the element line power
  !! n_e sum_e A_e sum_s y_s P_s(T) (stages with y_s < 1e-12 skipped; ln P interpolated linearly in
  !! log10 T, clamped to the table)
  double precision function cell_lines(T,Zc,rho)
    double precision,intent(in)::T,Zc(nz),rho
    double precision,parameter::cff=1.426d-40*1.2d0
    double precision::u,w,qel,sl,y,z2
    integer::m,e,o,s,j
    !! electrons per H atom, and sum of z^2 over the ions per H atom
    qel=Zc(nh) ; z2=Zc(nh)
    do e=1,n_el
       o=el_off(e)
       do j=2,el_nst(e)
          qel=qel+el_A(e)*dble(j-1)*Zc(o+j-1)
          z2=z2+el_A(e)*dble(j-1)**2*Zc(o+j-1)
       enddo
    enddo
    cell_lines=0.d0
    if(allocated(el_lnP)) then
       u=(log10(max(T,1.d0))-lp_lT0)/lp_dlT
       m=min(max(int(u)+1,1),lp_n-1)
       w=min(max(u-dble(m-1),0.d0),1.d0)
       do e=1,n_el
          o=el_off(e)
          sl=0.d0
          do s=1,el_nst(e)-1
             y=Zc(o+s-1)
             if(y.lt.1.d-12) cycle
             sl=sl+y*exp((1.d0-w)*el_lnP(m,s,e)+w*el_lnP(m+1,s,e))
          enddo
          cell_lines=cell_lines+el_A(e)*sl
       enddo
    endif
    cell_lines=(cell_lines+cff*sqrt(T)*z2)*qel*rho*n0
  end function cell_lines

  !! Read atomic/<el>_lines.dat (atomic/make_ionloss.sh) for every element
  subroutine nei_lines_init
    character(len=2048)::line
    double precision,allocatable::v(:),tab(:,:)
    integer::u,ios,e,n,ns,i
    do e=1,n_el
       ns=el_nst(e)
       open(newunit=u,file='atomic/'//trim(el_sym(e))//'_lines.dat',status='old',action='read',iostat=ios)
       if(ios.ne.0) then
          print*,'NEI: nei_lines=1 needs atomic/'//trim(el_sym(e))//'_lines.dat (atomic/make_ionloss.sh '//trim(el_sym(e))//')'
          stop
       endif
       allocate(v(ns+1))
       n=0
       do
          read(u,'(a)',iostat=ios) line
          if(ios.ne.0) exit
          if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
          n=n+1
       enddo
       allocate(tab(n,ns+1))
       rewind(u)
       i=0
       do
          read(u,'(a)',iostat=ios) line
          if(ios.ne.0) exit
          if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
          i=i+1
          read(line,*) v
          tab(i,:)=v
       enddo
       close(u)
       if(.not.allocated(el_lnP)) then
          lp_n=n ; lp_lT0=tab(1,1) ; lp_dlT=(tab(n,1)-tab(1,1))/dble(n-1)
          allocate(el_lnP(lp_n,smax+1,n_el)) ; el_lnP=log(1.d-300)
       else if(n.ne.lp_n .or. abs(tab(1,1)-lp_lT0).gt.1.d-6) then
          print*,'NEI: the line tables must share one temperature grid (',trim(el_sym(e)),')'
          stop
       endif
       el_lnP(1:n,1:ns,e)=log(max(tab(:,2:ns+1),1.d-300))
       deallocate(v,tab)
       if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,a,a,i3,a,f6.2,a,f6.2)',' NEI element ',el_sym(e),&
            ': line emission (CHIANTI), stages',ns,', log T ',lp_lT0,' -',lp_lT0+lp_dlT*dble(lp_n-1)
    enddo
  end subroutine nei_lines_init

  !! Q in all (active) cells for the state Z with the current rates
  subroutine q_apply(Z,rho,Q,act)
    double precision,intent(in)::Z(ix,jx,kx,nz),rho(ix,jx,kx)
    double precision,intent(inout)::Q(ix,jx,kx)
    logical,intent(in),optional::act(ix,jx,kx)
    integer::i,j,k
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       Q(i,j,k)=cell_Q(i,j,k,Z(i,j,k,:),rho(i,j,k))
    enddo; enddo; enddo
  end subroutine q_apply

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
    integer::n,e,n1,n2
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
    do e=1,n_el
       n1=el_off(e) ; n2=el_off(e)+el_nst(e)-1
       s=sum(Z(:,:,:,n1:n2),dim=4)
       do n=n1,n2
          where(s.gt.0.d0)
             Z(:,:,:,n)=Z(:,:,:,n)/s
          elsewhere
             Z(:,:,:,n)=0.d0
          end where
       enddo
       where(s.le.0.d0) Z(:,:,:,n1)=1.d0
    enddo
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
    if(rad_on) R=R+radrat(i,j,k,:,:)
    do a=1,nh
       R(a,a)=0.d0
    enddo
    R=R*nei_t0
  end subroutine cell_rates

  !! Stage-chain rates of element e in one cell, code units:
  !! up(s) = rate s -> s+1, dn(s) = rate s -> s-1 (s = 1..n, up(n) = dn(1) = 0)
  subroutine cell_chain(i,j,k,e,n,up,dn)
    integer,intent(in)::i,j,k,e,n
    double precision,intent(out)::up(n),dn(n)
    if(rad_on) then
       up(1:n-1)=(el_rion(i,j,k,1:n-1,e)+el_gam(1:n-1,e))*nei_t0
    else
       up(1:n-1)=el_rion(i,j,k,1:n-1,e)*nei_t0
    endif
    up(n)=0.d0
    dn(1)=0.d0
    dn(2:n)=el_rrec(i,j,k,1:n-1,e)*nei_t0
  end subroutine cell_chain

  !! Solve (I - hc*M) z = b for a stage chain (tridiagonal, column diagonally
  !! dominant: no pivoting needed), clip at 0, normalise
  subroutine chain_solve(n,hc,up,dn,b)
    integer,intent(in)::n
    double precision,intent(in)::hc,up(n),dn(n)
    double precision,intent(inout)::b(n)
    double precision::cp(n),d,l,u
    integer::s
    !! row s: -hc*up(s-1) z(s-1) + (1+hc*(up(s)+dn(s))) z(s) - hc*dn(s+1) z(s+1) = b(s)
    d=1.d0+hc*(up(1)+dn(1))
    u=-hc*dn(2)
    cp(1)=u/d
    b(1)=b(1)/d
    do s=2,n
       l=-hc*up(s-1)
       d=1.d0+hc*(up(s)+dn(s))-l*cp(s-1)
       if(s.lt.n) then
          u=-hc*dn(s+1)
          cp(s)=u/d
       endif
       b(s)=(b(s)-l*b(s-1))/d
    enddo
    do s=n-1,1,-1
       b(s)=b(s)-cp(s)*b(s+1)
    enddo
    b=max(b,0.d0)
    b=b/sum(b)
  end subroutine chain_solve

  !! Solve (I - hc*M) z = b for the hydrogen block (dense), clip at 0, normalise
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
    double precision::R(nh,nh),b(nh),up(smax+1),dn(smax+1),bz(smax+1)
    integer::i,j,k,e,n,o
    do k=1,kx; do j=1,jx; do i=1,ix
       if(present(act)) then
          if(.not.act(i,j,k)) cycle
       endif
       call cell_rates(i,j,k,R)
       b=rhs(i,j,k,1:nh)
       call block_solve(nh,hc,R,b)
       Z(i,j,k,1:nh)=b
       do e=1,n_el
          n=el_nst(e) ; o=el_off(e)
          call cell_chain(i,j,k,e,n,up(1:n),dn(1:n))
          bz(1:n)=rhs(i,j,k,o:o+n-1)
          call chain_solve(n,hc,up(1:n),dn(1:n),bz(1:n))
          Z(i,j,k,o:o+n-1)=bz(1:n)
       enddo
    enddo; enddo; enddo
  end subroutine lin_stage

  !! F = M Z in all cells with the current rates (code units)
  subroutine rate_apply(Z,F)
    double precision,intent(in)::Z(ix,jx,kx,nz)
    double precision,intent(out)::F(ix,jx,kx,nz)
    double precision::R(nh,nh),up(smax+1),dn(smax+1),y(smax+1)
    integer::i,j,k,a,e,n,o,s
    do k=1,kx; do j=1,jx; do i=1,ix
       call cell_rates(i,j,k,R)
       do a=1,nh
          F(i,j,k,a)=sum(R(:,a)*Z(i,j,k,1:nh))-Z(i,j,k,a)*sum(R(a,:))
       enddo
       do e=1,n_el
          n=el_nst(e) ; o=el_off(e)
          call cell_chain(i,j,k,e,n,up(1:n),dn(1:n))
          y(1:n)=Z(i,j,k,o:o+n-1)
          do s=1,n
             F(i,j,k,o+s-1)=-(up(s)+dn(s))*y(s)
             if(s.gt.1) F(i,j,k,o+s-1)=F(i,j,k,o+s-1)+up(s-1)*y(s-1)
             if(s.lt.n) F(i,j,k,o+s-1)=F(i,j,k,o+s-1)+dn(s+1)*y(s+1)
          enddo
       enddo
    enddo; enddo; enddo
  end subroutine rate_apply

  !! Rates for the state Z: n_e = q n_H and T from the thermal energy
  !! eth = eth0 - rho*(epot(Z)-epot0) + D with feedback (D: radiative energy
  !! gained in the step, rad_fb), eth = eth0 otherwise.
  !! ok=.false. if the thermal energy would not stay positive.
  subroutine state_rates(Z,D,rho,eth0,ep0,ok,act)
    double precision,intent(in)::Z(ix,jx,kx,nz),D(ix,jx,kx),rho(ix,jx,kx)
    double precision,intent(in)::eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(out)::ok
    logical,intent(in),optional::act(ix,jx,kx)
    double precision::eth(ix,jx,kx),ep(ix,jx,kx),Tphys(ix,jx,kx),q(ix,jx,kx)
    ok=.true.
    if(.not.allocated(nei_frz)) then
       allocate(nei_frz(ix,jx,kx)) ; nei_frz=.false.
    endif
    eth=eth0
    if(flag_nei_fb.ge.1) then
       call nei_epot(Z,ep)
       eth=eth0-rho*(ep-ep0)
       if(rad_fb) eth=eth+D
       if(any(eth.le.pr_lim/(gm-1.d0) .and. .not.nei_frz)) then
          ok=.false.
          fail_reason=1 ; fail_ijk=minloc(eth,mask=.not.nei_frz) ; fail_val=minval(eth,mask=.not.nei_frz)
          return
       endif
    endif
    call nei_q(Z,q)
    call nei_temperature(rho,eth,q,Tphys)
    if(nei_tab.le.0) Nexcite=Z(:,:,:,1:nh)   !(only used by the direct rate evaluation)
    call nei_rates(Tphys,q*rho*n0,act)
  end subroutine state_rates

  !! Implicit stage Z = rhs + hc*M(T(Z),n_e(Z)) Z (and with rad_fb the
  !! radiative energy D = rhsD + hc*Q(Z,T)), solved by (damped) fixed-point
  !! iteration on the rates starting from Zguess, Dguess.
  !! single=.true.: one pass with the rates at Zguess (linearly implicit).
  !! rates_ready (optional): the rates at Zguess are already set.
  subroutine implicit_stage(hc,rhs,rhsD,Zguess,Dguess,rho,eth0,ep0,single,Z,D,ok,rates_ready)
    double precision,intent(in)::hc,rhs(ix,jx,kx,nz),Zguess(ix,jx,kx,nz)
    double precision,intent(in)::rhsD(ix,jx,kx),Dguess(ix,jx,kx)
    double precision,intent(in)::rho(ix,jx,kx),eth0(ix,jx,kx),ep0(ix,jx,kx)
    logical,intent(in)::single
    logical,intent(in),optional::rates_ready
    double precision,intent(out)::Z(ix,jx,kx,nz),D(ix,jx,kx)
    logical,intent(out)::ok
    double precision::Znew(ix,jx,kx,nz),Dnew(ix,jx,kx),Qn(ix,jx,kx),change(ix,jx,kx),w
    logical::act(ix,jx,kx)
    integer::it,n
    !! Converged cells drop out of the iteration (act=.false.); with the
    !! direct rate evaluation the rates are still computed on the whole grid.
    Z=Zguess
    Znew=Zguess
    D=Dguess
    Dnew=Dguess
    Qn=0.d0
    act=.true.
    if(allocated(nei_frz)) act=.not.nei_frz
    do it=1,fb_itmax
       ok=.true.
       if(it.gt.1 .or. .not.present(rates_ready)) then
          call state_rates(Z,D,rho,eth0,ep0,ok,act)
       else if(.not.rates_ready) then
          call state_rates(Z,D,rho,eth0,ep0,ok,act)
       endif
       if(.not.ok) return
       call lin_stage(hc,rhs,Znew,act)
       if(rad_fb) then
          call q_apply(Znew,rho,Qn,act)
          if(allocated(nei_Hfix)) Qn=Qn+nei_Hfix
          if(pulse_on) Qn=Qn+nei_Hp
          where(act) Dnew=rhsD+hc*Qn
       endif
       if(single) then
          Z=Znew
          D=Dnew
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
       if(rad_fb) then
          where(act) change=max(change,abs(Dnew-D)/eth0)
          where(act) D=(1.d0-w)*D+w*Dnew
       endif
       act=act .and. (change.ge.fb_tol)
       if(.not.any(act)) return
    enddo
    ok=.false.
    fail_reason=2 ; fail_ijk=maxloc(change,mask=act) ; fail_val=maxval(change,mask=act)
  end subroutine implicit_stage

  !! Advance the ionisation state over dt (nei_order=1: call once per step
  !! after the MHD step; nei_order=2: call with dt/2 before and after it).
  !! Substeps are used if a step fails (no convergence, or with feedback a
  !! thermal energy that would become negative).
  subroutine nei_update(U,dt)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::dt
    double precision::e0,h
    if(flag_nei.le.0) return
    if(ts_dt.le.0.d0) then
       call nei_update_core(U,dt)
       return
    endif
    e0=interior_sum(energy_tp(U))
    call nei_update_core(U,dt)
    nei_acc_net=nei_acc_net+interior_sum(energy_tp(U))-e0
    h=0.d0
    if(allocated(nei_Hfix)) h=h+interior_sum(nei_Hfix)
    if(allocated(cool_H)) h=h+interior_sum(cool_H)
    if(pulse_on) h=h+interior_sum(nei_Hp)
    nei_acc_heat=nei_acc_heat+h*dt
  end subroutine nei_update

  !! thermal + ionisation/excitation energy density (the energy the reaction step changes);
  !! passive runs: the total energy (only the table cooling changes it)
  function energy_tp(U) result(e)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision::e(ix,jx,kx),Z(ix,jx,kx,nz),ep(ix,jx,kx)
    e=U(:,:,:,5)
    if(flag_nei_fb.ge.1) then
       call nei_get_X(U,Z)
       call nei_epot(Z,ep)
       e=e+U(:,:,:,1)*ep
    endif
  end function energy_tp

  !! composition: elements per H atom (asum: the neutral gas has 1+asum particles per H) and the
  !! particles per H when fully ionised (nfull)
  subroutine nei_composition(a,nf)
    double precision,intent(out)::a,nf
    a=asum ; nf=nfull
  end subroutine nei_composition

  !! sum of f times the cell volume over this rank's interior cells (code units)
  double precision function interior_sum(f)
    double precision,intent(in)::f(ix,jx,kx)
    integer::i,j,k,i0,i1,j0,j1,k0,k1
    double precision::vol
    i0=margin(1)+1 ; i1=ix-margin(1)
    j0=1 ; j1=jx ; k0=1 ; k1=kx
    if(ndim.ge.2) then ; j0=margin(2)+1 ; j1=jx-margin(2) ; endif
    if(ndim.ge.3) then ; k0=margin(3)+1 ; k1=kx-margin(3) ; endif
    interior_sum=0.d0
    do k=k0,k1; do j=j0,j1; do i=i0,i1
       vol=dx(i)
       if(ndim.ge.2) vol=vol*dy(j)
       if(ndim.ge.3) vol=vol*dz(k)
       interior_sum=interior_sum+f(i,j,k)*vol
    enddo; enddo; enddo
  end function interior_sum

  !! ionisation/excitation energy rho*epot summed over this rank's interior (code units; 0 for
  !! passive tracers)
  double precision function nei_eion_sum(U)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision::Z(ix,jx,kx,nz),ep(ix,jx,kx)
    nei_eion_sum=0.d0
    if(flag_nei.le.0 .or. flag_nei_fb.le.0) return
    call nei_get_X(U,Z)
    call nei_epot(Z,ep)
    nei_eion_sum=interior_sum(U(:,:,:,1)*ep)
  end function nei_eion_sum

  subroutine nei_update_core(U,dt)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::dt
    double precision::Utmp(ix,jx,kx,nvar_m)
    integer::nsub,isub
    logical::ok
    if(pulse_T.gt.0.d0) call nei_pulse_set(U,dt)
    if(nei_eqmode.ge.1) then
       !! equilibrium ionisation: table losses/heating, then the equilibrium at the same
       !! thermal + ionisation energy (no rate equations, no radiative source Q)
       if(cool_on) call nei_cool_step(U,dt)
       call nei_equilibrate(U)
       return
    endif
    if(rad_fb .and. nei_heat_eq.ge.1 .and. .not.allocated(nei_Hfix)) call nei_set_heating(U)
    if(cool_on) call nei_cool_step(U,dt)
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
          call nei_fail_report(U,dt)
          stop
       endif
    enddo
    U=Utmp
  end subroutine nei_update_core

  !! ===================== Table radiative cooling (cool_file) =====================
  !! For passive NEI runs (flag_nei_fb=0): optically thin losses from an equilibrium loss
  !! curve, n_e n_H Lambda(T) with n_e/n_H(T) from the same table (atomic/radloss_*.dat:
  !! log10T Lambda[W m^3] ... n_e/n_H), T from the passive (fully ionised) equation of
  !! state; minus a fixed heating equal to the initial loss when nei_heat_eq=1. Lambda is
  !! interpolated linearly in log10 Lambda vs log10 T, and is 0 below the table.
  subroutine nei_cool_init
    character(len=512)::line
    double precision::v(6)
    integer::u,ios,n
    cool_on=.false.
    if(len_trim(cool_file).eq.0 .or. trim(cool_file).eq.'none') return
    if(flag_nei_fb.ge.1 .and. nei_eqmode.le.0) then
       print*,'NEI: cool_file (table cooling) is for passive (flag_nei_fb=0) or equilibrium (nei_eqmode=1) runs;'
       print*,'     with non-equilibrium feedback use the self-consistent losses (flag_rad=2)'
       stop
    endif
    open(newunit=u,file=trim(cool_file),status='old',action='read',iostat=ios)
    if(ios.ne.0) then
       print*,'NEI: cannot open cool_file ',trim(cool_file)
       stop
    endif
    n=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) exit
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       n=n+1
    enddo
    allocate(cl_lgT(n),cl_lgL(n),cl_ne(n))
    rewind(u)
    n=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios.ne.0) exit
       if(line(1:1).eq.'#' .or. len_trim(line).eq.0) cycle
       read(line,*) v
       if(n.gt.0) then
          if(v(1).le.cl_lgT(n)) cycle      !(strictly increasing temperatures)
       endif
       n=n+1
       cl_lgT(n)=v(1) ; cl_lgL(n)=log10(max(v(2),1.d-300)) ; cl_ne(n)=v(6)
    enddo
    close(u)
    cl_n=n
    cool_on=.true.
    if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,a,a,i5,a,f6.3,a,f6.3)',' NEI: table cooling from ',trim(cool_file),&
         ',',cl_n,' points, log T',cl_lgT(1),' -',cl_lgT(cl_n)
  end subroutine nei_cool_init

  !! net cooling rate n_e n_H Lambda(T) [W m^-3] for n_H [m^-3] and T [K]
  double precision function cool_loss(nhc,Tk)
    double precision,intent(in)::nhc,Tk
    double precision::lt,w
    integer::m
    cool_loss=0.d0
    if(Tk.le.0.d0) return
    lt=log10(Tk)
    if(lt.lt.cl_lgT(1)) return
    if(lt.ge.cl_lgT(cl_n)) then
       cool_loss=nhc*nhc*cl_ne(cl_n)*10.d0**cl_lgL(cl_n)
       return
    endif
    m=1
    do while(cl_lgT(m+1).lt.lt)
       m=m+1
    enddo
    w=(lt-cl_lgT(m))/(cl_lgT(m+1)-cl_lgT(m))
    cool_loss=nhc*nhc*((1.d0-w)*cl_ne(m)+w*cl_ne(m+1))*10.d0**((1.d0-w)*cl_lgL(m)+w*cl_lgL(m+1))
  end function cool_loss

  !! advance the thermal energy over dt: d eth/dt = H_fix - n_e n_H Lambda(T) (code units),
  !! RK2 substeps limiting the relative temperature change per substep to 5%
  subroutine nei_cool_step(U,dt)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::dt
    double precision::eth(ix,jx,kx),ql,e0,e1,em,tl,h,tk,fac,cfac,r1,r2,nhc,hf,cfa(ix,jx,kx)
    integer::i,j,k,nsub,m_sub
    call nei_eth(U,eth)
    !! T = cfac * eth/rho [K] (passive EOS: N = nfull; feedback: N = 1+asum+q of the
    !! current state, frozen during the step); W m^-3 -> code: t0/(n0 mfac gm k T0)
    cfac=T0*gm*(gm-1.d0)*mfac/nfull
    call nei_cool_cfac(U,cfa)
    fac=nei_t0/(n0*mfac*gm*kboltz*T0)
    if(.not.allocated(cool_H)) then
       allocate(cool_H(ix,jx,kx)) ; cool_H=0.d0
       if(nei_heat_eq.ge.1 .and. nei_heat_val.gt.0.d0) then
          cool_H=nei_heat_val*fac
          if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a)',' NEI: fixed heating (nei_heat_val)',nei_heat_val,' W m^-3'
       else if(nei_heat_eq.ge.1) then
          do k=1,kx; do j=1,jx; do i=1,ix
             cool_H(i,j,k)=cool_loss(U(i,j,k,1)*n0,cfa(i,j,k)*eth(i,j,k)/U(i,j,k,1))*fac
          enddo; enddo; enddo
          if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a)',' NEI: fixed heating = initial table loss, ',&
               maxval(cool_H)/fac,' W m^-3 (rank 0 max)'
       endif
    endif
    do k=1,kx; do j=1,jx; do i=1,ix
       nhc=U(i,j,k,1)*n0 ; hf=cool_H(i,j,k) ; cfac=cfa(i,j,k)
       if(pulse_on) hf=hf+nei_Hp(i,j,k)
       e0=eth(i,j,k)
       tk=cfac*e0/U(i,j,k,1)
       ql=cool_loss(nhc,tk)*fac
       !! number of substeps: |rate| dt <= 0.05 eth
       nsub=max(1,min(100000,ceiling(abs(hf-ql)*dt/(0.05d0*max(e0,1.d-300)))))
       h=dt/dble(nsub)
       e1=e0
       do m_sub=1,nsub
          r1=hf-cool_loss(nhc,cfac*e1/U(i,j,k,1))*fac
          em=max(e1+h*r1,0.5d0*e1)
          r2=hf-cool_loss(nhc,cfac*em/U(i,j,k,1))*fac
          e1=max(e1+0.5d0*h*(r1+r2),0.5d0*e1)
       enddo
       U(i,j,k,5)=U(i,j,k,5)+(e1-e0)
    enddo; enddo; enddo
  end subroutine nei_cool_step

  !! T = cfa * eth/rho [K]: cfa = T0 gm (gm-1) mfac/N with N = nfull (passive) or
  !! 1+asum+q of the state (feedback); hydrogen only: the H-only expressions
  subroutine nei_cool_cfac(U,cfa)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::cfa(ix,jx,kx)
    double precision::q(ix,jx,kx),eth(ix,jx,kx),Tr(ix,jx,kx)
    call nei_electrons_per_H(U,q)
    call nei_eth(U,eth)
    call nei_T_raw(U(:,:,:,1),eth,q,Tr)
    cfa=Tr*U(:,:,:,1)/max(eth,1.d-300)
  end subroutine nei_cool_cfac

  !! radiative source -n_e n_H Lambda [W m^-3] of the table (diagnostic; the fixed heating
  !! is not included, as Q_nei of the self-consistent losses)
  subroutine nei_cool_diag(U,Q)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision,intent(out)::Q(ix,jx,kx)
    double precision::eth(ix,jx,kx),fac,cfa(ix,jx,kx)
    integer::i,j,k
    call nei_eth(U,eth)
    call nei_cool_cfac(U,cfa)
    fac=nei_t0/(n0*mfac*gm*kboltz*T0)
    do k=1,kx; do j=1,jx; do i=1,ix
       Q(i,j,k)=-cool_loss(U(i,j,k,1)*n0,cfa(i,j,k)*eth(i,j,k)/U(i,j,k,1))
    enddo; enddo; enddo
  end subroutine nei_cool_diag

  !! Equilibrium ionisation (nei_eqmode=1, feedback): the ionisation state is set to the
  !! statistical equilibrium (collisional + radiative rates) at the temperature T for
  !! which the thermal + potential energy of each cell equals its present value E:
  !!   eth(T) + rho epot(Z_eq(T)) = E,  eth(T) = T rho (1+asum+q_eq(T))/(T0 gm (gm-1) mfac)
  !! (hydrogen only: the same with asum=0, mfac=1), by a secant iteration on T from the
  !! present temperature. U(5) changes by eth(T) - eth.
  subroutine nei_equilibrate(U)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision::Ut(ix,jx,kx,nvar_m),Z(ix,jx,kx,nz),q(ix,jx,kx),ep(ix,jx,kx),eth0(ix,jx,kx)
    double precision::E(ix,jx,kx),rho(ix,jx,kx),Ta(ix,jx,kx),Tb(ix,jx,kx),Fa(ix,jx,kx),Fb(ix,jx,kx),Tn(ix,jx,kx)
    double precision::ethT(ix,jx,kx),cnorm,err,qw(ix,jx,kx)
    integer::it
    integer,parameter::itmax=60
    rho=U(:,:,:,1)
    call nei_eth(U,eth0)
    call nei_get_X(U,Z)
    call nei_epot(Z,ep)
    E=eth0+rho*ep
    cnorm=T0*gm*(gm-1.d0)*mfac
    call nei_q(Z,q)
    call nei_temperature(rho,eth0,q,Ta)
    Ut=U
    qw=q
    call eq_resid(Ta,Fa)
    Tb=Ta*(1.d0+1.d-3)
    call eq_resid(Tb,Fb)
    do it=1,itmax
       where(abs(Fb-Fa).gt.1.d-300*abs(E))
          Tn=Tb-Fb*(Tb-Ta)/(Fb-Fa)
       elsewhere
          Tn=Tb
       end where
       Tn=min(max(Tn,0.5d0*Tb,nei_T_floor),2.d0*Tb)
       Ta=Tb ; Fa=Fb ; Tb=Tn
       call eq_resid(Tb,Fb)
       err=maxval(abs(Fb)/max(E,1.d-300))
       if(flag_mpi.eq.1) err=mpi_double_interface(err,3)
       if(err.lt.1.d-11) exit
    enddo
    if(it.gt.itmax .and. (flag_mpi.eq.0 .or. my_rank.eq.0)) print*,'NEI equilibrate: not converged',err
    !! final state: populations at Tb, thermal energy E - rho epot
    U(:,:,:,i_tr0:i_tr0+n_tracer-1)=Ut(:,:,:,i_tr0:i_tr0+n_tracer-1)
    U(:,:,:,5)=U(:,:,:,5)+(E-rho*ep-eth0)
  contains
    !! residual eth(T) + rho epot_eq(T) - E (the equilibrium state of T is left in Ut, ep)
    subroutine eq_resid(T,F)
      double precision,intent(in)::T(ix,jx,kx)
      double precision,intent(out)::F(ix,jx,kx)
      double precision::Zt(ix,jx,kx,nz),qt(ix,jx,kx)
      call nei_equilibrium_core(Ut,Tfix=T,quiet=.true.,q0=qw)
      call nei_get_X(Ut,Zt)
      call nei_q(Zt,qt)
      qw=qt
      call nei_epot(Zt,ep)
      if(n_el.gt.0) then
         ethT=T*rho*(1.d0+asum+qt)/cnorm
      else
         ethT=T*rho*(1.d0+qt)/cnorm
      endif
      F=ethT+rho*ep-E
    end subroutine eq_resid
  end subroutine nei_equilibrate

  !! Fixed heating H = -Q of the state U (nei_heat_eq=1): the radiative losses of the
  !! initial state are balanced, so that an initial equilibrium stays in equilibrium.
  !! H is fixed in space (per volume, code units). (Set from the state at the first
  !! reaction step, i.e. the initial condition; recomputed from the state on restart.)
  subroutine nei_set_heating(U)
    double precision,intent(in)::U(ix,jx,kx,nvar_m)
    double precision::Z(ix,jx,kx,nz),D0(ix,jx,kx),eth0(ix,jx,kx),ep0(ix,jx,kx),Q(ix,jx,kx)
    logical::ok
    allocate(nei_Hfix(ix,jx,kx))
    if(nei_heat_val.gt.0.d0) then
       !! given uniform heating [W m^-3] (e.g. on a restart, where the state is not the initial one)
       nei_Hfix=nei_heat_val*nei_t0/(n0*mfac*gm*kboltz*T0)
       if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a)',' NEI: fixed heating (nei_heat_val)',nei_heat_val,' W m^-3'
       return
    endif
    call nei_get_X(U,Z)
    call nei_eth(U,eth0)
    call nei_epot(Z,ep0)
    D0=0.d0
    call state_rates(Z,D0,U(:,:,:,1),eth0,ep0,ok)
    Q=0.d0
    call q_apply(Z,U(:,:,:,1),Q)
    nei_Hfix=-Q
    if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a,es11.4,a)',' NEI: fixed heating H = -Q(initial state), range',&
         minval(-Q)*n0*mfac*gm*kboltz*T0/nei_t0,' to',maxval(-Q)*n0*mfac*gm*kboltz*T0/nei_t0,' W m^-3 (rank 0)'
  end subroutine nei_set_heating

  !! Heating pulse: H(x,t) = H0 exp(-((x-pulse_x0)/pulse_w)^2) for 0 <= t < pulse_tau. On the
  !! first call H0 is set per cell from the state: the energy (thermal + ionisation/excitation)
  !! to take the cell to ionisation equilibrium at pulse_T at its density, / pulse_tau (in a
  !! uniform initial state the same everywhere: the gas at x0 reaches pulse_T if nothing else
  !! acted). Each reaction step over h (ending near the present time) applies H times the
  !! fraction of [time-h/2, time+h/2] inside the pulse (pulse energy accurate to ~h/2).
  subroutine nei_pulse_set(U,h)
    double precision,intent(in)::U(ix,jx,kx,nvar_m),h
    double precision::Ut(ix,jx,kx,nvar_m),Z(ix,jx,kx,nz),q(ix,jx,kx),ep0(ix,jx,kx),ep1(ix,jx,kx)
    double precision::eth0(ix,jx,kx),eth1(ix,jx,kx),Tp(ix,jx,kx),rho(ix,jx,kx),fr,cnorm,fac,dE
    integer::i
    if(.not.allocated(nei_Hpul)) then
       if(.not.(rad_fb .or. nei_eqmode.ge.1)) then
          print*,'NEI heating pulse: needs NEI feedback with radiation (flag_rad=2) or equilibrium mode'
          stop
       endif
       allocate(nei_Hpul(ix,jx,kx),nei_Hp(ix,jx,kx))
       rho=U(:,:,:,1)
       call nei_eth(U,eth0)
       call nei_get_X(U,Z) ; call nei_epot(Z,ep0)
       Ut=U ; Tp=pulse_T
       call nei_equilibrium_core(Ut,Tfix=Tp,quiet=.true.)
       call nei_get_X(Ut,Z) ; call nei_q(Z,q) ; call nei_epot(Z,ep1)
       cnorm=T0*gm*(gm-1.d0)*mfac
       if(n_el.gt.0) then
          eth1=pulse_T*rho*(1.d0+asum+q)/cnorm
       else
          eth1=pulse_T*rho*(1.d0+q)/cnorm
       endif
       do i=1,ix
          nei_Hpul(i,:,:)=max(eth1(i,:,:)+rho(i,:,:)*ep1(i,:,:)-eth0(i,:,:)-rho(i,:,:)*ep0(i,:,:),0.d0) &
               /pulse_tau*exp(-((x(i)-pulse_x0)/pulse_w)**2)
       enddo
       fac=n0*mfac*gm*kboltz*T0/nei_t0
       dE=maxval(nei_Hpul)*pulse_tau
       if(flag_mpi.eq.1) dE=mpi_double_interface(dE,3)
       if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,f10.0,a,es11.4,a,es11.4,a,es11.4,a)',' NEI heating pulse: T =',pulse_T,&
            ' K, peak energy',dE*fac*nei_t0,' J m^-3, peak rate',dE/pulse_tau*fac,' W m^-3, duration',pulse_tau*nei_t0,' s'
    endif
    fr=min(max((pulse_tau-(time-0.5d0*h))/max(h,1.d-300),0.d0),1.d0)
    pulse_on=fr.gt.0.d0
    nei_Hp=fr*nei_Hpul
  end subroutine nei_pulse_set

  !! State of the cell where the last reaction substep failed (start of the step)
  subroutine nei_fail_report(U,dt)
    double precision,intent(in)::U(ix,jx,kx,nvar_m),dt
    double precision::Zf(ix,jx,kx,nz),q(ix,jx,kx),eth(ix,jx,kx),T(ix,jx,kx)
    integer::i,j,k
    character(len=40)::why(3)
    why=[character(len=40)::'thermal energy <= 0 (stage)','no convergence of the iteration',&
         'thermal energy <= 0 (end of step)']
    i=fail_ijk(1) ; j=fail_ijk(2) ; k=fail_ijk(3)
    call nei_get_X(U,Zf) ; call nei_q(Zf,q) ; call nei_eth(U,eth) ; call nei_T_raw(U(:,:,:,1),eth,q,T)
    print'(a,i6,a,a,a,es11.3)',' NEI failure on rank',my_rank,': ',trim(why(max(1,min(3,fail_reason)))),', value',fail_val
    print'(a,3i5,a,3f10.4,a,es11.4)',' cell',i,j,k,' at x,y,z =',x(i),y(j),z(k),'  dt (code) =',dt
    print'(a,es12.5,a,es12.5,a,es12.5,a,f12.1,a,es12.5)',' rho',U(i,j,k,1),' eth',eth(i,j,k),' q',q(i,j,k),&
         ' T [K]',T(i,j,k),'  n_e [m^-3]',q(i,j,k)*U(i,j,k,1)*n0
    print'(a,20es11.3)',' fractions',Zf(i,j,k,:)
    if(allocated(nei_Hfix)) print'(a,es12.4,a)',' fixed heating',nei_Hfix(i,j,k),' (code)'
  end subroutine nei_fail_report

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
  !!  energy; with radiation (rad_fb) the thermal + potential energy also gains
  !!  D1 = int Q dt, integrated with the same scheme (D(0)=0, dD/dt = Q(Z,T)).
  subroutine nei_step(U,h,ok)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in)::h
    logical,intent(out)::ok
    double precision::Z0(ix,jx,kx,nz),Zs(ix,jx,kx,nz),Z1(ix,jx,kx,nz)
    double precision::rhs(ix,jx,kx,nz),F0(ix,jx,kx,nz)
    double precision::eth0(ix,jx,kx),ep0(ix,jx,kx),ep(ix,jx,kx),rho(ix,jx,kx),g
    double precision::D0(ix,jx,kx),Ds(ix,jx,kx),D1(ix,jx,kx),rhsD(ix,jx,kx),Q0(ix,jx,kx)
    integer::n
    rho=U(:,:,:,1)
    call nei_get_X(U,Z0)
    call nei_eth(U,eth0)
    call nei_epot(Z0,ep0)
    D0=0.d0 ; D1=0.d0
    if(.not.allocated(nei_frz)) allocate(nei_frz(ix,jx,kx))
    nei_frz=.false.
    if(flag_nei_fb.ge.1) nei_frz=eth0.le.10.d0*pr_lim/(gm-1.d0)
    if(any(nei_frz)) then
       if(nei_nfrz.eq.0) print'(a,i6,a,i6,a)',' NEI: rank',my_rank,':',count(nei_frz),&
            ' cell(s) at the thermal-energy floor (from the MHD step): reactions frozen there (reported once per rank)'
       nei_nfrz=nei_nfrz+count(nei_frz)
    endif
    if(nei_order.le.1) then
       call implicit_stage(h,Z0,D0,Z0,D0,rho,eth0,ep0,flag_nei_fb.le.0,Z1,D1,ok)
       if(.not.ok) return
    else
       g=2.d0-sqrt(2.d0)
       call state_rates(Z0,D0,rho,eth0,ep0,ok)
       if(.not.ok) return
       call rate_apply(Z0,F0)
       rhs=Z0+0.5d0*g*h*F0
       Q0=0.d0
       if(rad_fb) call q_apply(Z0,rho,Q0)
       if(allocated(nei_Hfix)) Q0=Q0+nei_Hfix
       if(pulse_on) Q0=Q0+nei_Hp
       rhsD=0.5d0*g*h*Q0
       call implicit_stage(0.5d0*g*h,rhs,rhsD,Z0,D0,rho,eth0,ep0,.false.,Zs,Ds,ok,rates_ready=.true.)
       if(.not.ok) return
       rhs=(Zs-(1.d0-g)**2*Z0)/(g*(2.d0-g))
       rhsD=Ds/(g*(2.d0-g))
       call implicit_stage(h*(1.d0-g)/(2.d0-g),rhs,rhsD,Zs,Ds,rho,eth0,ep0,.false.,Z1,D1,ok)
       if(.not.ok) return
    endif
    if(flag_nei_fb.ge.1) then
       do n=1,nz
          where(nei_frz) Z1(:,:,:,n)=Z0(:,:,:,n)
       enddo
       where(nei_frz) D1=0.d0
       call nei_epot(Z1,ep)
       if(.not.rad_fb) D1=0.d0
       if(any(eth0-rho*(ep-ep0)+D1.le.pr_lim/(gm-1.d0) .and. .not.nei_frz)) then
          ok=.false.
          fail_reason=3 ; fail_ijk=minloc(eth0-rho*(ep-ep0)+D1,mask=.not.nei_frz)
          fail_val=minval(eth0-rho*(ep-ep0)+D1,mask=.not.nei_frz)
          return
       endif
       U(:,:,:,5)=U(:,:,:,5)-rho*(ep-ep0)
       if(rad_fb) U(:,:,:,5)=U(:,:,:,5)+D1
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
  !! Hydrogen: steady state of the level rate equations; other elements:
  !! steady state of the stage chain, y(s+1)/y(s) = up(s)/dn(s+1) (in logs).
  subroutine nei_equilibrium_core(U,Tfix,eth,quiet,q0)
    double precision,intent(inout)::U(ix,jx,kx,nvar_m)
    double precision,intent(in),optional::Tfix(ix,jx,kx),eth(ix,jx,kx),q0(ix,jx,kx)
    logical,intent(in),optional::quiet
    double precision::Tphys(ix,jx,kx),dens_H(ix,jx,kx),q(ix,jx,kx),q_new(ix,jx,kx)
    double precision::Z(ix,jx,kx,nz)
    double precision::R(nh,nh),Amat(nh,nh),b(nh),up(smax+1),dn(smax+1),ly(smax+1)
    double precision::change,change_old
    integer::i,j,k,a,it,e,n,o,s
    integer,parameter::itmax=500
    dens_H=U(:,:,:,1)*n0
    q=0.5d0
    if(present(q0)) q=max(q0,1.d-30)    !(warm start)
    change_old=huge(1.d0)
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
          do e=1,n_el
             n=el_nst(e) ; o=el_off(e)
             call cell_chain(i,j,k,e,n,up(1:n),dn(1:n))
             ly(1)=0.d0
             do s=1,n-1
                ly(s+1)=ly(s)+log(max(up(s),1.d-300))-log(max(dn(s+1),1.d-300))
             enddo
             ly(1:n)=exp(ly(1:n)-maxval(ly(1:n)))
             Z(i,j,k,o:o+n-1)=ly(1:n)/sum(ly(1:n))
          enddo
       enddo; enddo; enddo
       call nei_q(Z,q_new)
       q_new=max(q_new,1.d-30)
       change=maxval(abs(log(q_new/q)))
       !! geometric mean (damped) far from convergence or if the change grows; plain
       !! fixed-point update close to it (converges much faster)
       if(change.lt.1.d-2 .and. change.lt.change_old) then
          q=q_new
       else
          q=sqrt(q*q_new)
       endif
       change_old=change
       if(change.lt.1.d-12) exit
    enddo
    if(it.gt.itmax .and. (flag_mpi.eq.0 .or. my_rank.eq.0) .and. .not.present(quiet)) &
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
