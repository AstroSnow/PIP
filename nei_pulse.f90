subroutine nei_pulse
!====================================================================
! Heating pulse in a uniform magnetised slab, 1D (flag_ini='nei_pulse', flag_eqs=MHD,
! ndim=1, flag_nei=1): for over-ionisation (ionisation lagging behind cooling).
!  - x in [-pulse_box, pulse_box] L0 (pulse_box = domain_x/2 if domain_x > 0, else 100),
!    open (zero-gradient) boundaries; uniform density rho = 1 (n_H = n_norm), at rest,
!    transverse field B_y = B0 = 1 (B perpendicular to x: the heated gas expands against
!    the magnetic pressure).
!  - T_init: the temperature at which the equilibrium gas has p = beta B0^2/2 (beta of the
!    actual gas; T_norm sets T_init, as sprec_nei); NEI tracers in statistical equilibrium
!    at T_init. With nei_heat_eq=1 a fixed heating = initial losses keeps the background static.
!  - The heating pulse (NEI_rot, settings pulse_T, pulse_w, pulse_tau, pulse_x0): Gaussian in
!    x, for 0 <= t < pulse_tau, with the energy that takes the gas at pulse_x0 to ionisation
!    equilibrium at pulse_T. The heated gas ionises (NEI: with a lag), expands and cools
!    adiabatically and radiatively; ionisation that outlasts the cooling is over-ionised.
! At fixed beta, T_init, L0 and pulse parameters, runs at different n_norm have the same
! dynamics in code units (v_A fixed); only the atomic time scales (proportional to 1/n)
! change relative to the dynamical ones.
!====================================================================
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,beta,gm,domain_x,&
       flag_mhd,flag_pip,flag_nei,flag_nei_fb,nei_ic_set,ndim,flag_mpi,my_rank,pulse_T
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_T_fullion,nei_p_fullion,nei_p_factor
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: Tinit(ix,jx,kx),Tfull(ix,jx,kx),Tnew(ix,jx,kx),f(ix,jx,kx),start(3),end(3),B0,xl
  integer :: n
  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1 .or. ndim.ne.1) then
     print*,'nei_pulse needs flag_eqs=MHD, flag_nei=1, ndim=1'
     stop
  endif
  xl=100.d0
  if(domain_x.gt.0.d0) xl=0.5d0*domain_x
  start(1)=-xl ; end(1)=xl
  start(2)=-1.d0 ; end(2)=1.d0
  start(3)=-1.d0 ; end(3)=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=10
  enddo
  B0=1.d0
  ro_m=1.d0 ; vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0
  B_x=0.d0 ; B_y=B0 ; B_z=0.d0
  P_m=beta*B0**2/2.d0
  call nei_T_fullion(ro_m,P_m,Tfull)
  Tinit=Tfull
  ro_h=ro_m ; P_h=P_m ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  call nei_set_equilibrium_T(U_m,Tinit)
  !! T_init of the equilibrium gas at p = beta/2 (as sprec_nei)
  do n=1,100
     call nei_p_factor(U_m,f)             !(N_eq/Nfull)
     Tnew=Tfull/f
     if(maxval(abs(Tnew/Tinit-1.d0)).lt.1.d-13) exit
     Tinit=Tnew
     call nei_set_equilibrium_T(U_m,Tinit)
  enddo
  if(flag_nei_fb.le.0) call nei_p_fullion(ro_m,Tinit,P_m)
  U_m(:,:,:,5)=P_m/(gm-1.d0)+0.5d0*(B_x**2+B_y**2+B_z**2)
  nei_ic_set=.true.
  if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a,f10.0,a)',' nei_pulse: T_init =',Tinit(1,1,1),&
       ' K, pulse to',pulse_T,' K'
  if(tend.lt.0.0) tend=100.d0
  if(dtout.lt.0.0) dtout=1.d0
end subroutine nei_pulse
