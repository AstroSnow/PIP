subroutine nei_relax
!====================================================================
! NEI relaxation test (flag_ini='nei_relax', flag_eqs=MHD, flag_nei=1).
! Uniform static plasma at T = T_norm (rho=1, periodic box).
! The hydrogen level populations start in statistical equilibrium for
! T_init = debug_parameter*T_norm (debug_parameter<=0: T_init=T_norm,
! i.e. an equilibrium-preservation test) and relax towards
! equilibrium. Passive (flag_nei_fb=0): T stays T_norm. Feedback
! (flag_nei_fb=1): the pressure is set to (1+x_p) n_H k T_norm so the
! initial temperature is T_norm; T then evolves with the ionisation
! energy at constant total (thermal + ionisation/excitation) energy.
!====================================================================
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,T0,&
       flag_mhd,flag_pip,flag_nei,debug_parameter,gm,nei_ic_set,&
       flag_nei_fb,i_tr0,n_tracer,n_levels
  use NEI_elements, only:n_el
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_p_fullion,nei_p_factor
  implicit none
  double precision :: ro_h(1:ix,1:jx,1:kx),ro_m(1:ix,1:jx,1:kx)
  double precision :: vx_h(1:ix,1:jx,1:kx),vx_m(1:ix,1:jx,1:kx)
  double precision :: vy_h(1:ix,1:jx,1:kx),vy_m(1:ix,1:jx,1:kx)
  double precision :: vz_h(1:ix,1:jx,1:kx),vz_m(1:ix,1:jx,1:kx)
  double precision :: P_h (1:ix,1:jx,1:kx),P_m (1:ix,1:jx,1:kx)
  double precision :: B_x (1:ix,1:jx,1:kx)
  double precision :: B_y (1:ix,1:jx,1:kx)
  double precision :: B_z (1:ix,1:jx,1:kx)
  double precision :: Tinit(1:ix,1:jx,1:kx),q(1:ix,1:jx,1:kx)
  double precision start(3),end(3)
  integer n

  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1) then
     print*,'nei_relax needs flag_eqs=MHD and flag_nei=1'
     stop
  endif

  start(:)=0.0d0 ; end(:)=1.0d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo

  ro_m=1.0d0
  P_m=2.0d0/gm      !! Te = 0.5*gm*p/rho = 1  <=>  T = T_norm
  !! with other elements: pressure of the fully ionised gas at T = T_norm
  if(n_el.gt.0) then
     Tinit=T0
     call nei_p_fullion(ro_m,Tinit,P_m)
  endif
  vx_m=0.0d0 ; vy_m=0.0d0 ; vz_m=0.0d0
  B_x=0.5d0 ; B_y=0.0d0 ; B_z=0.0d0
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0

  call setcq(ro_m,vx_m,vy_m,vz_m,p_m,B_x,B_y,B_z, &
       ro_h,vx_h,vy_h,vz_h,p_h)

  if(debug_parameter.gt.0.d0) then
     Tinit=debug_parameter*T0
  else
     Tinit=T0
  endif
  call nei_set_equilibrium_T(U_m,Tinit)
  nei_ic_set=.true.

  !! with feedback: p = (1+x_p) n_H k T_norm, i.e. Te=0.5*gm*p/rho=(1+x_p)/2;
  !! with helium p = N n_H k T_norm, N = 1+A+q: p = rho*(1+A+q)/(gm(1+4A))
  if(flag_nei_fb.ge.1) then
     if(n_el.gt.0) then
        Tinit=T0
        call nei_p_fullion(ro_m,Tinit,P_m)
        call nei_p_factor(U_m,q)
        P_m=P_m*q
     else
        P_m=(1.0d0+U_m(:,:,:,i_tr0+n_levels)/U_m(:,:,:,1))*ro_m/gm
     endif
     U_m(:,:,:,5)=P_m/(gm-1.0d0)+0.5d0*(B_x**2+B_y**2+B_z**2)
  endif

  if(tend.lt.0.0) tend=1.0d0
  if(dtout.lt.0.0) dtout=tend/10.0d0
end subroutine nei_relax
