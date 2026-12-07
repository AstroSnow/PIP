subroutine nei_wave
!====================================================================
! Smooth coupled NEI test (flag_ini='nei_wave', flag_eqs=MHD,
! flag_nei=1): uniform flow v=(1,0,0) in a periodic box [0,1] with a
! sinusoidal density rho = 1 + 0.3 sin(2 pi x) at uniform pressure
! (so the temperature varies), B=(0.5,0.5,0). The hydrogen level
! populations start in statistical equilibrium for
! T_init = debug_parameter * T_norm * Te (Te = 0.5*gm*p/rho), i.e. out
! of equilibrium, and ionise/recombine while being advected; with
! feedback the energy exchange also drives sound waves. The solution
! is smooth, for convergence tests of the coupled time integration.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,T0,x,&
       flag_mhd,flag_pip,flag_nei,debug_parameter,gm,nei_ic_set
  use NEI_elements, only:n_el
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_T_fullion
  implicit none
  double precision :: ro_h(1:ix,1:jx,1:kx),ro_m(1:ix,1:jx,1:kx)
  double precision :: vx_h(1:ix,1:jx,1:kx),vx_m(1:ix,1:jx,1:kx)
  double precision :: vy_h(1:ix,1:jx,1:kx),vy_m(1:ix,1:jx,1:kx)
  double precision :: vz_h(1:ix,1:jx,1:kx),vz_m(1:ix,1:jx,1:kx)
  double precision :: P_h (1:ix,1:jx,1:kx),P_m (1:ix,1:jx,1:kx)
  double precision :: B_x (1:ix,1:jx,1:kx)
  double precision :: B_y (1:ix,1:jx,1:kx)
  double precision :: B_z (1:ix,1:jx,1:kx)
  double precision :: Tinit(1:ix,1:jx,1:kx)
  double precision start(3),end(3),fac
  integer i,n

  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1) then
     print*,'nei_wave needs flag_eqs=MHD and flag_nei=1'
     stop
  endif

  start(:)=0.0d0 ; end(:)=1.0d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo

  do i=1,ix
     ro_m(i,:,:)=1.0d0+0.3d0*sin(2.0d0*pi*x(i))
  enddo
  P_m=2.0d0/gm      !! Te = 0.5*gm*p/rho = 1/rho
  vx_m=1.0d0 ; vy_m=0.0d0 ; vz_m=0.0d0
  B_x=0.5d0 ; B_y=0.5d0 ; B_z=0.0d0
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0

  call setcq(ro_m,vx_m,vy_m,vz_m,p_m,B_x,B_y,B_z, &
       ro_h,vx_h,vy_h,vz_h,p_h)

  fac=debug_parameter
  if(fac.le.0.d0) fac=1.d0
  Tinit=fac*T0*0.5d0*gm*P_m/ro_m
  !! with other elements: fully ionised temperature of the mixture
  if(n_el.gt.0) then
     call nei_T_fullion(ro_m,P_m,Tinit)
     Tinit=fac*Tinit
  endif
  call nei_set_equilibrium_T(U_m,Tinit)
  nei_ic_set=.true.

  if(tend.lt.0.0) tend=1.0d0
  if(dtout.lt.0.0) dtout=tend/10.0d0
end subroutine nei_wave
