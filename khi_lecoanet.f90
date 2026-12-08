subroutine khi_lecoanet
!====================================================================
! Kelvin-Helmholtz benchmark of Lecoanet et al. (2016, MNRAS 455, 4274)
! (flag_ini='khi_lecoanet', MHD with B=0, 2D, n_tracer>=1 for the dye):
! periodic box x in [0,1], z (= y) in [0,2], two shear layers at z1=0.5, z2=1.5,
!   u   = U [tanh((z-z1)/a) - tanh((z-z2)/a) - 1],      U = 1, a = 0.05
!   rho = 1 + (drho/rho)/2 [tanh((z-z1)/a) - tanh((z-z2)/a)],  drho/rho = debug_parameter
!   v_z = A sin(2 pi x) [exp(-(z-z1)^2/s^2) + exp(-(z-z2)^2/s^2)],  A = 0.01, s = 0.2
!   p = P0 = 10, dye c = [tanh((z-z1)/a) - tanh((z-z2)/a)]/2 + 1/2 ... (tracer 1 = c)
! Smooth initial conditions: a converged solution exists (Lecoanet et al. 2016).
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,flag_bnd,dtout,tend,x,y,debug_parameter,n_tracer,i_tr0,U_m,ndim
  use model_rot, only:set_coordinate,setcq
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: start(3),end(3),a,z1,z2,s,amp,drho,prof
  integer :: i,j,n
  if(ndim.ne.2) then
     print*,'khi_lecoanet needs ndim=2'
     stop
  endif
  start=0.d0 ; end=1.d0 ; end(2)=2.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo
  a=0.05d0 ; z1=0.5d0 ; z2=1.5d0 ; s=0.2d0 ; amp=0.01d0 ; drho=debug_parameter
  B_x=0.d0 ; B_y=0.d0 ; B_z=0.d0 ; vz_m=0.d0
  do j=1,jx; do i=1,ix
     prof=tanh((y(j)-z1)/a)-tanh((y(j)-z2)/a)
     vx_m(i,j,:)=prof-1.d0
     ro_m(i,j,:)=1.d0+0.5d0*drho*prof
     vy_m(i,j,:)=amp*sin(2.d0*pi*x(i))*(exp(-(y(j)-z1)**2/s**2)+exp(-(y(j)-z2)**2/s**2))
  enddo; enddo
  P_m=10.d0
  ro_h=ro_m ; P_h=P_m ; vx_h=vx_m ; vy_h=vy_m ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  if(n_tracer.ge.1) then
     do j=1,jx
        U_m(:,j,:,i_tr0)=U_m(:,j,:,1)*0.5d0*(tanh((y(j)-z1)/a)-tanh((y(j)-z2)/a))
     enddo
  endif
  if(tend.lt.0.0) tend=6.d0
  if(dtout.lt.0.0) dtout=1.d0
end subroutine khi_lecoanet
