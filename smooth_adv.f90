subroutine smooth_adv
!====================================================================
! Smooth advection test (flag_ini='smooth_adv'): entropy wave
! rho = 1 + 0.2 sin(2 pi x) [2D: sin(2 pi (x+y))], v = (1,0,0) [2D: (1,1,0)],
! p = 1/gm, B = (1,0,0) for MHD [2D: (1,1,0)/sqrt2], periodic unit box. The exact solution
! after t = 1 is the initial state: measures the order of accuracy of the scheme.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,flag_bnd,dtout,tend,flag_mhd,gm,ndim,x,y
  use model_rot, only:set_coordinate,setcq
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: start(3),end(3)
  integer :: i,j,n
  start=0.d0 ; end=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo
  vx_m=1.d0 ; vy_m=0.d0 ; vz_m=0.d0 ; B_x=0.d0 ; B_y=0.d0 ; B_z=0.d0
  do j=1,jx; do i=1,ix
     if(ndim.ge.2) then
        ro_m(i,j,:)=1.d0+0.2d0*sin(2.d0*pi*(x(i)+y(j)))
     else
        ro_m(i,j,:)=1.d0+0.2d0*sin(2.d0*pi*x(i))
     endif
  enddo; enddo
  if(ndim.ge.2) vy_m=1.d0
  if(flag_mhd.eq.1) then
     if(ndim.ge.2) then
        B_x=1.d0/sqrt(2.d0) ; B_y=1.d0/sqrt(2.d0)
     else
        B_x=1.d0
     endif
  endif
  P_m=1.d0/gm
  ro_h=ro_m ; P_h=P_m ; vx_h=vx_m ; vy_h=vy_m ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  if(tend.lt.0.0) tend=1.d0
  if(dtout.lt.0.0) dtout=tend
end subroutine smooth_adv
