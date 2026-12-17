subroutine riemann1d
!====================================================================
! 1D Riemann problems (flag_ini='riemann1d', MHD), x in [0,1], jump at 0.5,
! zero-gradient boundaries:
!   debug_parameter = 0: Sod (rho,p) = (1,1) | (0.125,0.1), v = 0, B = 0
!   debug_parameter = 1: Brio-Wu (rho,p,By) = (1,1,1) | (0.125,0.1,-1), Bx = 0.75
!====================================================================
  use globalvar,only:ix,jx,kx,flag_bnd,dtout,tend,x,debug_parameter
  use model_rot, only:set_coordinate,setcq
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: start(3),end(3)
  integer :: i,n
  start=0.d0 ; end=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=10
  enddo
  vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0 ; B_x=0.d0 ; B_y=0.d0 ; B_z=0.d0
  do i=1,ix
     if(x(i).lt.0.5d0) then
        ro_m(i,:,:)=1.d0 ; P_m(i,:,:)=1.d0
        if(debug_parameter.gt.0.5d0) B_y(i,:,:)=1.d0
     else
        ro_m(i,:,:)=0.125d0 ; P_m(i,:,:)=0.1d0
        if(debug_parameter.gt.0.5d0) B_y(i,:,:)=-1.d0
     endif
  enddo
  if(debug_parameter.gt.0.5d0) B_x=0.75d0
  ro_h=ro_m ; P_h=P_m ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  if(tend.lt.0.0) tend=0.15d0
  if(dtout.lt.0.0) dtout=tend
end subroutine riemann1d
