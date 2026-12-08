subroutine hc_sine
!====================================================================
! Heat-conduction test (flag_ini='hc_sine'), HD or MHD, 1D or 2D, unit box.
! rho = 1, te = gm p/rho = 1 + A f(x,y), v = 0; MHD: B = (1,0,0) (field-aligned
! conduction along x; in 2D use flag_eqs=HD for isotropic conduction).
!   debug_parameter = 0: f = sin(2 pi x) [* sin(2 pi y) in 2D, HD], periodic boundaries
!   debug_parameter = 1: f = cos(pi x), zero-flux (free) boundaries in x
!   debug_parameter = 2: f = sin(2 pi x) sin(2 pi y) with B = 0 (MHD: isotropic conduction), periodic
!   debug_parameter = 3: te = 1 + 9 (1 + tanh((x-0.5)/0.02))/2 (saturation test), free boundaries in x
!   debug_parameter = 4: f = sin(2 pi (x+y[+z])) with B along (1,1[,1]) (2D/3D): conduction along the
!                        field with all cross terms; decays as exp(-gm(gm-1) kapper ndim (2 pi)^2 t)
! In 3D the modes 0 (HD) and 2 are sin(2 pi x) sin(2 pi y) sin(2 pi z).
! A = 1e-2. With constant conductivity (hc_type=0) the mode decays as
! exp(-gm (gm-1) kapper k^2 t), k^2 = (2 pi)^2 [2 (2 pi)^2 in 2D], pi^2 for the cosine.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,flag_bnd,dtout,tend,flag_mhd,gm,ndim,x,y,z,debug_parameter
  use model_rot, only:set_coordinate,setcq
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: start(3),end(3),amp,te
  integer :: i,j,k,n
  double precision :: sz
  amp=1.d-2
  start=0.d0 ; end=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo
  if(debug_parameter.gt.0.5d0 .and. (debug_parameter.lt.1.5d0 .or. (debug_parameter.gt.2.5d0 .and. debug_parameter.lt.3.5d0))) then
     flag_bnd(1)=10 ; flag_bnd(2)=10
  endif
  do k=1,kx; do j=1,jx; do i=1,ix
     sz=1.d0
     if(ndim.ge.3) sz=sin(2.d0*pi*z(k))
     if(debug_parameter.gt.3.5d0) then
        if(ndim.ge.3) then
           te=1.d0+amp*sin(2.d0*pi*(x(i)+y(j)+z(k)))
        else
           te=1.d0+amp*sin(2.d0*pi*(x(i)+y(j)))
        endif
     else if(debug_parameter.gt.2.5d0) then
        te=1.d0+4.5d0*(1.d0+tanh((x(i)-0.5d0)/0.02d0))
     else if(debug_parameter.gt.1.5d0) then
        te=1.d0+amp*sin(2.d0*pi*x(i))*sin(2.d0*pi*y(j))*sz
     else if(debug_parameter.gt.0.5d0) then
        te=1.d0+amp*cos(pi*x(i))
     else if(ndim.ge.2 .and. flag_mhd.eq.0) then
        te=1.d0+amp*sin(2.d0*pi*x(i))*sin(2.d0*pi*y(j))*sz
     else
        te=1.d0+amp*sin(2.d0*pi*x(i))
     endif
     ro_m(i,j,k)=1.d0 ; P_m(i,j,k)=te/gm
  enddo; enddo; enddo
  vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0
  B_x=0.d0 ; B_y=0.d0 ; B_z=0.d0
  if(flag_mhd.eq.1 .and. (debug_parameter.lt.1.5d0 .or. (debug_parameter.gt.2.5d0 .and. debug_parameter.lt.3.5d0))) B_x=1.d0
  if(flag_mhd.eq.1 .and. debug_parameter.gt.3.5d0) then
     B_x=1.d0/sqrt(dble(ndim)) ; B_y=1.d0/sqrt(dble(ndim))
     if(ndim.ge.3) B_z=1.d0/sqrt(dble(ndim))
  endif
  ro_h=ro_m ; P_h=P_m ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  if(tend.lt.0.0) tend=0.01d0
  if(dtout.lt.0.0) dtout=tend/10.d0
end subroutine hc_sine
