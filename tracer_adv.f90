subroutine tracer_adv
!====================================================================
! Passive tracer advection test (flag_ini='tracer_adv', flag_eqs=MHD,
! n_tracer>=0; n_tracer=0 gives the same flow without tracers). Uniform flow v=(1,1,0) (1D: v=(1,0,0)) in a periodic
! unit box, uniform pressure and field, with a square density contrast
! (a contact discontinuity) and a top-hat tracer offset from it:
!   X_1 = 1 inside a circle (1D: interval) of radius 0.2 at (0.35,0.5)
!   X_2 = 1 - X_1                 (if n_tracer>=2)
!   X_k = (1+sin(2 pi x))/2       (k>=3, smooth profile)
! After t=1 the exact solution equals the initial state, so the test
! checks dispersion/diffusion, boundedness 0<=X<=1 and sum(X_1+X_2)=1.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,ndim,x,y,&
       n_tracer,i_tr0,flag_mhd,flag_pip
  use model_rot, only:set_coordinate,setcq
  implicit none
  double precision :: ro_h(1:ix,1:jx,1:kx),ro_m(1:ix,1:jx,1:kx)
  double precision :: vx_h(1:ix,1:jx,1:kx),vx_m(1:ix,1:jx,1:kx)
  double precision :: vy_h(1:ix,1:jx,1:kx),vy_m(1:ix,1:jx,1:kx)
  double precision :: vz_h(1:ix,1:jx,1:kx),vz_m(1:ix,1:jx,1:kx)
  double precision :: P_h (1:ix,1:jx,1:kx),P_m (1:ix,1:jx,1:kx)
  double precision :: B_x (1:ix,1:jx,1:kx)
  double precision :: B_y (1:ix,1:jx,1:kx)
  double precision :: B_z (1:ix,1:jx,1:kx)
  double precision :: X1(1:ix,1:jx,1:kx)
  double precision start(3),end(3),yy,r2
  integer i,j,k,n

  if(flag_mhd.ne.1 .or. flag_pip.ne.0) then
     print*,'tracer_adv needs flag_eqs=MHD'
     stop
  endif

  start(1)=0.0d0 ;end(1)=1.0d0
  start(2)=0.0d0 ;end(2)=1.0d0
  start(3)=0.0d0 ;end(3)=1.0d0
  call set_coordinate(start,end)

  !! periodic by default
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo

  do k=1,kx; do j=1,jx; do i=1,ix
     if(ndim.ge.2) then
        yy=y(j)
     else
        yy=0.5d0
     endif
     !! density: square (1D: interval) of contrast 2 centred at 0.5
     if(abs(x(i)-0.5d0).lt.0.25d0 .and. abs(yy-0.5d0).lt.0.25d0) then
        ro_m(i,j,k)=2.0d0
     else
        ro_m(i,j,k)=1.0d0
     endif
     !! tracer 1: top-hat circle offset from the density square
     r2=(x(i)-0.35d0)**2+(yy-0.5d0)**2
     if(r2.lt.0.2d0**2) then
        X1(i,j,k)=1.0d0
     else
        X1(i,j,k)=0.0d0
     endif
  enddo; enddo; enddo

  vx_m=1.0d0
  if(ndim.ge.2) then
     vy_m=1.0d0
  else
     vy_m=0.0d0
  endif
  vz_m=0.0d0
  P_m=1.0d0
  B_x=0.5d0 ; B_y=0.0d0 ; B_z=0.0d0
  !! unused neutral arrays (MHD only)
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0

  call setcq(ro_m,vx_m,vy_m,vz_m,p_m,B_x,B_y,B_z, &
       ro_h,vx_h,vy_h,vz_h,p_h)

  !! tracers are stored as rho*X
  if(n_tracer.ge.1) U_m(:,:,:,i_tr0)=ro_m*X1
  if(n_tracer.ge.2) U_m(:,:,:,i_tr0+1)=ro_m*(1.0d0-X1)
  do n=3,n_tracer
     do i=1,ix
        U_m(i,:,:,i_tr0+n-1)=ro_m(i,:,:)*0.5d0*(1.0d0+sin(2.0d0*pi*x(i)))
     enddo
  enddo

  if(tend.lt.0.0) tend=1.0d0
  if(dtout.lt.0.0) dtout=tend/10.0d0
end subroutine tracer_adv
