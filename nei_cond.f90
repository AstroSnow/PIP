subroutine nei_cond
!====================================================================
! NEI + heat conduction test (flag_ini='nei_cond', flag_eqs=MHD,
! flag_nei=1). Static periodic box, B=(1,0,0), proton fraction
! x_p = 0.5 + 0.4 sin(2 pi x) (bound hydrogen in the ground level),
! rho = 1.5/(1+x_p) at uniform pressure p = 1.5/gm, so that with NEI
! feedback (p = (1+x_p) n_H k T) the true temperature is uniform
! (T = T_norm). Heat conduction must then leave the state unchanged;
! the fully ionised temperature 0.5*gm*p/rho = (1+x_p)/2*... is not
! uniform. Use a small L_norm so that the reactions are negligible.
! With helium (nei_he=1): He II fraction y_2 = 0.5 - 0.4 sin(2 pi x)
! (rest He I), q = x_p + A y_2, rho = 1.5/(1+A+q) at uniform
! p = 1.5/(gm(1+4A)), again a uniform true temperature T_norm.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,x,&
       flag_mhd,flag_pip,flag_nei,gm,nei_ic_set,i_tr0,n_tracer,n_levels,nei_he,he_abund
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
  double precision :: xp(1:ix,1:jx,1:kx),y2(1:ix,1:jx,1:kx)
  double precision start(3),end(3)
  integer i,n

  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1) then
     print*,'nei_cond needs flag_eqs=MHD and flag_nei=1'
     stop
  endif

  start(:)=0.0d0 ; end(:)=1.0d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo

  do i=1,ix
     xp(i,:,:)=0.5d0+0.4d0*sin(2.0d0*pi*x(i))
  enddo
  ro_m=1.5d0/(1.0d0+xp)
  P_m=1.5d0/gm
  if(nei_he.ge.1) then
     do i=1,ix
        y2(i,:,:)=0.5d0-0.4d0*sin(2.0d0*pi*x(i))
     enddo
     ro_m=1.5d0/(1.0d0+he_abund+xp+he_abund*y2)
     P_m=1.5d0/(gm*(1.0d0+4.0d0*he_abund))
  endif
  vx_m=0.0d0 ; vy_m=0.0d0 ; vz_m=0.0d0
  B_x=1.0d0 ; B_y=0.0d0 ; B_z=0.0d0
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0

  call setcq(ro_m,vx_m,vy_m,vz_m,p_m,B_x,B_y,B_z, &
       ro_h,vx_h,vy_h,vz_h,p_h)

  U_m(:,:,:,i_tr0:i_tr0+n_tracer-1)=0.0d0
  U_m(:,:,:,i_tr0)=ro_m*(1.0d0-xp)
  U_m(:,:,:,i_tr0+n_levels)=ro_m*xp
  if(nei_he.ge.1) then
     U_m(:,:,:,i_tr0+n_levels+1)=ro_m*(1.0d0-y2)
     U_m(:,:,:,i_tr0+n_levels+2)=ro_m*y2
  endif
  nei_ic_set=.true.

  if(tend.lt.0.0) tend=0.1d0
  if(dtout.lt.0.0) dtout=tend/10.0d0
end subroutine nei_cond
