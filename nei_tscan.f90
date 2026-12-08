subroutine nei_tscan
!====================================================================
! Equilibrium loss curve of the NEI atomic model (flag_ini='nei_tscan', MHD,
! flag_nei=1, ndim=1): cell i has log10 T = 3.7 + 0.05 (i - margin - 1) (ix cells),
! density rho = 1 (n_H = n_norm), in NEI statistical equilibrium at that temperature
! (nei_set_equilibrium_T; with flag_rad=2 the radiative rates of the radiation field,
! rad_dil=0: no field). The first output (t=0) gives Q_nei [W m^-3] and ne_nei, so
! Lambda(T) = -Q/(n_e n_H) (tools/nei_lambda.py). No dynamics are intended (tend small).
!====================================================================
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,T0,margin,nei_ic_set,flag_nei_fb,gm
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_p_fullion,nei_p_factor
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: Tc(ix,jx,kx),f(ix,jx,kx),start(3),end(3)
  integer :: i,n
  start=0.d0 ; end=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=10
  enddo
  do i=1,ix
     Tc(i,:,:)=10.d0**(3.7d0+0.05d0*dble(i-margin(1)-1))
  enddo
  ro_m=1.d0 ; vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0 ; B_x=1.d0 ; B_y=0.d0 ; B_z=0.d0
  call nei_p_fullion(ro_m,Tc,P_m)
  ro_h=ro_m ; P_h=P_m ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  call nei_set_equilibrium_T(U_m,Tc)
  !! with feedback: the pressure of the equilibrium particle number at Tc
  if(flag_nei_fb.ge.1) then
     call nei_p_factor(U_m,f)
     P_m=P_m*f
     U_m(:,:,:,5)=P_m/(gm-1.d0)+0.5d0*B_x**2
  endif
  nei_ic_set=.true.
  if(tend.lt.0.0) tend=1.d-6
  if(dtout.lt.0.0) dtout=tend
end subroutine nei_tscan
