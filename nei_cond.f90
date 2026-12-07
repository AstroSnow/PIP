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
! With other elements: helium (if listed) He II fraction y_2 = 0.5 - 0.4
! sin(2 pi x) (rest He I), other elements neutral; q = x_p + A_He y_2,
! rho = 1.5/(1+sum A+q) at uniform p = 1.5/(gm mfac), again a uniform
! true temperature T_norm.
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,x,&
       flag_mhd,flag_pip,flag_nei,gm,nei_ic_set,i_tr0,n_tracer,n_levels
  use NEI_elements, only:n_el,el_sym,el_off,el_A,el_mass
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
  double precision start(3),end(3),asum,mfac,ahe
  integer e,ehe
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
  if(n_el.gt.0) then
     asum=0.d0 ; mfac=1.d0 ; ahe=0.d0 ; ehe=0
     do e=1,n_el
        asum=asum+el_A(e) ; mfac=mfac+el_A(e)*dble(el_mass(e))
        if(trim(el_sym(e)).eq.'he') then
           ahe=el_A(e) ; ehe=e
        endif
     enddo
     y2=0.d0
     if(ehe.gt.0) then
        do i=1,ix
           y2(i,:,:)=0.5d0-0.4d0*sin(2.0d0*pi*x(i))
        enddo
     endif
     ro_m=1.5d0/(1.0d0+asum+xp+ahe*y2)
     P_m=1.5d0/(gm*mfac)
  endif
  vx_m=0.0d0 ; vy_m=0.0d0 ; vz_m=0.0d0
  B_x=1.0d0 ; B_y=0.0d0 ; B_z=0.0d0
  ro_h=0.d0 ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0 ; P_h=0.d0

  call setcq(ro_m,vx_m,vy_m,vz_m,p_m,B_x,B_y,B_z, &
       ro_h,vx_h,vy_h,vz_h,p_h)

  U_m(:,:,:,i_tr0:i_tr0+n_tracer-1)=0.0d0
  U_m(:,:,:,i_tr0)=ro_m*(1.0d0-xp)
  U_m(:,:,:,i_tr0+n_levels)=ro_m*xp
  do e=1,n_el  !elements neutral, helium with the He II profile
     U_m(:,:,:,i_tr0+el_off(e)-1)=ro_m
     if(e.eq.ehe) then
        U_m(:,:,:,i_tr0+el_off(e)-1)=ro_m*(1.0d0-y2)
        U_m(:,:,:,i_tr0+el_off(e))=ro_m*y2
     endif
  enddo
  nei_ic_set=.true.

  if(tend.lt.0.0) tend=0.1d0
  if(dtout.lt.0.0) dtout=tend/10.0d0
end subroutine nei_cond
