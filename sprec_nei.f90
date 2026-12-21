subroutine sprec_nei
!====================================================================
! Double current sheet reconnection (from SPrec, branch nlevrec), single-fluid MHD
! with NEI tracers (flag_ini='sprec_nei', flag_eqs=MHD, ndim=2, flag_nei=1):
!  - box x, y in [-10,10], doubly periodic; force-free sheets at y = +-5, half-width 0.1:
!      B_x = B0 [1 + tanh((y-5)/w) - tanh((y+5)/w)],  B_z = B0 [sech((y-5)/w) - sech((y+5)/w)],
!    |B| = B0 = 1; uniform density rho = 1 and temperature T_init.
!  - T_init: the temperature at which the equilibrium gas has p = beta B0^2/2 (beta of
!    the actual gas; T_norm sets T_init). Feedback runs have that pressure; passive runs
!    (fully ionised EOS baseline) start at the same T_init, n_H and B with the pressure of
!    the fully ionised gas (beta Nfull/N_eq).
!  - NEI tracers in statistical equilibrium at T_init.
!  - seed: delta A_z = eps [f_a(x) exp(-((y-5)/s)^2) - f_b(x) exp(-((y+5)/s)^2)], s = max(0.5, 5w),
!    eps = debug_parameter (1e-3 if <= 0), delta B = curl(delta A_z e_z) (div B = 0):
!    sp_noise=0: f_a = f_b = cos(2 pi x/20);
!    sp_noise=1: broadband noise, f = sum_{m=1..M} cos(2 pi m x/20 + phi_m)/sqrt(M) (flat
!    spectrum, M = sp_nmodes), random phases phi_m different for the two sheets, from a
!    fixed pseudo-random sequence (the same on every MPI layout).
!  - sheet half-width w = sp_width (default 0.1, as SPrec).
! Resistivity from the settings (flag_resi, eta_0).
!====================================================================
  use parameters,only:pi
  use globalvar,only:ix,jx,kx,U_m,flag_bnd,dtout,tend,x,y,beta,debug_parameter,gm,&
       flag_mhd,flag_pip,flag_nei,flag_nei_fb,nei_ic_set,ndim,flag_mpi,my_rank,sp_width,sp_noise,sp_nmodes,sp_ysheet,sp_nsheet
  use model_rot, only:set_coordinate,setcq
  use NEI_rot, only:nei_set_equilibrium_T,nei_T_fullion,nei_p_fullion,nei_p_factor
  implicit none
  double precision :: ro_m(ix,jx,kx),vx_m(ix,jx,kx),vy_m(ix,jx,kx),vz_m(ix,jx,kx),P_m(ix,jx,kx)
  double precision :: B_x(ix,jx,kx),B_y(ix,jx,kx),B_z(ix,jx,kx)
  double precision :: ro_h(ix,jx,kx),vx_h(ix,jx,kx),vy_h(ix,jx,kx),vz_h(ix,jx,kx),P_h(ix,jx,kx)
  double precision :: fa,dfa,fb,dfb
  double precision :: Tinit(ix,jx,kx),Tfull(ix,jx,kx),Tnew(ix,jx,kx),f(ix,jx,kx),start(3),end(3),B0,w,yl,eps,lx,sa,ga,gb,ya,yb
  integer :: i,j,n
  if(flag_mhd.ne.1 .or. flag_pip.ne.0 .or. flag_nei.lt.1 .or. ndim.ne.2) then
     print*,'sprec_nei needs flag_eqs=MHD, flag_nei=1, ndim=2'
     stop
  endif
  start(1)=-10.d0 ; end(1)=10.d0
  start(2)=-2.d0*sp_ysheet ; end(2)=2.d0*sp_ysheet   !(sheets at +-sp_ysheet, equally spaced across the periodic box)
  if(sp_nsheet.eq.1) then
     !! one sheet at y = 0 between perfectly conducting walls (flag_bnd 2: v_n, B_n odd) at y = +-sp_ysheet
     start(2)=-sp_ysheet ; end(2)=sp_ysheet
     if(flag_bnd(3).eq.-1) flag_bnd(3)=2
     if(flag_bnd(4).eq.-1) flag_bnd(4)=2
  endif
  start(3)=-1.d0 ; end(3)=1.d0
  call set_coordinate(start,end)
  do n=1,6
     if(flag_bnd(n).eq.-1) flag_bnd(n)=1
  enddo
  B0=1.d0 ; w=sp_width ; yl=sp_ysheet ; lx=20.d0 ; sa=max(0.5d0,5.d0*w)
  eps=debug_parameter
  if(eps.le.0.d0) eps=1.d-3
  ro_m=1.d0 ; vx_m=0.d0 ; vy_m=0.d0 ; vz_m=0.d0
  P_m=beta*B0**2/2.d0
  do j=1,jx; do i=1,ix
     if(sp_nsheet.eq.1) then   !! the upper sheet of the double configuration, moved to y = 0
        B_x(i,j,:)=B0*tanh(y(j)/w)
        B_z(i,j,:)=B0/cosh(y(j)/w)
        call seed_f(x(i),fa,dfa,fb,dfb)
        ya=y(j)/sa ; ga=exp(-ya*ya)
        B_x(i,j,:)=B_x(i,j,:)-eps*2.d0*ya/sa*ga*fa
        B_y(i,j,:)=-eps*dfa*ga
        cycle
     endif
     B_x(i,j,:)=B0+B0*tanh((y(j)-yl)/w)-B0*tanh((y(j)+yl)/w)
     B_z(i,j,:)=B0/cosh((y(j)-yl)/w)-B0/cosh((y(j)+yl)/w)
     !! seed: delta A_z = f_a(x) g_a(y) - f_b(x) g_b(y); delta B_x = d(dA)/dy, delta B_y = -d(dA)/dx
     ya=(y(j)-yl)/sa ; yb=(y(j)+yl)/sa
     ga=exp(-ya*ya) ; gb=exp(-yb*yb)
     call seed_f(x(i),fa,dfa,fb,dfb)
     B_x(i,j,:)=B_x(i,j,:)+eps*(-2.d0*ya/sa*ga*fa+2.d0*yb/sa*gb*fb)
     B_y(i,j,:)=-eps*(dfa*ga-dfb*gb)
  enddo; enddo
  !! temperature: passive runs, the fully ionised gas at p = beta/2; feedback runs,
  !! T_init with p = beta/2 for the equilibrium particle number at T_init (beta of the
  !! actual gas): T = T_full Nfull/N_eq(T), iterated
  call nei_T_fullion(ro_m,P_m,Tfull)
  Tinit=Tfull
  ro_h=ro_m ; P_h=P_m ; vx_h=0.d0 ; vy_h=0.d0 ; vz_h=0.d0
  call setcq(ro_m,vx_m,vy_m,vz_m,P_m,B_x,B_y,B_z,ro_h,vx_h,vy_h,vz_h,P_h)
  call nei_set_equilibrium_T(U_m,Tinit)
  !! T_init of the equilibrium gas at p = beta/2 (all runs start at this temperature)
  if(.true.) then
     do n=1,100
        call nei_p_factor(U_m,f)             !(N_eq/Nfull)
        Tnew=Tfull/f
        if(maxval(abs(Tnew/Tinit-1.d0)).lt.1.d-13) exit
        Tinit=Tnew
        call nei_set_equilibrium_T(U_m,Tinit)
     enddo
     !! passive runs (fully ionised EOS, baseline): same T_init, n_H and B, so the
     !! pressure is that of the fully ionised gas (beta = beta Nfull/N_eq)
     if(flag_nei_fb.le.0) call nei_p_fullion(ro_m,Tinit,P_m)
     U_m(:,:,:,5)=P_m/(gm-1.d0)+0.5d0*(B_x**2+B_y**2+B_z**2)
  endif
  nei_ic_set=.true.
  if(flag_mpi.eq.0 .or. my_rank.eq.0) print'(a,es11.4,a,es10.3)',' sprec_nei: T_init =',Tinit(1,1,1),' K, seed eps =',eps
  if(tend.lt.0.0) tend=60.d0
  if(dtout.lt.0.0) dtout=1.d0
contains

  !! seed functions of x for the two sheets and their derivatives
  subroutine seed_f(xx,f1,df1,f2,df2)
    double precision,intent(in)::xx
    double precision,intent(out)::f1,df1,f2,df2
    integer::m,nm
    double precision::k,p1,p2,r
    integer(8)::st
    if(sp_noise.le.0) then
       f1=cos(2.d0*pi*xx/lx) ; df1=-2.d0*pi/lx*sin(2.d0*pi*xx/lx)
       f2=f1 ; df2=df1
       return
    endif
    nm=max(sp_nmodes,1)
    f1=0.d0 ; df1=0.d0 ; f2=0.d0 ; df2=0.d0
    st=12345_8
    do m=1,nm
       k=2.d0*pi*dble(m)/lx
       call lcg(st,r) ; p1=2.d0*pi*r
       call lcg(st,r) ; p2=2.d0*pi*r
       f1=f1+cos(k*xx+p1) ; df1=df1-k*sin(k*xx+p1)
       f2=f2+cos(k*xx+p2) ; df2=df2-k*sin(k*xx+p2)
    enddo
    r=1.d0/sqrt(dble(nm))
    f1=f1*r ; df1=df1*r ; f2=f2*r ; df2=df2*r
  end subroutine seed_f

  !! linear congruential generator (Numerical Recipes constants), r in [0,1)
  subroutine lcg(st,r)
    integer(8),intent(inout)::st
    double precision,intent(out)::r
    st=mod(1664525_8*st+1013904223_8,4294967296_8)
    r=dble(st)/4294967296.d0
  end subroutine lcg

end subroutine sprec_nei
