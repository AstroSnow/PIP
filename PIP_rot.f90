module PIP_rot
  use globalvar,only:ix,jx,kx,ac,xi_n,gm_rec,gm_ion,nvar_h,nvar_m,&
       flag_pip_imp,gm,n_fraction,t_ir,col,x,y,z,beta,T0, n0,my_rank,flag_IR_type,flag_col,arb_heat,nout,flag_restart,Colrat,&
        Nexcite,n0,f_p_ini,f_p_p_ini,n0fac,Gm_rec_ref,expinttab,&
        rad_temp,rad_dil,flag_rad,gm_ion_rad,gm_rec_rad,radrat,ion_pot,radexpinttab,flag_sch,&
        s_order,ndim,n_levels,nexcite0,flag_photo_heating,heat_photon,cool_photon,rad_cooling_h
  use scheme_rot,only:get_Te_HD,get_Te_MHD,cq2pv_HD,cq2pv_MHD,get_vel_diff,derivative
  use parameters,only:T_r_p,deg1,deg2,pi
  use Boundary_rot,only:bnd_energy
  use MPI_rot,only:send_Gm_rec_ref
  use parameters,only:pi
  implicit none
  integer,save::col_type,IR_type,xin_type,is_IR,IR_T_dependence
  double precision factor,factor2,mu_p,mu_n,T_ionization,factor3
  double precision :: rec_fac,ion_fac
  double precision :: ioneq,f_n,f_p, f_p_p,tfac 
contains
  subroutine initialize_collisional(flag_col)
    integer,intent(inout)::flag_col
    if (flag_col.eq.0) return
    allocate(ac(ix,jx,kx),xi_n(ix,jx,kx))
    if (flag_col.ge.2 .and. flag_col.le.7) then
      col_type=flag_col-1
    else
      col_type=0
      if(my_rank.eq.1) print*, 'WARNING: constant alpha used'
    endif
!mod((flag_col/10),10)
    flag_col=mod(flag_col,10)
    T_ionization=T_r_p
    factor=2.7d0*dsqrt(T0*T_r_p)*T0*T_r_p/5.6e-16/n0
 !   factor=2.7d0*dsqrt(T0*T_r_p)*T0*T_r_p/5.6e-16/n0
!    factor2=1.0d0/((T0/T_r_p)**deg1/factor+(T0/T_r_p)**deg2*exp(-T_r_p/T0))
!    factor2=1.0d0/(T_r_p/T0/factor+dsqrt(T0/T_r_p)*exp(-T_r_p/T0))
    factor2=1.0d0/(T_ionization/factor+dexp(-T_ionization)/dsqrt(T_ionization))

    mu_p=0.5d0
    mu_n=1.0d0

  end subroutine initialize_collisional




  subroutine set_collisional(U_h,U_m)
    double precision,intent(inout)::U_h(ix,jx,kx,nvar_h),U_m(ix,jx,kx,nvar_m)
    double precision,parameter::r_x=0.2d0,r_y=1.0d0,r_z=5.0d0
    double precision,allocatable:: Te_m(:,:,:), Te_h(:,:,:), vd(:,:,:,:)
    integer i,j,k
    select case(col_type)
    case(0)
       ac(:,:,:)=col
    case(1)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)/dsqrt(beta/2.d0*gm)
    case(2)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)
    case(3)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx), vd(ix,jx,kx,3))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    call get_vel_diff(vd,U_h,U_m)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)*dsqrt(1.d0 + &
              9.d0*pi/64.d0*gm/2.d0*sum(vd**2.d0,dim=4)/(Te_h(:,:,:)+Te_m(:,:,:))) &
              /dsqrt(beta/2.d0*gm)
    case(4)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx), vd(ix,jx,kx,3))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    call get_vel_diff(vd,U_h,U_m)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)*dsqrt(1.d0 + &
              9.d0*pi/64.d0*gm/2.d0*sum(vd**2.d0,dim=4)/(Te_h(:,:,:)+Te_m(:,:,:)))
    case(5)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx), vd(ix,jx,kx,3))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    call get_vel_diff(vd,U_h,U_m)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)*dsqrt(1.d0 + &
              9.d0*pi/64.d0*gm/2.d0*sum(vd**2.d0,dim=4)/(Te_h(:,:,:)+Te_m(:,:,:))) &
              /dsqrt(beta/2.d0*gm)*((beta/2.d0*gm) &
              /(Te_h(:,:,:)+Te_m(:,:,:))/2.d0+gm*pi/16.d0*sum(vd**2,dim=4))**0.125d0
              
    case(6)
    allocate(Te_h(ix,jx,kx), Te_m(ix,jx,kx), vd(ix,jx,kx,3))
    call get_Te_MHD(U_m,Te_m)
    call get_Te_HD(U_h,Te_h)
    call get_vel_diff(vd,U_h,U_m)
    ac(:,:,:)=col*dsqrt((Te_h(:,:,:)+Te_m(:,:,:))/2.d0)*dsqrt(1.d0 + &
              9.d0*pi/64.d0*gm/2.d0*sum(vd**2.d0,dim=4)/(Te_h(:,:,:)+Te_m(:,:,:)))&
              /((Te_h(:,:,:)+Te_m(:,:,:))/2.d0+gm*pi/16.d0*sum(vd**2,dim=4))**0.125d0

    end select
  end subroutine set_collisional

  subroutine initialize_IR(flag_IR)
    integer,intent(inout)::flag_IR
    if (flag_IR.eq.0) return    
    allocate(Gm_rec(ix,jx,kx),Gm_ion(ix,jx,kx))
    if (flag_rad .ge. 2) allocate(Gm_rec_rad(ix,jx,kx),Gm_ion_rad(ix,jx,kx))
    ! The ionisation potential loss is used by cfl_pip_ir and source_PIP for every IR type with
    ! flag_IR_type = 0, so allocate it here (it was previously only allocated for the n-level model)
    if (.not.allocated(ion_pot)) allocate(ion_pot(ix,jx,kx))
    ion_pot=0.0d0
    IR_type=flag_IR
  end subroutine initialize_IR

  function rec_temperature(Te)
    double precision Te(ix,jx,kx)
    double precision rec_temperature(ix,jx,kx)
    if(IR_T_dependence.eq.0) then
       rec_temperature=T_ionization/te/factor*factor2       
    else if(IR_T_dependence.eq.1) then
       rec_temperature=n_fraction
    endif
  end function rec_temperature

  function ion_temperature(Te)
    double precision Te(ix,jx,kx)
    double precision ion_temperature(ix,jx,kx)
    if(IR_T_dependence.eq.0) then
       ion_temperature=dsqrt(Te/T_ionization)*dexp(-T_ionization/Te)*factor2  
    else if(IR_T_dependence.eq.1) then
       ion_temperature=1.0-n_fraction
    endif
  end function ion_temperature

  subroutine set_IR(U_h,U_m)
    double precision,intent(inout)::U_h(ix,jx,kx,nvar_h),U_m(ix,jx,kx,nvar_m)
    double precision Te_n(ix,jx,kx),Te_p(ix,jx,kx),Te_e(ix,jx,kx)
    double precision xi_n_tmp(ix,jx,kx)
    logical,save::ir4_setup_done=.false. ! case 4 one-off set-up, done on the first call (also after a restart)
    double precision :: gm_ion_temp(ix,jx,kx),gm_rec_temp(ix,jx,kx)
    double precision Te_0
    integer:: ierr
    select case(IR_type)
    case(1)
	!Formulation from Jeffery paper
	!WORK IN PROGRESS - Need to define normalisation quantities
	! 
	!Get species temperatures
	call get_Te_HD(U_h,Te_n)
	call get_Te_MHD(U_m,Te_p)
	factor=dexp(-13.2d0/(T0/11605.0d0)) !exp(-E0/T0) in electron volts
	factor2=2.7*(13.2d0*11605.0d0)**-2.0d0*T0**(1.0d0/2.0d0)*n0
	factor3=5.6e-16*(13.2d0*11605.0d0)**-2.0d0*T0**(-1.0d0)*n0**2.0d0
	rec_fac=factor2/factor3 !is this right?
	ion_fac=factor3/t_ir
	Gm_rec=Te_p**(-0.5d0)*U_m(:,:,:,1)**2.d0*rec_fac*ion_fac
	Gm_ion=Te_p**0.5d0*U_m(:,:,:,1)*factor**(1.0d0/Te_p)*ion_fac
!	print*,'factor',factor
!	print*,'factor2',factor2
!	print*,'factor3',factor3
    case(2)
	!Formulation from Popescu+2019 paper
	!Empirical estimates for the rates
	!WORK IN PROGRESS
	call get_Te_HD(U_h,Te_n)
	call get_Te_MHD(U_m,Te_p)
	!Calculate electron temperature in eV
	Te_0=T0/1.1604e4
	rec_fac=2.6e-19*(n0*1.0e6)/dsqrt(Te_0)*t_ir  !n0 converted to m^-3
!	ele_n=U(:,:,:,1)*rho0/mh_si
!	psi_ion=13.6d0
!	A_ion=2.91e-14
!	k_ion=0.39d0
!	x_ion=0.232d0
	factor=dexp(-13.6d0/Te_0)
	factor2=2.91e-14*(n0*1.0e6)*(13.6d0/Te_0)**0.39d0
	ion_fac=factor2/t_ir
	Gm_rec=U_m(:,:,:,1)/dsqrt(Te_p)*rec_fac
!	Gm_ion=factor**(-Te_p)*U_m(:,:,:,1)*Te_p**(1.0d0-0.39d0)/(Te_p*0.232d0+13.6d0/Te_0)*ion_fac
	Gm_ion=(n0*1.0e6*U_m(:,:,:,1))*2.91e-14*dexp(-13.6d0/Te_0/Te_p)*(13.6d0/Te_0/Te_p)**0.39d0/(0.232d0+13.6d0/Te_0/Te_p)*t_ir
!	print*,Gm_rec(1,1,1)/Gm_ion(1,1,1),U_h(1,1,1,1)/U_m(1,1,1,1),(2.6e-19/dsqrt(Te_0))/(2.91e-14/(0.232+13.6/Te_0)* &
!		(13.6/Te_0)**0.39*exp(-13.6/Te_0))
!	print*,'Gm_rec',Gm_rec(1,1,1)/U_m(1,1,1,1)*t_ir,(n0*1.0e6)*(2.6e-19/dsqrt(Te_0))
!	print*,'Gm_ion',Gm_ion(1,1,1)/U_m(1,1,1,1)*t_ir,(n0*1.0e6)*(2.91e-14/(0.232d0+13.6d0/Te_0)*(13.6d0/Te_0)**0.39d0*exp(-13.6d0/Te_0))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    case(3)
	!Formulation from Popescu+2019 paper
	!Empirical estimates for the rates
	!Quarentine attempt
	call get_Te_HD(U_h,Te_n)
	call get_Te_MHD(U_m,Te_p)
	!Calculate electron temperature in eV
	Te_0=T0/1.1604e4
	rec_fac=2.6e-19*(n0*1.0e6)/dsqrt(Te_0)  !n0 converted to m^-3
!	factor=dexp(-13.6d0/Te_0)
!	factor2=(13.6d0/Te_0)**0.39d0
!	factor3=1.d0/(0.232d0+13.6d0/Te_0)
!	ion_fac=factor*factor2*factor3

	!initial equilibrium fractions
	ioneq=(2.6e-19/dsqrt(Te_0))/(2.91e-14/(0.232d0+13.6d0/Te_0)*(13.6d0/Te_0)**0.39d0*dexp(-13.6d0/Te_0))
	f_n=ioneq/(ioneq+1.0d0)
	f_p=1.0d0-f_n
	f_p_p=2.0d0*f_p/(f_n+2.0d0*f_p)
	!print*,f_p_p,'f_p_p'
	
	if(mod(flag_col,2) .eq. 1) then
		tfac=0.5d0*f_p_p/f_p
		!print*,tfac
	elseif(mod(flag_col,2) .eq. 0) then
		tfac=beta/2.0d0*f_p_p*5.0d0/6.0d0/f_p
	else
		print*,'option not included!'
		stop
	endif
	
	!print*,Te_p(1,1,1),'temperature'
	!print*,'mod(2,2)=',mod(2,2)	
	!print*,'mod(3,2)=',mod(3,2)
	!print*,'mod(flag_col,2)=',mod(flag_col,2)
	!stop

	Gm_rec=U_m(:,:,:,1)/dsqrt(Te_p)*t_ir/f_p*dsqrt(tfac)
	Gm_ion=2.91e-14*(n0*1.0e6)*U_m(:,:,:,1)*dexp(-13.6d0/Te_0/Te_p*tfac)*(13.6d0/Te_0/Te_p*tfac)**0.39d0
	Gm_ion=Gm_ion/(0.232d0+13.6d0/Te_0/Te_p*tfac)/rec_fac/f_p *t_ir
!print*,'set_ir:',maxval(gm_rec),maxval(gm_ion)
    if(nout .eq. 0 .and. flag_restart.eq.-1) then
	allocate(arb_heat(ix,jx,kx))
	if(mod(flag_col,2) .eq. 1) then
		arb_heat=Gm_ion*U_h(:,:,:,1)*(13.6d0/gm/T0/8.6173e-5)
	elseif(mod(flag_col,2) .eq. 0) then
		!one eV per H atom is beta/(2 (1+f_p) k T0) in simulation units (pressure unit
		!(1+f_p) n_H k T0/(beta/2), as tfac); the factor 1/(1+f_p) was missing
		arb_heat=Gm_ion*U_h(:,:,:,1)*(13.6d0*beta/T0/2.d0/8.6173e-5/(1.d0+f_p))
	else
		print*,'option not included!'
		stop
	endif
    endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    case(4) !6 level formula using Leenaarts+2007 and Johnson 1972

    !Get the species temperature
	call get_Te_HD(U_h,Te_n)
	call get_Te_MHD(U_m,Te_p)
    

    !Normalise the temperature 
	if(mod(flag_col,2) .eq. 1) then
		!tfac=5.d0/6.d0*f_p_p_ini/f_p_ini
		tfac=T0/(5.0/3.0*f_p_p_ini/f_p_ini)
		!print*,Te_p*T0/tfac
	elseif(mod(flag_col,2) .eq. 0) then
		tfac=beta/2.0d0*f_p_p_ini*5.0d0/6.0d0/f_p_ini
	else
		print*,'option not included!'
		stop
	endif

    if(.not.ir4_setup_done) then
      ir4_setup_done=.true.

!        allocate(expinttab(4,10000)) !table for the exponential integral table
!        call expintread
 !print*,Te_p*T0/tfac
!	    allocate(Colrat(ix,jx,kx,6,6)) !Allocate the rate array
!        call get_col_ion_coeff(Te_p*T0/tfac,U_m(:,:,:,1)*n0/n0fac,Gm_ion,Gm_rec)
	call get_col_ion_coeff(spread(spread(spread(T0,1,ix),2,jx),3,kx),&
		spread(spread(spread(n0,1,ix),2,jx),3,kx),Gm_ion_temp,Gm_rec_temp,.True.)
!        call get_col_ion_coeff(Te_p*T0/tfac,spread(spread(spread(n0,1,ix),2,jx),3,kx),Gm_ion,Gm_rec)
!        call get_col_ion_coeff_aprox(Te_p*T0/tfac,U_m(:,:,:,1)*n0/n0fac,Gm_ion,Gm_rec)
!        Gm_rec_ref=Gm_rec(1,1,1)/U_m(1,1,1,1)  !Get the normalisation recombination rates
	Gm_rec_ref=Gm_rec_temp(1,1,1)  !Get the normalisation recombination rates

print*,'Temperature',minval(Te_p*T0/tfac),maxval(Te_p*T0/tfac),T0
print*,'n_e',minval(U_m(:,:,:,1)*n0/n0fac),maxval(U_m(:,:,:,1)*n0/n0fac),n0
	!Broadcast Gm_rec_ref to other proccessors
	if (my_rank .eq. 0) then
		print*,'Rank zero broadcasting Gm_rec_ref=',gm_rec_ref
	endif
	call send_gm_rec_ref(Gm_rec_ref)
!print*,maxval(Gm_rec_temp),minval(Gm_rec_temp),t_ir,Gm_rec_ref
!stop
        !allocate(Nexcite(ix,jx,kx,6)) !Allocate the fractional array (allocated in IC)
print*,Gm_rec_ref,my_RANK,T0,n0
        !get the arbitraty heating
        if (.not.allocated(arb_heat)) allocate(arb_heat(ix,jx,kx))
		if (.not.allocated(ion_pot)) allocate(ion_pot(ix,jx,kx))
		if (.not.allocated(heat_photon)) allocate(heat_photon(ix,jx,kx))
                if (.not.allocated(cool_photon)) allocate(cool_photon(ix,jx,kx))
		call read_rad_cooling_hydrogen(flag_rad)
		
        call IRgetionpot(U_h(:,:,:,1),Te_p,ion_pot,heat_photon,cool_photon) 
!        call IRgetionpot(U_h(:,:,:,1),arb_heat) 
		arb_heat=0.d0!ion_pot
    endif
!print*,Gm_rec_ref
!stop
    !Calculate the coefficients
!print*,Te_p(1,1,1),T0,tfac,Te_p(1,1,1)*T0/tfac,f_p_ini,f_p_p_ini
!print*,U_m(1,1,1,1)*n0/n0fac,U_m(1,1,1,1),n0,n0fac
!stop

!Get the dimensional ionisation and recombination rates
    call get_col_ion_coeff(Te_p*T0/tfac,U_m(:,:,:,1)*n0/n0fac,Gm_ion,Gm_rec) 
!    call get_col_ion_coeff(Te_p*T0/tfac,spread(spread(spread(n0,1,ix),2,jx),3,kx),Gm_ion,Gm_rec) 
!Use the appoximate rates instead
!    call get_col_ion_coeff_aprox(Te_p*T0/tfac,U_m(:,:,:,1)*n0/n0fac,Gm_ion,Gm_rec) 
!Normalise the rates based on intial recombination rate
!print*,maxval(Gm_rec),minval(Gm_rec),t_ir,Gm_rec_ref
!stop

    Gm_ion=Gm_ion/U_h(:,:,:,1)/Gm_rec_ref*t_ir
    Gm_rec=Gm_rec/U_m(:,:,:,1)/Gm_rec_ref*t_ir

!print*,maxval(Gm_rec),minval(Gm_rec),t_ir,Gm_rec_ref
!stop
!Get the radiative rates
!print*,Te_p!,T0,tfac
    if (flag_rad .ge. 2) then
        call get_radrat_fixed(rad_temp,Te_p*T0/tfac,Te_n*T0/tfac,U_m(:,:,:,1)*n0/n0fac,Gm_ion_rad,Gm_rec_rad)

    !Normalise the rates based on intial collisional recombination rate
        Gm_ion_rad=Gm_ion_rad/U_h(:,:,:,1)/Gm_rec_ref*t_ir
        Gm_rec_rad=Gm_rec_rad/U_m(:,:,:,1)/Gm_rec_ref*t_ir
    endif

    !print*,Gm_rec(1,1,1),Gm_ion(1,1,1)
    end select
  end subroutine set_IR
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine expintread
    !Read the exponential integral data calculated using IDL code
!    double precision::ytemp,i0temp,i1temp,i2temp
	double precision::ymin,ymax,yn,E0y,E1y,E2y
	double precision::iontemp,ionsol,radtemp,radsol,Tradtemp,nsampstemp
	double precision::radsol2,radsol3,radsol4,radsol5
    integer::i,Tradtempint,nsampstempint

	open (unit=17, file='expintcalc/colexp.dat', status='old', action='read')
	read(17,*) nsampstemp,ymin,ymax
	nsampstempint=int(nsampstemp)
	allocate(expinttab(4,nsampstempint))
	do i=1,nsampstempint
		read(17,*) yn,E0y,E1y,E2y
		expinttab(1,i)=yn
		expinttab(2,i)=E0y
		expinttab(3,i)=E1y
		expinttab(4,i)=E2y
	enddo
	close(unit=17)

	if (flag_rad .ge. 2) then
		open (unit=17, file='expintcalc/radexp.dat', status='old', action='read')
		read(17,*) Tradtemp,nsampstemp
		Tradtempint=int(Tradtemp)
		nsampstempint=int(nsampstemp)
		allocate(radexpinttab(8,nsampstempint))
		do i=1,nsampstempint
			read(17,*) iontemp,ionsol,radtemp,radsol,radsol2,radsol3,radsol4,radsol5
			radexpinttab(1,i)=iontemp
			radexpinttab(2,i)=ionsol
			radexpinttab(3,i)=radtemp
			radexpinttab(4,i)=radsol
			radexpinttab(5,i)=radsol2
			radexpinttab(6,i)=radsol3
			radexpinttab(7,i)=radsol4
			radexpinttab(8,i)=radsol5
		enddo
		close(unit=17)
	endif


  end subroutine expintread
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine get_col_ion_coeff(Telec,Nelec,Gm_ion,Gm_rec,get_ref_vals,rate_subset)
    !Calculate the excitation and ionisation coefficients from Johnson 1972
    !Assume a 6 level hydrogen atom (1=ground, 2=1st excitation, ...., 6=ionised) 
    double precision,intent(in)::Telec(ix,jx,kx),Nelec(ix,jx,kx)
    logical,intent(in),optional::get_ref_vals
    integer,intent(in),optional::rate_subset
    double precision,intent(out)::Gm_ion(ix,jx,kx),Gm_rec(ix,jx,kx)
    !Universal constants
    double precision,parameter::melec=9.10938356e-31 !Electron mass [kg]
    double precision,parameter::kboltz=1.38064852e-23 !Boltzmann Constant [m^2 kg s^-2 K^-1]
    double precision,parameter::a0bohr=5.29e-11 !Bohr's radius [m] 
    double precision,parameter::hplank=6.62607004e-34 !Planks constant [m2 kg s^-1]
    double precision,parameter::kbhat=1.38064852d0,mehat=9.10938356d0,hhat=6.62607004d0
    double precision::gweight(6) !Statistical weighting of excitation states
    double precision::Eion(6) !Energy to ionise
    double precision::garr(3)
    double precision::Colex(n_levels+1,n_levels+1),dneut(n_levels+1)
    integer::k,j,i,ii,jj
    integer::i_extent,j_extent,k_extent
    double precision::rn(6),bn(6),xrat(n_levels,n_levels),Enn(n_levels,n_levels),&
    yhat,rnn(n_levels,n_levels),zhat,gauntfac(n_levels,n_levels),fnn(n_levels,n_levels)
    double precision::Ann(n_levels,n_levels),Bnn(n_levels,n_levels),E0y,E1y,E2y,E0z,E1z,E2z
    double precision::yn,zn,ziyn,zizn,An0,Bn0
    double precision::dntot
    integer::nmaxloc

    if (present(rate_subset)) then
        i_extent=1
        j_extent=1
        k_extent=1
    else
        i_extent=ix
        j_extent=jx
        k_extent=kx
    endif
    !This is all consant so can be moved somewhere else?
    gweight(1)=2.d0 !ground state
    gweight(2)=8.d0 !1st level excitation
    gweight(3)=18.d0 !2nd level excitation
    gweight(4)=32.d0 !3rd level excitation
    gweight(5)=50.d0 !4th level excitation
    gweight(6)=1.d0 !Ionised hydrogen
!print*,Telec
    Eion=[13.598433d0,3.399608d0,1.510937d0,0.849902d0,0.543937d0,0.0d0] !in eV (NIST; was 13.6/n**2 rounded)
    Eion=Eion*1.602176634d-19 !Convert to joules (exact elementary charge; was 2.18e-18 J per 13.6 eV)

    rn(1)=0.45d0 !Equation 31
    rn(2)=1.94d0*2.d0**(-1.57d0) !Equation 32
    rn(3)=1.94d0*3.d0**(-1.57d0) !Equation 32
    rn(4)=1.94d0*4.d0**(-1.57d0) !Equation 32
    rn(5)=1.94d0*5.d0**(-1.57d0) !Equation 32
    rn(6)=1.94d0*6.d0**(-1.57d0) !Equation 32

    bn(1)=-0.603d0 !Equation 25
    bn(2)=(1.0d0/2.d0)*(4.0d0-18.63d0/2.d0+36.24d0/(2.d0**2)-&
                    28.09d0/(2.d0**3)) !Equation 26
    bn(3)=(1.0d0/3.d0)*(4.0d0-18.63d0/3.d0+36.24d0/(3.d0**2)-&
                    28.09d0/(3.d0**3)) !Equation 26
    bn(4)=(1.0d0/4.d0)*(4.0d0-18.63d0/4.d0+36.24d0/(4.d0**2)-&
                    28.09d0/(4.d0**3)) !Equation 26
    bn(5)=(1.0d0/5.d0)*(4.0d0-18.63d0/5.d0+36.24d0/(5.d0**2)-&
                    28.09d0/(5.d0**3)) !Equation 26
    bn(6)=(1.0d0/6.d0)*(4.0d0-18.63d0/6.d0+36.24d0/(6.d0**2)-&
                    28.09d0/(6.d0**3)) !Equation 26

    do ii=1,n_levels; do jj=ii+1,n_levels
        xrat(ii,jj)=1.0d0-(dble(ii)/dble(jj))**2 !ratio of transition energy to ionisation energy of lower level
        Enn(ii,jj)=Eion(ii)-Eion(jj) !Difference in ionisation energies
        rnn(ii,jj)=rn(ii)*xrat(ii,jj) !Equation 30

        !Gaunt factors from table 1 and equation 4
        !Constants so can be moved for speed
        if (ii .eq. 1) then 
            gauntfac(ii,jj)=1.1330d0-0.4059d0/xrat(ii,jj)+0.07014d0/(xrat(ii,jj)**2)
        else if (ii .eq. 2) then 
            gauntfac(ii,jj)=1.0785d0-0.2319d0/xrat(ii,jj)+0.02947d0/(xrat(ii,jj)**2)
        else
            gauntfac(ii,jj)=0.9935d0+0.2328d0/dble(ii)-0.1296d0/(dble(ii)**2)&
                -(1.0d0/xrat(ii,jj))*(1.0d0/dble(ii))*(0.6282d0-0.5598d0/dble(ii)+0.5299d0/(dble(ii)**2))&
                +(1.0d0/xrat(ii,jj))**2*(1.0d0/dble(ii)**2)*(0.3887d0-1.181d0/dble(ii)+1.470d0/(dble(ii)**2))
        endif

        fnn(ii,jj)=32.0d0/3.0d0/dsqrt(3.d0)/pi*dble(ii)/dble(jj)**3/(xrat(ii,jj)**3)*gauntfac(ii,jj) !Equation 3

        Ann(ii,jj)=2.0d0*dble(ii)**2/xrat(ii,jj)*fnn(ii,jj) !Equation 11
        Bnn(ii,jj)=4.0d0*dble(ii)**4/(dble(jj)**3)/(xrat(ii,jj)**2)*(1.0d0+4.0d0/3.0d0/xrat(ii,jj)+bn(ii)/(xrat(ii,jj)**2)) !Equation 23
    enddo;enddo

    !set colex to zero initially
    colex(:,:)=0.d0
    colrat(:,:,:,:,:)=0.0d0
    !Loop over the grid
    do k=1,k_extent;do j=1,j_extent; do i=1,i_extent
        !loop over the Excitation states
            do ii=1,n_levels

                do jj=ii+1,n_levels

                    yhat=Enn(ii,jj)/kboltz/Telec(i,j,k) !Equation 37

                    zhat=rnn(ii,jj)+Enn(ii,jj)/kboltz/Telec(i,j,k)   !Equation 38

                    !Exponential fits from a table
                    !Linear interpolation
!                    call ionexpfitinterp1(yhat,1,E1y)
!                    call ionexpfitinterp1(zhat,1,E1z)
!                    call ionexpfitinterp1(yhat,2,E2y)
!                    call ionexpfitinterp1(zhat,2,E2z)
                    !Quadratic interpolation
                    call ionexpfitinterp2(1,yhat,1,E1y,0)
                    call ionexpfitinterp2(1,zhat,1,E1z,0)
                    call ionexpfitinterp2(1,yhat,2,E2y,0)
                    call ionexpfitinterp2(1,zhat,2,E2z,0)

                    !Exponential fits (THESE NEED WORK)
                    !call ionexpfittest(yhat,1.d0,0.001d0,0.0001d0,E1y)   !Equation 8
                    !call ionexpfittest(zhat,1.d0,0.001d0,0.0001d0,E1z)
                    !call ionexpfittest(yhat,2.d0,0.001d0,0.0001d0,E2y)
                    !call ionexpfittest(zhat,2.d0,0.001d0,0.0001d0,E2z)

!                    print*,E1y,E1z,E2y,E2z

                    !Rate coefficient for excitation Equation 36 using electron mass
                    Colex(ii,jj)=nelec(i,j,k)*dsqrt(8.d0*kboltz*Telec(i,j,k)/pi/melec)*2.0d0*&
                        dble(ii)**2/xrat(ii,jj)*pi*a0bohr**2*yhat**2*&
                              (Ann(ii,jj)*((1.0d0/yhat+0.5d0)*E1y-(1.0d0/zhat+0.5d0)*E1z)+&
                              (Bnn(ii,jj)-Ann(ii,jj)*dlog(2.d0*dble(ii)**2/xrat(ii,jj)))*(E2y/yhat-E2z/zhat))

                enddo

                !now do the ionisation states

                !Ionisation coefficient
                yn=Eion(ii)/kboltz/Telec(i,j,k) 
                zn=rn(ii)+Eion(ii)/kboltz/Telec(i,j,k)


                !Exponential fits from a table
                !Linear interpolation
!                call ionexpfitinterp1(yn,1,E1y)
!                call ionexpfitinterp1(zn,1,E1z)
!                call ionexpfitinterp1(yn,2,E2y)
!                call ionexpfitinterp1(zn,2,E2z)
!                call ionexpfitinterp1(yn,0,E0y)
!                call ionexpfitinterp1(zn,0,E0z)

                !Quadratic interpolation
                call ionexpfitinterp2(1,yn,1,E1y,0)
                call ionexpfitinterp2(1,zn,1,E1z,0)
                call ionexpfitinterp2(1,yn,2,E2y,0)
                call ionexpfitinterp2(1,zn,2,E2z,0)
                call ionexpfitinterp2(1,yn,0,E0y,0)
                call ionexpfitinterp2(1,zn,0,E0z,0)
!print*,'Quadratic table read'
!print*,yn,E0y,E1y,E2y
!print*,zn,E0z,E1z,E2z

                ziyn=E0y-2.0d0*E1y+E2y !Equation 42
                zizn=E0z-2.0d0*E1z+E2z !Equation 42
 
!	This shouldnt be needed any more               
!	if ((ziyn-zizn) .LT. 0.d0) then
!                !Call the hokey exponential integral
!                call ionexpfittest(yn,1.d0,0.001d0,0.0001d0,E1y)   !Equation 8
!                call ionexpfittest(zn,1.d0,0.001d0,0.0001d0,E1z)
!                call ionexpfittest(yn,2.d0,0.001d0,0.0001d0,E2y)
!                call ionexpfittest(zn,2.d0,0.001d0,0.0001d0,E2z)
!                call ionexpfittest(yn,0.d0,0.001d0,0.0001d0,E0y)
!                call ionexpfittest(zn,0.d0,0.001d0,0.0001d0,E0z)
!				!print*,'Function read'
!				!print*,yn,E0y,E1y,E2y
!				!print*,zn,E0z,E1z,E2z
!                ziyn=E0y-2.0d0*E1y+E2y !Equation 42
!                zizn=E0z-2.0d0*E1z+E2z !Equation 42
!	endif
	
	
                if (ii .eq. 1) then 
                    garr(1)= 1.1330d0
                    garr(2)=-0.4059d0
                    garr(3)= 0.07014d0
                else if (ii .eq. 2) then 
                    garr(1)= 1.0785d0
                    garr(2)=-0.2319d0
                    garr(3)= 0.02947d0
                else
                    garr(1)=0.9935d0+0.2328d0/dble(ii)-0.1296d0/(dble(ii)**2)
                    garr(2)=(-1.0d0/dble(ii))*(0.6282d0-0.5598d0/dble(ii)+0.5299d0/(dble(ii)**2))
                    garr(3)=(1.0d0/dble(ii))**2*(0.3887d0-1.181d0/dble(ii)+1.470d0/(dble(ii)**2))
                endif
                
                !Equation 20
                !Johnson (1972): A_n = 32/(3 sqrt(3) pi) n sum_i g_i/(i+3). The sum multiplies the prefactor
                !(it was added to it, which made A_n 3.2-4 times too large and ionisation 2-3 times too fast)
                An0=32.0d0/3.0d0/dsqrt(3.d0)/pi*dble(ii)*(garr(1)/3.0d0+garr(2)/4.0d0+garr(3)/5.0d0)
                Bn0=2.0d0/3.0d0*dble(ii)**2*(5.0d0+bn(ii)) !Equation 24

                !Ionisation coefficients Equation 35 using electron mass
                Colex(ii,n_levels+1)=nelec(i,j,k)*dsqrt(8.d0*kboltz*Telec(i,j,k)/pi/melec)&
                    *2.0d0*dble(ii)**2*pi*a0bohr**2*yn**2*&
                    (An0*(E1y/yn-E1z/zn)+&
                    (Bn0-An0*dlog(2.d0*dble(ii)**2))*(ziyn-zizn))
if (colex(ii,n_levels+1) .LT. 0.d0) then
!colex(ii,6) = 1.0e-16
print*,'Nexcite'
print*,Nexcite(i,j,k,:)
print*,ii
print*,ziyn,yn,E0y,E1y,E2y
print*,zizn,zn,E0z,E1z,E2z
print*,'colrat'
print*,colrat(i,j,k,:,:)
	stop
endif
            enddo

            !Rates
            do ii=1,n_levels
                !Excitation rates
                do jj=1,n_levels
                    if (ii .eq. jj) then 
                        colrat(i,j,k,ii,jj)=0.d0
                    else if (jj .gt. ii) then 
!                        colrat(i,j,k,ii,jj)=gweight(ii)/gweight(jj)*Colex(ii,jj)*dsqrt(Telec(i,j,k)) 
                        !Excitation ii -> jj: Colex is Johnson's rate (eq. 36), which already contains the
                        !Boltzmann factor through the tabulated E_n(y) (colexp.dat holds plain E_n, not e^y E_n).
                        !(It was multiplied by g_ii/g_jj, 4 times too slow for 1 -> 2.)
                        colrat(i,j,k,ii,jj)=Colex(ii,jj)
                    else
                        !De-excitation ii -> jj (ii upper) by detailed balance:
                        !C_ul = C_lu (g_l/g_u) exp(+(E_ion,l - E_ion,u)/kT). (It was C_lu exp(-dE/kT), without the
                        !weights and with the wrong sign: about 1e-10 of the correct rate for 2 -> 1 at 1e4 K.)
                        colrat(i,j,k,ii,jj)=Colex(jj,ii)*gweight(jj)/gweight(ii)*&
                            exp((Eion(jj)-Eion(ii))/kboltz/Telec(i,j,k))
                    endif
                enddo
                !Ionisation rates
!                colrat(i,j,k,ii,6)=Colex(ii,6)*dsqrt(Telec(i,j,k))*exp(-(Eion(6)-Eion(ii))/kboltz/Telec(i,j,k))
				!Ionisation: Colex (eq. 35) already contains the Boltzmann factor. (It was multiplied by
				!exp(+E_ion/kT), which made ionisation, and recombination built from it below, e^(13.6 eV/kT)
				!too fast for the ground state: x7e6 at 1e4 K, and nearly independent of temperature.)
				colrat(i,j,k,ii,n_levels+1)=Colex(ii,n_levels+1)
            enddo

            do ii=1,n_levels
                colrat(i,j,k,n_levels+1,ii)=nelec(i,j,k)*colrat(i,j,k,ii,n_levels+1)*gweight(ii)/gweight(6)&
                    /2.0d0*(2.0d0*pi*mehat*kbhat*Telec(i,j,k)/hhat/hhat*1.0e14)**(-3.0d0/2.0d0)*&
                    exp(Eion(ii)/kboltz/Telec(i,j,k))
            enddo
!print*,nelec(i,j,k),Telec(i,j,k)
!print*,colex
!print*,colrat(i,j,k,:,:)
!stop
if (minval(colrat(i,j,k,:,:)) .LT. 0.d0) then
print*,'Nexcite'
print*,Nexcite(i,j,k,:)
!print*,'Colex'
!print*,An0,Bn0
print*,'colrat'
print*,colrat(i,j,k,:,:)
	stop
endif

            Gm_ion(i,j,k)=0.d0
            Gm_rec(i,j,k)=0.d0
            do ii=1,n_levels
            !print*,ii,n_levels,Gm_ion(i,j,k),Gm_rec(i,j,k)
                if(present(get_ref_vals)) then
                    Gm_ion(i,j,k)=Gm_ion(i,j,k)+max(Nexcite0(ii)*colrat(i,j,k,ii,n_levels+1),0.d0)
                    Gm_rec(i,j,k)=Gm_rec(i,j,k)+max(Nexcite0(n_levels+1)*colrat(i,j,k,n_levels+1,ii),0.d0)
                else 
                    Gm_ion(i,j,k)=Gm_ion(i,j,k)+max(Nexcite(i,j,k,ii)*colrat(i,j,k,ii,n_levels+1),0.d0)
                    Gm_rec(i,j,k)=Gm_rec(i,j,k)+max(Nexcite(i,j,k,n_levels+1)*colrat(i,j,k,n_levels+1,ii),0.d0)
                endif
            enddo
!print*,gm_ion(1,1,1),gm_rec(1,1,1)
!stop
            !divide rates by total neutral/plasma density for consistency
!            Gm_ion(i,j,k)=Gm_ion(i,j,k)/(Nexcite(i,j,k,1)+Nexcite(i,j,k,2)+Nexcite(i,j,k,3)&
!                          +Nexcite(i,j,k,4)+Nexcite(i,j,k,5))        
!            Gm_rec(i,j,k)=Gm_rec(i,j,k)/Nexcite(i,j,k,6)
    enddo;enddo;enddo

  end subroutine get_col_ion_coeff  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine get_radrat_fixed(Trad,Telec,Tneut,nelec,Gm_ion_rad,Gm_rec_rad,get_ref_vals,rate_subset)
!Optically thin radiative rates of the n-level hydrogen atom in the radiation field
!J_nu = W*B_nu(T_rad) (W = rad_dil; flag_rad=3: T_rad = T_neutral for the Lyman
!transitions, a crude approximation of optically thick Lyman lines/continuum).
! - bound-bound: R_lu = W*B_lu*B_nu(T_rad), R_ul = A_ul*(1 + W/(exp(h nu/k T_rad)-1)),
!   oscillator strengths from Goldwire (1968); level energies as in get_col_ion_coeff;
! - photoionisation from level n: R_nc = 4 pi int sigma_n J_nu/(h nu) dnu
!   = 8 pi W sigma_n nu_n^3/c^2 sum_k E1(k x_r), x_r = h nu_n/(k T_rad),
!   with Kramers cross-sections sigma_n(nu) = 2.815e29 g_n/(n^5 nu^3) cm^2
!   (sigma propto nu^-3) and threshold bound-free Gaunt factors g_n
!   (sigma_1 = 6.30e-18 cm^2 at threshold, as Verner et al. 1996);
! - radiative recombination per proton to level n (Milne relation, spontaneous
!   and stimulated): R_cn = (n_n/n_p)_Saha(T_e) 8 pi sigma_n nu_n^3/c^2
!   [E1(x_e) + W sum_k E1(x_e + k x_r)], x_e = h nu_n/(k T_e).
!(Before: the cross-section was multiplied by the statistical weight 2n^2 instead of
!the Gaunt factor and used in cm^2 in SI expressions, so photoionisation and
!radiative recombination were 1e4*2n^2 too fast; the stimulated recombination used a
!table for T_rad = 5000 K; no dilution; continuum index fixed at 6 for flag_rad=2.)
    double precision,intent(in)::Trad,Telec(ix,jx,kx),Tneut(ix,jx,kx),nelec(ix,jx,kx)
    double precision,intent(out)::Gm_ion_rad(ix,jx,kx),Gm_rec_rad(ix,jx,kx)
    integer,intent(in),optional::rate_subset
    logical,intent(in),optional::get_ref_vals
    double precision::nuarr(6,6),fosc(6,6),gfac(6),E(6),gaunt(5),Tradarr(ix,jx,kx)
    double precision::sig,Tr,xr,xe,s_ion,s_rec,sahainv,blu,x
    integer::i,j,k,ii,jj,nl
    integer::i_extent,j_extent,k_extent
    double precision,parameter::h=6.62607015d-34 !Planck's constant [J s]
    double precision,parameter::cli=299792458.d0 !Speed of light [m/s]
    double precision,parameter::ech=1.602176634d-19 !elementary charge [C]
    double precision,parameter::eps0=8.8541878128d-12 !Vacuum permittivity [F m^-1]
    double precision,parameter::melec=9.1093837015d-31 !Electron mass [kg]
    double precision,parameter::kboltz=1.380649d-23 !Boltzmann Constant [J/K]

    if (present(rate_subset)) then
        i_extent=1
        j_extent=1
        k_extent=1
    else
        i_extent=ix
        j_extent=jx
        k_extent=kx
    endif
    nl=n_levels+1

    !Oscillator strengths, from table 1 in Goldwire 1968
    !http://articles.adsabs.harvard.edu//full/1968ApJS...17..445G/0000450.000.html
    fosc(:,:)=0.0d0
    fosc(1,2)=4.1619672d-1
    fosc(1,3)=7.9101563d-2
    fosc(1,4)=2.8991029d-2
    fosc(1,5)=1.3938344d-2
    fosc(2,3)=6.4074704d-1
    fosc(2,4)=1.1932114d-1
    fosc(2,5)=4.4670295d-2
    fosc(3,4)=8.4209639d-1
    fosc(3,5)=1.5058408d-1
    fosc(4,5)=1.0377363d0

    !Level energies [J] below the continuum, the same as in get_col_ion_coeff (so that
    !collisional and radiative rates have the same Saha-Boltzmann equilibrium), and
    !the transition frequencies [Hz] from them (lines l->u; index 6: edge of level n).
    !(They were vacuum wavelengths before; the frequencies change by at most 0.7%.)
    E=[13.598433d0,3.399608d0,1.510937d0,0.849902d0,0.543937d0,0.0d0] !NIST ionisation energies [eV], as get_col_ion_coeff
    E=E*1.602176634d-19
    nuarr=0.d0
    do ii=1,5
       do jj=ii+1,5
          nuarr(ii,jj)=(E(ii)-E(jj))/h
       enddo
       nuarr(ii,6)=E(ii)/h
    enddo

    !Statistical weights
    gfac(1)=2.d0*1.d0**2 !ground state
    gfac(2)=2.d0*2.d0**2 !1st level excitation
    gfac(3)=2.d0*3.d0**2 !2nd level excitation
    gfac(4)=2.d0*4.d0**2 !3rd level excitation
    gfac(5)=2.d0*5.d0**2 !4th level excitation
    gfac(6)=1.d0 !Ionised hydrogen

    !Bound-free Gaunt factors at the threshold of level n (hydrogenic; Karzas & Latter 1961)
    gaunt=[0.7973d0,0.8858d0,0.9213d0,0.9408d0,0.9531d0]

    radrat(:,:,:,:,:)=0.d0
    !Bound-bound
    do ii=1,n_levels
       do jj=ii+1,n_levels
          Tradarr(:,:,:)=Trad
          if ((flag_rad .eq. 3) .and. (ii.eq. 1)) Tradarr(:,:,:)=Tneut !Some appoximation of optically thick Lyman
          !B_lu = (4 pi/(h nu)) * (pi e^2/(4 pi eps0 m_e c)) f_lu (SI line cross-section)
          blu=(4.d0*pi/h/nuarr(ii,jj))*(pi*ech**2/(4.d0*pi*eps0*melec*cli))*fosc(ii,jj)
          do k=1,k_extent; do j=1,j_extent; do i=1,i_extent
             x=h*nuarr(ii,jj)/kboltz/Tradarr(i,j,k)
             !upward: W B_lu B_nu(T_rad)
             radrat(i,j,k,ii,jj)=rad_dil*blu*(2.d0*h*nuarr(ii,jj)**3/cli/cli)/expm1_safe(x)
             !downward: A_ul + W B_ul B_nu = (g_l/g_u) B_lu (2 h nu^3/c^2) (1 + W/(e^x-1))
             radrat(i,j,k,jj,ii)=gfac(ii)/gfac(jj)*blu*(2.d0*h*nuarr(ii,jj)**3/cli/cli)*&
                  (1.d0+rad_dil/expm1_safe(x))
          enddo; enddo; enddo
       enddo
    enddo

    !Bound-free
    do ii=1,n_levels
       !Kramers cross-section at threshold [m^2]
       sig=2.815d29*gaunt(ii)/dble(ii)**5/nuarr(ii,6)**3*1.d-4
       do k=1,k_extent; do j=1,j_extent; do i=1,i_extent
          Tr=Trad
          if ((flag_rad .eq. 3) .and. (ii.eq. 1)) Tr=Tneut(i,j,k) !Some appoximation of optically thick Lyman
          xr=h*nuarr(ii,6)/kboltz/Tr
          xe=h*nuarr(ii,6)/kboltz/Telec(i,j,k)
          !photoionisation: 8 pi W sigma nu^3/c^2 sum_k E1(k x_r)
          s_ion=0.d0 ; s_rec=0.d0
          do jj=1,1000
             s_ion=s_ion+expint1(dble(jj)*xr)
             s_rec=s_rec+expint1(xe+dble(jj)*xr)
             if(expint1(dble(jj)*xr).le.1.d-16*s_ion .and. expint1(xe+dble(jj)*xr).le.1.d-16*max(s_rec,1.d-300)) exit
          enddo
          radrat(i,j,k,ii,nl)=8.d0*pi*rad_dil*sig*nuarr(ii,6)**3/cli/cli*s_ion
          !radiative recombination per proton: (n_n/n_p)_Saha * 8 pi sigma nu^3/c^2 [E1(x_e) + W sum E1(x_e + k x_r)]
          !(n_n/n_p) = n_e g_n/(2 g_p) (h^2/(2 pi m k T_e))^(3/2) exp(E_n/k T_e), E_n = h nu_n = k T_e x_e,
          !so the product with E1(x_e) is written with exp(x_e)*E1(x_e)
          sahainv=nelec(i,j,k)*gfac(ii)/(2.d0*gfac(6))*(h*h/(2.d0*pi*melec*kboltz*Telec(i,j,k)))**1.5d0
          radrat(i,j,k,nl,ii)=sahainv*8.d0*pi*sig*nuarr(ii,6)**3/cli/cli*&
               (expint1_scaled(xe)+rad_dil*s_rec*exp(xe))
       enddo; enddo; enddo
    enddo

    Gm_ion_rad(:,:,:)=0.d0
    Gm_rec_rad(:,:,:)=0.d0
    do ii=1,n_levels
        if(present(get_ref_vals)) then
            Gm_ion_rad(:,:,:)=Gm_ion_rad(:,:,:)+max(Nexcite0(ii)*radrat(:,:,:,ii,n_levels+1),0.d0)
            Gm_rec_rad(:,:,:)=Gm_rec_rad(:,:,:)+max(Nexcite0(n_levels+1)*radrat(:,:,:,n_levels+1,ii),0.d0)
        else
            Gm_ion_rad(:,:,:)=Gm_ion_rad(:,:,:)+max(Nexcite(:,:,:,ii)*radrat(:,:,:,ii,n_levels+1),0.d0)
            Gm_rec_rad(:,:,:)=Gm_rec_rad(:,:,:)+max(Nexcite(:,:,:,n_levels+1)*radrat(:,:,:,n_levels+1,ii),0.d0)
        endif
    enddo
  end subroutine get_radrat_fixed

  !! exp(x)-1, avoiding overflow for large x
  double precision function expm1_safe(x)
    double precision,intent(in)::x
    if(x.gt.700.d0) then
       expm1_safe=huge(1.d0)
    else if(x.lt.1.d-5) then
       expm1_safe=x*(1.d0+0.5d0*x)
    else
       expm1_safe=exp(x)-1.d0
    endif
  end function expm1_safe

  !! Exponential integral E1(x), x > 0 (series for x <= 1, continued fraction
  !! (Lentz) for x > 1; relative accuracy ~1e-14)
  double precision function expint1(x)
    double precision,intent(in)::x
    if(x.gt.700.d0) then
       expint1=0.d0
    else
       expint1=expint1_scaled(x)*exp(-x)
    endif
  end function expint1

  !! exp(x)*E1(x), x > 0
  double precision function expint1_scaled(x)
    double precision,intent(in)::x
    double precision,parameter::euler=0.5772156649015329d0
    double precision::s,term,b,c,d,hh,del,an
    integer::kk
    if(x.le.1.d0) then
       s=0.d0 ; term=1.d0
       do kk=1,200
          term=-term*x/dble(kk)
          s=s+term/dble(kk)
          if(abs(term/dble(kk)).lt.1.d-17) exit
       enddo
       expint1_scaled=(-euler-log(x)-s)*exp(x)
    else
       b=x+1.d0 ; c=1.d0/1.d-300 ; d=1.d0/b ; hh=d
       do kk=1,500
          an=-dble(kk)*dble(kk)
          b=b+2.d0
          d=1.d0/(an*d+b)
          c=b+an/c
          del=c*d
          hh=hh*del
          if(abs(del-1.d0).lt.1.d-15) exit
       enddo
       expint1_scaled=hh
    endif
  end function expint1_scaled
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine ionexpfitinterp1(colloc,zhat,i,sol)
    !Interpolate the exponential integtal using the table of exponential fits 
    !Linear interpolation
    double precision,intent(in)::zhat
    integer,intent(in)::i,colloc
    double precision,intent(out)::sol
    double precision::xmin,xmax,xrange,weight
    integer::xindex

    xmin=expinttab(colloc,1)
    xmax=expinttab(colloc,size(expinttab(colloc,:)))
    xrange=xmax-xmin

    xindex=floor((zhat-xmin)/xrange*size(expinttab(colloc,:)))

    if (xindex .le. 0) xindex=1
    if (xindex .ge. size(expinttab(colloc,:))) xindex=size(expinttab(colloc,:))-1

    weight=(zhat - expinttab(colloc,xindex))/(expinttab(colloc,xindex+1)-expinttab(colloc,xindex))
    sol = (1.0-weight)*expinttab(i+2,xindex) + weight*expinttab(i+2,xindex+1);
!print*,xindex,xmin,zhat,xrange,xmax
!print*,expinttab(1,xindex),zhat,expinttab(1,xindex+1)
!print*,expinttab(i+2,xindex),sol,expinttab(i+2,xindex+1)
!stop
  end subroutine ionexpfitinterp1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine ionexpfitinterp2(colloc,zhat,i,sol,rad)
    !Interpolate the exponential integtal using the table of exponential fits 
    !Quadratic interpolation
    !WORK IN PROGRESS
    double precision,intent(in)::zhat
    integer,intent(in)::i,colloc,rad
    double precision,intent(out)::sol
    double precision::xmin,xmax,xrange,weight0,weight1,weight2
    integer::xindex,xindex0,xindex1,xindex2


	if (rad .eq. 0) then
		xmin=expinttab(colloc,1)
		xmax=expinttab(colloc,size(expinttab(colloc,:)))
		xrange=xmax-xmin

		xindex=floor((zhat-xmin)/xrange*size(expinttab(colloc,:)))

		if (xindex .le. 0) xindex=1
		!(quadratic stencil xindex..xindex+2: at most size-2; was size-1, which read past the table)
		if (xindex .ge. size(expinttab(colloc,:))-1) xindex=size(expinttab(colloc,:))-2

		xindex0=xindex
		xindex1=xindex+1
		xindex2=xindex+2

		weight0=((zhat                -expinttab(colloc,xindex1))*(zhat                - expinttab(colloc,xindex2)))/&
		        ((expinttab(colloc,xindex0)-expinttab(colloc,xindex1))*(expinttab(colloc,xindex0)- expinttab(colloc,xindex2)))
		weight1=((zhat                -expinttab(colloc,xindex0))*(zhat                - expinttab(colloc,xindex2)))/&
		        ((expinttab(colloc,xindex1)-expinttab(colloc,xindex0))*(expinttab(colloc,xindex1)- expinttab(colloc,xindex2)))
		weight2=((zhat                -expinttab(colloc,xindex0))*(zhat                - expinttab(colloc,xindex1)))/&
		        ((expinttab(colloc,xindex2)-expinttab(colloc,xindex0))*(expinttab(colloc,xindex2)- expinttab(colloc,xindex1)))

		
		sol = weight0*expinttab(i+2,xindex0)+weight1*expinttab(i+2,xindex1)+weight2*expinttab(i+2,xindex2)
	elseif (rad .eq. 1) then
		xmin=radexpinttab(colloc,1)
		xmax=radexpinttab(colloc,size(radexpinttab(colloc,:)))
		xrange=xmax-xmin

		xindex=floor((zhat-xmin)/xrange*size(radexpinttab(colloc,:)))

		if (xindex .le. 0) xindex=1
		if (xindex .ge. size(radexpinttab(colloc,:))-1) xindex=size(radexpinttab(colloc,:))-2

		xindex0=xindex
		xindex1=xindex+1
		xindex2=xindex+2

		weight0=((zhat - radexpinttab(colloc,xindex1))*(zhat - radexpinttab(colloc,xindex2)))/&
		        ((radexpinttab(colloc,xindex0)-radexpinttab(colloc,xindex1))*&
				(radexpinttab(colloc,xindex0)- radexpinttab(colloc,xindex2)))
		weight1=((zhat - radexpinttab(colloc,xindex0))*(zhat - radexpinttab(colloc,xindex2)))/&
		        ((radexpinttab(colloc,xindex1)-radexpinttab(colloc,xindex0))*&
				(radexpinttab(colloc,xindex1)- radexpinttab(colloc,xindex2)))
		weight2=((zhat - radexpinttab(colloc,xindex0))*(zhat - radexpinttab(colloc,xindex1)))/&
		        ((radexpinttab(colloc,xindex2)-radexpinttab(colloc,xindex0))*&
				(radexpinttab(colloc,xindex2)- radexpinttab(colloc,xindex1)))
		
		sol = weight0*radexpinttab(i+2,xindex0)+weight1*radexpinttab(i+2,xindex1)+weight2*radexpinttab(i+2,xindex2)
!print*,colloc,i+2,xindex
!print*,radexpinttab(colloc,xindex),zhat,radexpinttab(colloc,xindex+1)
!print*,radexpinttab(i+2,xindex),sol,radexpinttab(i+2,xindex+1)
	else
		print*,'Something wrong with the integral tables!'
		stop
	endif
!print*,xindex,xmin,zhat,xrange,xmax
!stop
  end subroutine ionexpfitinterp2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine ionexpfittest(zhat,istar,stepsize,tol,sol)
    !numerical integration of the exponential
    !This needs work
    double precision,intent(in)::zhat,istar,stepsize,tol
    double precision,intent(out)::sol
    double precision::a,b,fa,fb,sol0,dif,solt

    a=1.d0
    b=a+stepsize
    fa=exp(-zhat*a)*a**(-istar)
    fb=exp(-zhat*b)*b**(-istar)
    sol0=0.5d0*(b-a)*(fa+fb)
    sol=sol0

    dif=1.d0

    do while (dif .gt. tol)
        a=b
        b=a+stepsize
        fa=exp(-zhat*a)*a**(-istar)
        fb=exp(-zhat*b)*b**(-istar)
        solt=0.5d0*(b-a)*(fa+fb)
        sol=sol+solt
        dif=solt/sol0
    enddo

  end subroutine ionexpfittest
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine expintruttonn1(x,sol)
!Exponential integral as deffined by Rutton 2003, page 78
!Abramowitz and Stegun(1964), solution 5.1.11 (results pair with Rutton 1999 table 4.1)
    double precision,intent(in)::x
    double precision,intent(out)::sol
    double precision::oldsol,diff
    integer::i
    if (x .LT. 9.5) then 
        sol=-0.5772155-dlog(x)  !constant is Eulars constant
        oldsol=sol
        diff=1.0
        i=1
        do while (diff .GT. 0.0000001)
            oldsol=sol
            sol=sol-(-1.d0)**i*x**i/(dble(i)*gamma(dble(i+1))) !gamma(i+1)=i! I think
            diff=abs((sol-oldsol)/sol)
            i=i+1
        enddo
    else
        sol=dexp(-x)/x !Large value approximation (Rutton 2003, just below eqn 4.13)
    endif

END subroutine
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine hydrogen_excitation_update(dt,U_m,U_h)
! update the hydrogen excitation states
!This routine is copied in scheme rot so double changes needed. Should fix at some point
  double precision,intent(in)::dt,U_m(ix,jx,kx,nvar_m),U_h(ix,jx,kx,nvar_h)
  double precision::rom(ix,jx,kx),roh(ix,jx,kx)
  double precision::dntot
  double precision::dneutv(ix,jx,kx,n_levels+1)
  double precision::conv(ix,jx,kx,n_levels+1),conv_temp(ix,jx,kx)
  double precision::dntotv(ix,jx,kx)
  integer::i,j,k,ii,jj,nmaxloc
  rom(:,:,:)=U_m(:,:,:,1)
  roh(:,:,:)=U_h(:,:,:,1)
!Vector form
!The new number of electrons/protons is:
    !Nexcite(:,:,:,6)=rom
!    do k=1,kx;do j=1,jx; do i=1,ix
            ! Calculate the change in each neutral species
            dntotv(:,:,:)=0.d0
            dneutv(:,:,:,:)=0.d0
            conv(:,:,:,:)=0.d0 !(the ion entry was used uninitialised)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!do the plasma
ii=n_levels+1
        do jj=1,n_levels
            dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*colrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
            			Nexcite(:,:,:,ii)*colrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
            if (flag_rad .ge. 2) then
                dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*radrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
                			Nexcite(:,:,:,ii)*radrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
            endif
        enddo            

jj=n_levels+1
do ii=1,n_levels
    dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*colrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
			    Nexcite(:,:,:,ii)*colrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
    if (flag_rad .ge. 2) then
        dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*radrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
        			Nexcite(:,:,:,ii)*radrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
    endif
enddo
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Do the neutrals            
            do ii=1,n_levels
                do jj=1,n_levels
                    dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*colrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
                    			Nexcite(:,:,:,ii)*colrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
                    if (flag_rad .ge. 2) then
                        dneutv(:,:,:,ii)=dneutv(:,:,:,ii)+Nexcite(:,:,:,jj)*radrat(:,:,:,jj,ii)/Gm_rec_ref*t_ir - &
                        			Nexcite(:,:,:,ii)*radrat(:,:,:,ii,jj)/Gm_rec_ref*t_ir
                    endif
                    	 
                    
!                    print*,ii,jj,Nexcite(1,1,1,jj)*colrat(1,1,1,jj,ii)/Gm_rec_ref*t_ir,&
!                    	Nexcite(1,1,1,ii)*colrat(1,1,1,ii,jj)/Gm_rec_ref*t_ir
!print*,ii,jj,dneutv(1,1,1,ii)
                enddo
                
                !Convective term (neutrals)
!                if (s_order .ne. 4) .or. (s_order .ne. 1) then
!                	print*,'Convective term only works in 1st and 4th order at the moment'
!                	stop
!            	endif
                if (ii .le. n_levels) then
		            call derivative(conv_temp,Nexcite(:,:,:,ii),1)
		            conv(:,:,:,ii)=conv_temp*U_h(:,:,:,2)/U_h(:,:,:,1)
		            if (ndim .gt. 1) then
		            	call derivative(conv_temp,Nexcite(:,:,:,ii),2)
		            	conv(:,:,:,ii)=conv(:,:,:,ii)+conv_temp*U_h(:,:,:,3)/U_h(:,:,:,1)
		           		if (ndim .gt. 2) then
		           			call derivative(conv_temp,Nexcite(:,:,:,ii),3)
		           			conv(:,:,:,ii)=conv(:,:,:,ii)+conv_temp*U_h(:,:,:,4)/U_h(:,:,:,1)
	           			endif
           			endif
       			endif
       			!Convective term (plasma)
				!Not actually needed since ro_p is sorted out by the main code
!                if (ii .eq. 6) then
!		            call derivative(conv_temp,Nexcite(:,:,:,ii),1)
!		            conv(:,:,:,ii)=conv_temp*U_m(:,:,:,2)/U_m(:,:,:,1)
!		            if (ndim .gt. 1) then
!		            	call derivative(conv_temp,Nexcite(:,:,:,ii),2)
!		            	conv(:,:,:,ii)=conv(:,:,:,ii)+conv_temp*U_m(:,:,:,3)/U_m(:,:,:,1)
!		           		if (ndim .gt. 2) then
!		           			call derivative(conv_temp,Nexcite(:,:,:,ii),3)
!		           			conv(:,:,:,ii)=conv(:,:,:,ii)+conv_temp*U_m(:,:,:,4)/U_m(:,:,:,1)
!	           			endif
!          			endif
!      			endif
            enddo
	    !Include the convective derivative
!print*,conv(3,:,1,2)
!print*,'dneut'
!print*,conv(1,1,1,1:n_levels+1)
!print*,n_levels
!print*,shape(dneutv(:,:,:,1:n_levels+1))
!print*,shape(conv(:,:,:,1:n_levels+1))
!stop
	    dneutv(:,:,:,1:n_levels+1)=dneutv(:,:,:,1:n_levels+1)-conv(:,:,:,1:n_levels+1)
!print*,dneut
!print*,colrat(i,j,k,:,:)
!print*,Nexcite(1,1,1,:)
!print*,colrat(1,1,1,6,:)
!print*,dneutv(1,1,1,:)*dt
            !Reaction terms implicit (backward Euler) in each cell, advection explicit:
            !    (I - dt M) N_new = N_old - dt conv,   M the rate matrix (colrat, radrat).
            !The explicit update N_new = N_old + dt dneutv was unstable with the (corrected) collisional rates:
            !transitions between the excited levels of hot, dense plasma are much faster than 1/dt, so the
            !populations overshot below zero, were clamped, and the time step collapsed. Backward Euler is
            !stable for any dt, keeps the populations positive (I - dt M is an M-matrix) and conserves their
            !sum; for small dt*rates it is the explicit update. (dneutv above is still the explicit rate.)
            !(The old update also used the section 1:1:n_levels+1, i.e. only the ground level.)
            call levels_backward_euler(dt,conv)
            where (Nexcite>1.e-16)
                Nexcite = Nexcite
            elsewhere
                Nexcite = 1.e-16
            end where
!Find the total 'new' neutral density
!			dntotv(:,:,:)=sum(Nexcite(:,:,:,1:5),DIM=4)
!			Nexcite(:,:,:,1)=Nexcite(:,:,:,1)/dntotv(:,:,:)*roh
!			Nexcite(:,:,:,2)=Nexcite(:,:,:,2)/dntotv(:,:,:)*roh
!			Nexcite(:,:,:,3)=Nexcite(:,:,:,3)/dntotv(:,:,:)*roh
!			Nexcite(:,:,:,4)=Nexcite(:,:,:,4)/dntotv(:,:,:)*roh
!			Nexcite(:,:,:,5)=Nexcite(:,:,:,5)/dntotv(:,:,:)*roh
!print*,Nexcite(1,1,1,:),sum(Nexcite(1,1,1,1:5))
            !Bound levels scaled together to the neutral density (their fractions kept). (The difference used to go
            !into the ground level alone: where the neutral density collapses, e.g. a fully ionised current sheet,
            !the ground level was clamped at 1e-16 while the excited levels kept densities above rho_n, so
            !Gm_ion = sum N_l R_l / rho_n grew without bound (3e9) and cfl_pip_ir reduced dt to 1e-11.)
            dntotv(:,:,:)=sum(Nexcite(:,:,:,1:n_levels),DIM=4)
            do ii=1,n_levels
               Nexcite(:,:,:,ii)=Nexcite(:,:,:,ii)*roh/dntotv
            enddo
!print*,dntotv(1,1,1),dt
!            Nexcite(:,:,:,1)=roh(:,:,:)*Nexcite(:,:,:,1)/dntotv(:,:,:)
!            Nexcite(:,:,:,2)=roh(:,:,:)*Nexcite(:,:,:,2)/dntotv(:,:,:)
!            Nexcite(:,:,:,3)=roh(:,:,:)*Nexcite(:,:,:,3)/dntotv(:,:,:)
!            Nexcite(:,:,:,4)=roh(:,:,:)*Nexcite(:,:,:,4)/dntotv(:,:,:)
!            Nexcite(:,:,:,5)=roh(:,:,:)*Nexcite(:,:,:,5)/dntotv(:,:,:)
		Nexcite(:,:,:,n_levels+1)=rom(:,:,:)!*Nexcite(:,:,:,6)/dntotv(:,:,:)
	!Boundary exchange for neutral level population
	do ii=1,n_levels+1
		call bnd_energy(Nexcite(:,:,:,ii))
	enddo
!stop
!    enddo;enddo;enddo
!print*,Nexcite(1,1,1,6),rom(1,1,1),sum(Nexcite(1,1,1,1:5)),roh(1,1,1)
  end subroutine hydrogen_excitation_update
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine levels_backward_euler(dt,conv)
  !One backward Euler step of the level populations Nexcite (levels 1..n_levels and the ion) in each cell:
  !    sum_b [delta_ab + dt sum_c R_ac delta_ab - dt R_ba] N_b,new = N_a,old - dt conv_a,
  !R_ab = rate a -> b per particle in simulation units (colrat, and radrat with flag_rad >= 2, over
  !Gm_rec_ref times t_ir). Dense Gaussian elimination with partial pivoting (6 x 6 at most).
  double precision,intent(in)::dt,conv(ix,jx,kx,n_levels+1)
  double precision::A(n_levels+1,n_levels+1),b(n_levels+1),R(n_levels+1,n_levels+1),fac,tmp
  integer::i,j,k,ia,ib,ic,ip,nl
  nl=n_levels+1
  do k=1,kx;do j=1,jx;do i=1,ix
     do ia=1,nl; do ib=1,nl
        R(ia,ib)=0.d0
        if (ia.ne.ib) then
           R(ia,ib)=colrat(i,j,k,ia,ib)
           if (flag_rad .ge. 2) R(ia,ib)=R(ia,ib)+radrat(i,j,k,ia,ib)
           R(ia,ib)=R(ia,ib)/Gm_rec_ref*t_ir
        endif
     enddo; enddo
     do ia=1,nl
        do ib=1,nl
           A(ia,ib)=-dt*R(ib,ia)
        enddo
        A(ia,ia)=1.d0+dt*sum(R(ia,:))
        b(ia)=Nexcite(i,j,k,ia)-dt*conv(i,j,k,ia)
     enddo
     do ic=1,nl   !elimination with partial pivoting
        ip=ic
        do ia=ic+1,nl
           if (abs(A(ia,ic)) .gt. abs(A(ip,ic))) ip=ia
        enddo
        if (ip .ne. ic) then
           do ib=1,nl
              tmp=A(ic,ib); A(ic,ib)=A(ip,ib); A(ip,ib)=tmp
           enddo
           tmp=b(ic); b(ic)=b(ip); b(ip)=tmp
        endif
        do ia=ic+1,nl
           fac=A(ia,ic)/A(ic,ic)
           A(ia,ic:nl)=A(ia,ic:nl)-fac*A(ic,ic:nl)
           b(ia)=b(ia)-fac*b(ic)
        enddo
     enddo
     do ia=nl,1,-1   !back substitution
        b(ia)=(b(ia)-sum(A(ia,ia+1:nl)*b(ia+1:nl)))/A(ia,ia)
     enddo
     Nexcite(i,j,k,1:nl)=b(1:nl)
  enddo;enddo;enddo
  end subroutine levels_backward_euler

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine IRgetionpot(nde,Te_p,enloss,photo_heat,photo_cool)
! calculate the ionisation potential loss
  double precision,intent(in)::nde(ix,jx,kx),Te_p(ix,jx,kx)
  double precision,intent(out)::enloss(ix,jx,kx),photo_heat(ix,jx,kx),photo_cool(ix,jx,kx)
  double precision::ieloss(ix,jx,kx),iegain(ix,jx,kx),Eev(6)
  double precision::photo_ion_excess(6),T_e_local,dT_photon_cool_table
  integer:: i,j,k,ii,tab_loc

Eev=[13.598433d0,3.399608d0,1.510937d0,0.849902d0,0.543937d0,0.0d0] !NIST, as get_col_ion_coeff

ieloss(:,:,:)=0.d0
iegain(:,:,:)=0.d0

do i=1,n_levels
    !Ionisation potential energy
    ieloss(:,:,:)=ieloss(:,:,:)+colrat(:,:,:,i,n_levels+1)*Eev(i)*nexcite(:,:,:,i)
    !Recombination gain
    iegain(:,:,:)=iegain(:,:,:)+colrat(:,:,:,n_levels+1,i)*Eev(i)*nexcite(:,:,:,n_levels+1)
    !Excitation i -> j and de-excitation j -> i, each pair i < j once (the loop over
    !j=2,n_levels for every i counted the transitions between excited levels twice:
    !i > j as excitation with negative energy and again as de-excitation)
    do j=i+1,n_levels
        !Excitation energy loss
        ieloss=ieloss+nexcite(:,:,:,i)*colrat(:,:,:,i,j)*(Eev(i)-Eev(j))
        !De-excitation energy gain
        iegain=iegain+nexcite(:,:,:,j)*(colrat(:,:,:,j,i)*(Eev(i)-Eev(j)))
    enddo
enddo

!Ionisation potential energy
!ieloss(:,:,:)=colrat(:,:,:,1,6)*13.6*nexcite(:,:,:,1)+&
!        colrat(:,:,:,2,6)*3.4*nexcite(:,:,:,2)+&
!        colrat(:,:,:,3,6)*1.51*nexcite(:,:,:,3)+&
!        colrat(:,:,:,4,6)*0.85*nexcite(:,:,:,4)+&
!        colrat(:,:,:,5,6)*0.54*nexcite(:,:,:,5)

!Excitation energy loss
!do i=1,n_levels; do j=2,n_levels
!ieloss=ieloss+nexcite(:,:,:,i)*colrat(:,:,:,i,j)*(Eev(i)-Eev(j))
!enddo; enddo
!ieloss=ieloss+nexcite(:,:,:,1)*(colrat(:,:,:,1,2)*(Eev(1)-Eev(2))+colrat(:,:,:,1,3)*(Eev(1)-Eev(3))+&
!                    colrat(:,:,:,1,4)*(Eev(1)-Eev(4))+colrat(:,:,:,1,5)*(Eev(1)-Eev(5)))+&
!              nexcite(:,:,:,2)*(colrat(:,:,:,2,3)*(Eev(2)-Eev(3))+colrat(:,:,:,2,4)*(Eev(2)-Eev(4))+&
!                    colrat(:,:,:,2,5)*(Eev(2)-Eev(5)))+&
!              nexcite(:,:,:,3)*(colrat(:,:,:,3,4)*(Eev(3)-Eev(4))+colrat(:,:,:,3,5)*(Eev(3)-Eev(5)))+&
!              nexcite(:,:,:,4)*(colrat(:,:,:,4,5)*(Eev(4)-Eev(5)))

!Recombination gain
!iegain(:,:,:)=colrat(:,:,:,6,1)*13.6*nexcite(:,:,:,6)+&
!        colrat(:,:,:,6,2)*3.4*nexcite(:,:,:,6)+&
!        colrat(:,:,:,6,3)*1.51*nexcite(:,:,:,6)+&
!        colrat(:,:,:,6,4)*0.85*nexcite(:,:,:,6)+&
!        colrat(:,:,:,6,5)*0.54*nexcite(:,:,:,6)
        
!deexcitation gain              
!iegain=iegain+nexcite(:,:,:,2)*(colrat(:,:,:,2,1)*(Eev(1)-Eev(2)))+&
!			nexcite(:,:,:,3)*(colrat(:,:,:,3,1)*(Eev(1)-Eev(3))+colrat(:,:,:,3,2)*(Eev(3)-Eev(2)))+&
!			nexcite(:,:,:,4)*(colrat(:,:,:,4,1)*(Eev(1)-Eev(4))+colrat(:,:,:,4,2)*(Eev(2)-Eev(4))+&
!				colrat(:,:,:,4,3)*(Eev(3)-Eev(4)))+&
!			nexcite(:,:,:,5)*(colrat(:,:,:,5,1)*(Eev(1)-Eev(5))+colrat(:,:,:,5,2)*(Eev(2)-Eev(5))+&
!				colrat(:,:,:,5,3)*(Eev(3)-Eev(5))+colrat(:,:,:,5,4)*(Eev(4)-Eev(5)))

    if(mod(flag_col,2) .eq. 1) then
    	    enloss=(ieloss-iegain)/gm/T0/8.6173e-5
    elseif(mod(flag_col,2) .eq. 0) then
	    !Energy in eV to simulation units, as the empirical ion_pot: x beta/(2 T0 k). (It was divided by this factor,
	    !which made the n-level energy exchange (2 T0 k/beta)^2 ~ 300 times too large for beta = 0.1, T0 = 1e4 K.)
	    !The pressure unit is p0 = (1+f_p_ini) n_H k T0/(beta/2) (total pressure beta/2 of the initial
	    !state, as tfac), so one eV per H atom is beta/(2 (1+f_p_ini) k T0) in simulation units.
	    enloss=(ieloss-iegain)*(beta/T0/2.d0/8.6173e-5/(1.d0+f_p_ini))
    else
	    print*,'option not included!'
	    stop
    endif

    !Normalise based on parameters    
    enloss=enloss/Gm_rec_ref*t_ir
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1
    photo_heat(:,:,:)=0.d0
    photo_cool(:,:,:)=0.d0
    !Photon energy transfer terms
    if (flag_photo_heating .eq. 1) then
        !if(abs(Trad-6000.0) .gt. 1.0) stop
        photo_ion_excess=[0.4813d0,0.4451d0,0.4016d0,0.3534d0,0.3079d0,0.0d0] !mean photon energy above threshold [eV], Trad = 5777 K, NIST energies
        !(as the SAMS n-level model, photoionisation_excess_eV; was [14.08,3.84,1.91,1.20,0.85]-Eev with the rounded energies)
        !print*,photo_ion_excess(1:n_levels+1)
        
        !photo_heat(:,:,:)=0.d0
        !photo_cool(:,:,:)=0.d0
        do i=1,n_levels
            !Photo-ionisation heating
            !print*,photo_heat(1,1,1),radrat(1,1,1,i,n_levels+1),nexcite(1,1,1,i)
            photo_heat(:,:,:)=photo_heat(:,:,:)+radrat(:,:,:,i,n_levels+1)*photo_ion_excess(i)*nexcite(:,:,:,i)
        enddo
        
        !Cooling term depends on local temperature so need to loop over grid
        dT_photon_cool_table=rad_cooling_h(3,1)-rad_cooling_h(2,1)
        do k=1,kx;do j=1,jx;do i=1,ix
            T_e_local=dlog10(Te_p(i,j,k)*T0/tfac) !Temperature in Kelvin
            !kept inside the table (outside it the run stopped with an index out of range)
            T_e_local=min(max(T_e_local,rad_cooling_h(1,1)),rad_cooling_h(size(rad_cooling_h,1),1))
            !print*,'Temperature,dim in log10',T_e_local,dT_photon_cool_table,rad_cooling_h(1,1)
            tab_loc=1+floor((T_e_local-rad_cooling_h(1,1))/dT_photon_cool_table)
            tab_loc=min(max(tab_loc,1),size(rad_cooling_h,1)-1)
            !print*,tab_loc,rad_cooling_h(tab_loc,1),T_e_local,rad_cooling_h(tab_loc+1,1)
            do ii=1,n_levels
                photo_cool(i,j,k)=photo_cool(i,j,k)+(rad_cooling_h(tab_loc,ii+1)+(T_e_local-rad_cooling_h(tab_loc,1))*&
                                  (rad_cooling_h(tab_loc+1,ii+1)-rad_cooling_h(tab_loc,ii+1))/&
                                  (rad_cooling_h(tab_loc+1,1)-rad_cooling_h(tab_loc,1)))*& !Photo excess energy
                                  nexcite(i,j,k,n_levels+1)*radrat(i,j,k,n_levels+1,ii) !Include the rate and level populate
                !Only the electron's kinetic energy is lost by the plasma: the ionisation energy Eev(ii) was taken from
                !the thermal energy at ionisation (ieloss) or supplied by the photon (photo_heat adds only the excess),
                !so subtracting it again here counted it twice.
                !print*,photo_cool(i,j,k),ii,radrat(i,j,k,n_levels+1,ii),nexcite(i,j,k,n_levels+1)
            enddo
        enddo;enddo;enddo
        
        
        if(mod(flag_col,2) .eq. 1) then
        	photo_heat=(photo_heat)/gm/T0/8.6173e-5
            photo_cool=(photo_cool)/gm/T0/8.6173e-5
        elseif(mod(flag_col,2) .eq. 0) then
	        photo_heat=(photo_heat)*(beta/T0/2.d0/8.6173e-5/(1.d0+f_p_ini)) !(was divided, as enloss above)
            photo_cool=(photo_cool)*(beta/T0/2.d0/8.6173e-5/(1.d0+f_p_ini))
        else
	        print*,'option not included!'
	        stop
        endif

        !Normalise based on parameters    
        photo_heat=photo_heat/Gm_rec_ref*t_ir
        photo_cool=photo_cool/Gm_rec_ref*t_ir
        
        !print*,photo_heat(1,1,1),enloss(1,1,1)
    endif
    

  end subroutine IRgetionpot
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine read_rad_cooling_hydrogen(flag_rad)
!Read in the photon energy lost during photorecombination as a function of temperature
USE HDF5

	integer,intent(in)::flag_rad
	INTEGER :: ErrorFlag	
	INTEGER(HID_T) :: file_id
    INTEGER(HID_T) :: dset_id       ! Dataset identifier
    INTEGER(HID_T) :: space_id       ! Dataspace identifier
    INTEGER(HID_T) :: dtype_id       ! Dataspace identifier
    INTEGER(HSIZE_T), DIMENSION(2) :: data_dims
    INTEGER(HSIZE_T), DIMENSION(2) :: max_dims
!	Character(len=65),parameter::filename='lossfunc.h5'
    Character(len=65),parameter::filename='ave_photon_energy_rec.hdf5'
	CHARACTER(LEN=4)::transition_name
	INTEGER::nelements,i
	
	if (my_rank == 0) print*,'Reading file'
		CALL h5open_f(ErrorFlag)
		CALL h5fopen_f (filename, H5F_ACC_RDONLY_F, file_id, ErrorFlag)
		CALL h5dopen_f(file_id, 'T_elec', dset_id, ErrorFlag)
		CALL h5dget_space_f(dset_id, space_id,ErrorFlag)
		
		!Get dataspace dims
		CALL h5sget_simple_extent_dims_f(space_id,data_dims, max_dims, ErrorFlag)

		nelements = data_dims(1)

		!Allocate dimensions to dset_data for reading
		ALLOCATE(rad_cooling_h(nelements,n_levels+1))
		
		print*,'T_elec'
		CALL h5dopen_f(file_id, 'T_elec', dset_id, ErrorFlag)
		CALL h5dget_space_f(dset_id, space_id,ErrorFlag)
		CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rad_cooling_h(:,1), data_dims, ErrorFlag)
!do i=1,nelements
!print*,rad_cooling_h(i,1)
!enddo
        do i=1,n_levels
            write(transition_name, '(a, i0)') 'p-n', i-1
            print*,transition_name
            CALL h5dopen_f(file_id, transition_name, dset_id, ErrorFlag)
		    CALL h5dget_space_f(dset_id, space_id,ErrorFlag)
		    CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rad_cooling_h(:,i+1), data_dims, ErrorFlag)
        enddo
		!Get data
		!CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rad_cooling_h(:,1), data_dims, ErrorFlag)
		
		!CALL h5dopen_f(file_id, dset2name, dset_id, ErrorFlag)
		!CALL h5dget_space_f(dset_id, space_id,ErrorFlag)
		!CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rad_cooling_h(:,2), data_dims, ErrorFlag)
		
		CALL h5close_f(ErrorFlag)

!                if (maxval(radlossfun(:,1)) .GE. 100.0) then
!                        if (my_rank == 0) print*,'Converting rad table to log T'
!                        radlossfun(:,1)=dlog10(radlossfun(:,1))
!                endif

!		radlossfun(:,2)=radlossfun(:,2)/maxval(radlossfun(:,2))
    if (my_rank ==0) print*,'photon cooling file read'
!		do i=1,nelements
!			print*,radlossfun(i,1),radlossfun(i,2)!/maxval(radlossfun(:,2))
!		enddo


end subroutine read_rad_cooling_hydrogen

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine get_initial_xin(Pr_tot,Te_tot,N_tot,xi_n0)
    !return initial xi_n and total number density from
    !  total pressure and temperature
    ! assumption 
    !  -ionization equilibrium
    !    f(T)[f_T] is temperature dependence of ionization and recombination
    !    ionization rate    : nu_ion(T)*n_p*n_n
    !    recombination rate : nu_rec(T)*n_p**3
    !    f(T)=nu_ion(T)/nu_rec(T)
    double precision,intent(in)::Pr_tot(ix,jx,kx),Te_tot(ix,jx,kx)
    double precision,intent(out)::xi_n0(ix,jx,kx),N_tot(ix,jx,kx)
    double precision N_pr(ix,jx,kx),N_i(ix,jx,kx),N_n(ix,jx,kx),f_T(ix,jx,kx)
    f_T=ion_temperature(Te_tot)/rec_temperature(Te_tot)
    N_pr=Pr_tot/Te_tot*gm    
    N_i=-f_T+dsqrt(f_T*(f_T+N_pr))
    N_n=N_i*N_i/f_T    
    N_tot=N_i+N_n
    xi_n0=N_n/N_tot        
  end subroutine get_initial_xin

  subroutine get_NT_from_PX(Pr_tot,xi_n0,N_tot,Te_tot)
    !return initial temperature and total number density from
    !  total pressure and neutral fraction
    ! assumption 
    !  -ionization equilibrium
    !    f(T)[f_T] is temperature dependence of ionization and recombination
    !    ionization rate    : nu_ion(T)*n_p*n_n
    !    recombination rate : nu_rec(T)*n_p**3
    !    f(T)=nu_ion(T)/nu_rec(T)
    !    *** f_T must independent of temperature
    double precision,intent(in)::Pr_tot(ix,jx,kx),xi_n0(ix,jx,kx)
    double precision,intent(out)::N_tot(ix,jx,kx)
    double precision,intent(inout)::Te_tot(ix,jx,kx)
    double precision N_pr(ix,jx,kx),N_i(ix,jx,kx),N_n(ix,jx,kx),f_T(ix,jx,kx)
    f_T=ion_temperature(Te_tot)/rec_temperature(Te_tot)
    N_i=xi_n0/(1.0d0-xi_n0)*f_T
    N_n=xi_n0/(1.0d0-xi_n0)*N_i
    N_tot=N_i+N_n
    Te_tot=gm*Pr_tot/(2.0d0*N_i+N_n)    
  end subroutine get_NT_from_PX


  subroutine initialize_xin(flag_amb,flag_col)
    integer,intent(inout)::flag_amb,flag_col
    if (flag_amb.eq.0) return
    if(flag_col.eq.0) flag_col=1
    xin_type=mod((flag_amb/10),10)
    flag_amb=mod(flag_amb,10)
  end subroutine initialize_xin
  
  subroutine set_xin(U_h,U_m)
    double precision,intent(inout)::U_h(ix,jx,kx,nvar_h),U_m(ix,jx,kx,nvar_m)
    integer i,j,k
    double precision,parameter::r_x=10.0d0,r_y=10.0d0,r_z=5.0d0
    double precision tmp,alpha_1,alpha_0
    if(xin_type.eq.0) then
       xi_n=n_fraction
    elseif(xin_type.eq.1)then
       alpha_0=n_fraction/(1-n_fraction)
       alpha_1=1.0d0
       do k=1,kx;do j=1,jx;do i=1,ix
          !       tmp=alpha_0+(alpha_1-alpha_0)*min(1.0d0,y(j)/r_y)
          tmp=alpha_0+(alpha_1-alpha_0)*((tanh((x(i)-r_x)/2.0d0)+1.0d0)*0.5d0 &
               +(1.0d0-tanh((x(i)+r_x)/2.0d0))*0.5d0)
          xi_n(i,j,k)=tmp/(1.0d0+tmp)
       enddo;enddo;enddo       
    endif
  end subroutine set_xin

  !  subroutine source_PIP(U_h0,U_m0,U_h,U_m,dt_coll_i,dt_sub,S_h,S_m)
  subroutine source_PIP(U_h0,U_m0,U_h,U_m,dt_coll_i,S_h,S_m)  
    double precision,intent(inout):: S_h(ix,jx,kx,nvar_h),S_m(ix,jx,kx,nvar_m)
    double precision,intent(inout):: U_h(ix,jx,kx,nvar_h),U_m(ix,jx,kx,nvar_m)
    double precision,intent(inout):: U_h0(ix,jx,kx,nvar_m),U_m0(ix,jx,kx,nvar_m)
    double precision:: dS(ix,jx,kx,nvar_h)
    !    double precision, intent(inout):: dt_coll_i,dt_sub
    double precision, intent(inout):: dt_coll_i
    double precision temp(ix,jx,kx),te(ix,jx,kx),nte(ix,jx,kx)
    double precision pr(ix,jx,kx),npr(ix,jx,kx)
    double precision de(ix,jx,kx),nde(ix,jx,kx)
    double precision vx(ix,jx,kx),nvx(ix,jx,kx)
    double precision vy(ix,jx,kx),nvy(ix,jx,kx)
    double precision vz(ix,jx,kx),nvz(ix,jx,kx)
    double precision bx(ix,jx,kx),by(ix,jx,kx),bz(ix,jx,kx)
    double precision kapper(ix,jx,kx),lambda(ix,jx,kx)
    double precision A(ix,jx,kx),B(ix,jx,kx),D(ix,jx,kx)
    double precision dneut(ix,jx,kx,6)
    integer i,j   
    dS=0.0
    call cq2pv_hd(nde,nvx,nvy,nvz,npr,U_h)
    call cq2pv_mhd(de,vx,vy,vz,pr,bx,by,bz,U_m)
    te=pr/de*gm*mu_p
    nte=npr/nde*gm*mu_n
    
    if(flag_pip_imp.eq.1) then
       temp=dt_coll_i*(u_h(:,:,:,1)+u_m(:,:,:,1))
       dS(:,:,:,2)=(u_m(:,:,:,1)*u_h(:,:,:,2)-u_h(:,:,:,1)*u_m(:,:,:,2)) &
            *(1.0d0-exp(-ac*temp))/temp
       dS(:,:,:,3)=(u_m(:,:,:,1)*u_h(:,:,:,3)-u_h(:,:,:,1)*u_m(:,:,:,3)) &
            *(1.0d0-exp(-ac*temp))/temp          
       dS(:,:,:,4)=(u_m(:,:,:,1)*u_h(:,:,:,4)-u_h(:,:,:,1)*u_m(:,:,:,4)) &
            *(1.0d0-exp(-ac*temp))/temp
       
       lambda=ac*(nde+de)
       kapper=3.0d0*(gm-1.0d0)*ac*(mu_p*nde+mu_n*de)
       
       B=-1.0d0/3.0d0*gm*kapper/((nde+de)*(kapper-lambda))* &
            (de*((nvx-vx)*vx+(nvy-vy)*vy+(nvz-vz)*nvz)+  &
            nde*((nvx-vx)*nvx+(nvy-vy)*nvy+(nvz-vz)*nvz))
       D=-gm/6.0d0*kapper*(de-nde)/((de+nde)*(kapper-2*lambda))* &
            ((nvx-vx)**2+(nvy-vy)**2+(nvz-vz)**2)
       dS(:,:,:,5)=-(3.0d0/gm)*ac*de*nde/kapper*( &
            +(exp(-kapper*dt_coll_i)-1.0d0)*(nte-te)  &
            -(B+D)*exp(-kapper*dt_coll_i) &
            + B*exp(-lambda*dt_coll_i)+D*exp(-2.0d0*lambda*dt_coll_i))/dt_coll_i

       U_h0(:,:,:,1:5)=U_h0(:,:,:,1:5)-dt_coll_i*ds(:,:,:,1:5)
       U_m0(:,:,:,1:5)=U_m0(:,:,:,1:5)+dt_coll_i*ds(:,:,:,1:5)
!       S_h(:,:,:,1:5)=S_h(:,:,:,1:5)-dS(:,:,:,1:5) 
!       S_m(:,:,:,1:5)=S_m(:,:,:,1:5)+dS(:,:,:,1:5) 
    else
       dS(:,:,:,2)=ac*(u_m(:,:,:,1)*u_h(:,:,:,2)-u_h(:,:,:,1)*u_m(:,:,:,2))
       dS(:,:,:,3)=ac*(u_m(:,:,:,1)*u_h(:,:,:,3)-u_h(:,:,:,1)*u_m(:,:,:,3))
       dS(:,:,:,4)=ac*(u_m(:,:,:,1)*u_h(:,:,:,4)-u_h(:,:,:,1)*u_m(:,:,:,4)) 
       dS(:,:,:,5)=ac*nde*de*(0.5d0*((nvx**2-vx**2)+(nvy**2-vy**2)+ &
            (nvz**2-vz**2)) + 3.0d0/gm/2.0d0*(nte-te))       

       S_h(:,:,:,1:5)=S_h(:,:,:,1:5)-dS(:,:,:,1:5) 
       S_m(:,:,:,1:5)=S_m(:,:,:,1:5)+dS(:,:,:,1:5)
    endif

    if(IR_type.ge.1) then
!print*,Gm_rec(1,1,1)*de(1,1,1),Gm_ion(1,1,1)*nde(1,1,1),Gm_rec(1,1,1)*de(1,1,1)-Gm_ion(1,1,1)*nde(1,1,1)
       ds(:,:,:,1)=Gm_rec*de-Gm_ion*nde
       ds(:,:,:,2)=Gm_rec*de*vx-Gm_ion*nde*nvx
       ds(:,:,:,3)=Gm_rec*de*vy-Gm_ion*nde*nvy
       ds(:,:,:,4)=Gm_rec*de*vz-Gm_ion*nde*nvz
	if(flag_IR_type .eq. 0) then !New formulation
	ds(:,:,:,5)=0.5d0*(Gm_rec*de*(vx*vx+vy*vy+vz*vz)- &
	    Gm_ion*nde*(nvx*nvx+nvy*nvy+nvz*nvz)) -&
	    Gm_ion*npr/(gm-1.d0) + 0.5d0*Gm_rec*pr/(gm-1.d0)
	S_h(:,:,:,1:5)=S_h(:,:,:,1:5)+ds(:,:,:,1:5)
	S_m(:,:,:,1:5)=S_m(:,:,:,1:5)-ds(:,:,:,1:5)
	ion_pot=0.0d0
        if (IR_type .eq. 4) then
            call irgetionpot(nde,te,ion_pot,heat_photon,cool_photon)
        else
		    if(mod(flag_col,2) .eq. 1) then
			    ion_pot=Gm_ion*nde*(13.6d0/gm/T0/8.6173e-5)
		    elseif(mod(flag_col,2) .eq. 0) then
			    !One eV per H atom in simulation units is 1/(gm k T_u), T_u = T/Te_p the
			    !temperature unit of the rates: IR_type 3, T = Te_p T0/tfac, tfac = (5/6) beta/(1+f_p),
			    !so beta/(2 (1+f_p) k T0) (the factor 1/(1+f_p) was missing); IR_type 1 and 2,
			    !T = Te_p T0, so 1/(gm k T0) (was beta/(2 k T0), gm beta/2 times too small)
			    if(IR_type .eq. 3) then
			        ion_pot=Gm_ion*nde*(13.6d0*beta/T0/2.d0/8.6173e-5/(1.d0+f_p))
			    else
			        ion_pot=Gm_ion*nde*(13.6d0/gm/T0/8.6173e-5)
			    endif
		    else
			    print*,'option not included!'
			    stop
		    endif
        endif
!print*,maxval(Gm_ion),maxval(ion_pot),maxval(abs(arb_heat))
!print*,maxval(abs(ion_pot)),maxval(abs(arb_heat)),maxval(abs(ion_pot-arb_heat))
	S_m(:,:,:,5)=S_m(:,:,:,5)-ion_pot+arb_heat
	if (flag_photo_heating .eq. 1) then
	    !print*,'Added photo heating',heat_photon(0,0,0)
	    S_m(:,:,:,5)=S_m(:,:,:,5)+heat_photon-cool_photon
	endif
!	print*,'New type'
	else if(flag_IR_type .eq. 1) then
	ds(:,:,:,5)=0.5d0*(Gm_rec*de*(vx*vx+vy*vy+vz*vz)- &
	    Gm_ion*nde*(nvx*nvx+nvy*nvy+nvz*nvz)) -&
	    Gm_ion*npr/(gm-1.d0) + 0.5d0*Gm_rec*pr/(gm-1.d0) !Khomenko
	S_h(:,:,:,1:5)=S_h(:,:,:,1:5)+ds(:,:,:,1:5)
	S_m(:,:,:,1:5)=S_m(:,:,:,1:5)-ds(:,:,:,1:5)

	else if(flag_IR_type .eq. 2) then
	ds(:,:,:,5)=0.5d0*(Gm_rec*de*(vx*vx+vy*vy+vz*vz)- &
	    Gm_ion*nde*(nvx*nvx+nvy*nvy+nvz*nvz)) -&
		    Gm_ion*npr/(gm-1.d0) + Gm_rec*pr/(gm-1.d0) !Singh
	S_h(:,:,:,1:5)=S_h(:,:,:,1:5)+ds(:,:,:,1:5)
	S_m(:,:,:,1:5)=S_m(:,:,:,1:5)-ds(:,:,:,1:5)
	endif
    !Radiative ionisation
    if (flag_rad .ge. 2) then
       ds(:,:,:,1)=Gm_rec_rad*de-Gm_ion_rad*nde
       ds(:,:,:,2)=Gm_rec_rad*de*vx-Gm_ion_rad*nde*nvx
       ds(:,:,:,3)=Gm_rec_rad*de*vy-Gm_ion_rad*nde*nvy
       ds(:,:,:,4)=Gm_rec_rad*de*vz-Gm_ion_rad*nde*nvz
	   ds(:,:,:,5)=0.5d0*(Gm_rec_rad*de*(vx*vx+vy*vy+vz*vz)- &
	        Gm_ion_rad*nde*(nvx*nvx+nvy*nvy+nvz*nvz)) -&
	        Gm_ion_rad*npr/(gm-1.d0) + 0.5d0*Gm_rec_rad*pr/(gm-1.d0)
	   S_h(:,:,:,1:5)=S_h(:,:,:,1:5)+ds(:,:,:,1:5)
	   S_m(:,:,:,1:5)=S_m(:,:,:,1:5)-ds(:,:,:,1:5)
    endif

    endif    

    return
  end subroutine source_PIP

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine set_LTE_saha(electron_T,electron_n,nstates)
  !Routine to set the LTE states from the saha boltzman equation for a reference electron temperature and number density
  double precision, intent(in)::electron_T,electron_n
  double precision, intent(out)::nstates(n_levels+1)
  double precision,parameter::kbhat=1.38064852,mehat=9.10938356,hhat=6.62607004
  double precision,parameter::kboltz=1.38064852e-23
  double precision::Eion(6)
  integer::i
    !Ionisation energies
    Eion=[13.598433d0,3.399608d0,1.510937d0,0.849902d0,0.543937d0,0.0d0] !in eV (NIST; was 13.6/n**2 rounded)
    Eion=Eion*1.602176634d-19 !Convert to joules (exact elementary charge; was 2.18e-18 J per 13.6 eV)
    nstates(n_levels+1)=electron_n
    do i=1,n_levels
        !n_p/n_i = (2 g_p/g_i)/n_e (2 pi m_e k T/h^2)^(3/2) exp(-E_i/kT), g_p=1, g_i=2 i^2.
        !(The weight g_i was taken as 2 for every level, which made levels i>=2 too small by i^2.)
        nstates(i)=(2.d0/electron_n/(2.d0*dble(i)**2)*(2.d0*pi*mehat*kbhat*electron_T/hhat/hhat*1.0e14)**(3.d0/2.d0)*&
                   exp(-Eion(i)/kboltz/electron_T))
    enddo
    nstates(1:n_levels)=electron_n/nstates(1:n_levels)
    nstates=nstates/electron_n
    nstates=nstates/sum(nstates(:))
  end subroutine set_LTE_saha


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine set_NLTE_equilibrium(electron_T,electron_n,nstates,dt,nsteps)
  double precision, intent(in)::electron_T,electron_n,dt
  integer,intent(in)::nsteps
  double precision, intent(inout)::nstates(n_levels+1)
  integer::i,ii,jj
  double precision::dneutv(n_levels+1)

  print*,nstates

  do i=1,nsteps
        !Get the collisional rates
        call get_col_ion_coeff(spread(spread(spread(electron_T,1,ix),2,jx),3,kx),&
		    spread(spread(spread(electron_n*nstates(n_levels+1),1,ix),2,jx),3,kx),Gm_ion,Gm_rec,.True.,1)
        Gm_rec_ref=1.d0!Gm_rec(1,1,1)
        if (flag_rad .ge. 2) then
            !Get the radiative rates assuming T_p=T_n
            call get_radrat_fixed(rad_temp,spread(spread(spread(electron_T,1,ix),2,jx),3,kx),&
                spread(spread(spread(electron_T,1,ix),2,jx),3,kx),&
                spread(spread(spread(electron_n,1,ix)*nstates(n_levels+1),2,jx),3,kx),&
                Gm_ion_rad,Gm_rec_rad,.True.,1)
        endif

        dneutv(:)=0.d0
        do ii=1,n_levels+1
            do jj=1,n_levels+1
                dneutv(ii)=dneutv(ii)+nstates(jj)*colrat(1,1,1,jj,ii)/Gm_rec_ref*t_ir - &
                			nstates(ii)*colrat(1,1,1,ii,jj)/Gm_rec_ref*t_ir
                if (flag_rad .ge. 2) then
                    dneutv(ii)=dneutv(ii)+nstates(jj)*radrat(1,1,1,jj,ii)/Gm_rec_ref*t_ir - &
                    			nstates(ii)*radrat(1,1,1,ii,jj)/Gm_rec_ref*t_ir
                endif
            enddo
        enddo

        nstates(1:n_levels+1)=nstates(1:n_levels+1)+dt*dneutv(1:n_levels+1) !(was 1:1:n_levels+1: only level 1)
        nexcite0=nstates
        print*,nstates
        !print*,gm_rec_ref
!stop
  enddo
  end subroutine set_NLTE_equilibrium
end module PIP_rot
