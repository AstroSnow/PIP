program main
  !====================================================================
  ! This is the main program for the PIP2 code. (2014/07/08)
  ! Author A.Hillier
  ! First version - 2013/04/23
  ! Second version - 2013/05/29 AH - Main changes to put the do loop on the top level
  ! Third version -2013/06/04 NN bug fix
  ! Fourth version - 2013/06/28 AH Changed dinmension switch to inside solver routines
  ! Fifth version - 2013/07/10 Moved scheme switch into solver routines
  ! PIP2-----------------------
  ! First version - 2014/07/08 NN
  !====================================================================
  !  use globalvar,only:U_h,U_m,nt,time,dt,flag_stop,tend,nmax
  use globalvar,only:U_h,U_m,nt,time,dt,flag_stop,tend,nmax,nout,my_rank, flag_IR,flag_PIP,&
	esav,emsavtime,U_m_backup,U_h_backup
  use initial_rot,only:prologue
  use io_rot,only:output,stop_sim,epilogue
  use solver_rot,only:run_solver
  use scheme_rot,only:cfl
  use pip_rot,only:set_IR
  use globalvar,only:flag_nei,nei_order,nei_merge,dt_init,dt_growth
  use boundary_rot,only:PIPbnd
  use nei_rot,only:nei_update,nei_complete,nei_dt_pending
  use ts_rot,only:ts_write
  implicit none
  double precision::dtnew,dtmod,dt_nei1
  dtmod=1.d0
  !----------------------------------------------------------------------|
  ! initial setting
  !----------------------------------------------------------------------|
  call prologue
  call ts_write(U_m)          !time series (ts_dt > 0): the initial state
  !----------------------------------------------------------------------|
  ! Time intergration
  !----------------------------------------------------------------------|
  do while(time .lt. tend)
    if((flag_IR.ge.1) .and. (flag_pip.ge.1)) then
       call set_IR(U_h,U_m)       
    endif
     ! calculate cfl condition  -----------------------------------------
     call cfl(U_h,U_m,dt)
     dt=dt*dtmod
     !optional ramp of the first steps (dt_init > 0): dt <= dt_init*dt_growth**nt
     if(dt_init.gt.0.d0) dt=min(dt,dt_init*dt_growth**min(nt,2000))
     !Back up the array
     U_m_backup=U_m
     U_h_backup=U_h  
     ! Time intergration  -----------------------------------------------
     !NEI level populations, operator split. nei_order=2: Strang splitting,
     !dt/2 before and after the MHD step (the second part completes dt, which
     !the solver may change, e.g. super time stepping); with nei_merge=1 the
     !second half is merged with the next step's first half (nei_dt_pending,
     !completed before every output, see output/nei_complete).
     !nei_order=1: after the MHD step.
     dt_nei1=0.d0
     if(flag_nei.ge.1 .and. nei_order.ge.2) then
        dt_nei1=0.5d0*dt
        call nei_update(U_m,nei_dt_pending+dt_nei1)
        nei_dt_pending=0.d0
        call PIPbnd(U_h,U_m,0)
     endif
     call run_solver(U_h,U_m)
     if(flag_nei.ge.1) then
        if(nei_order.ge.2 .and. nei_merge.ge.1) then
           nei_dt_pending=dt-dt_nei1
        else
           call nei_update(U_m,dt-dt_nei1)
        endif
     endif
     !Check change in dt
     if((flag_IR.ge.1) .and. (flag_pip.ge.1)) then
       call set_IR(U_h,U_m)       
     endif
     call cfl(U_h,U_m,dtnew)
     !print*,maxval(U_m(:,:,:,2)),maxval(U_m_backup(:,:,:,2))
     !print*,dt,dtnew
     !if (dtnew .lt. dt/10.d0) then
     !	dtmod=0.1d0*dtmod
     !   if (my_rank .eq. 0) print *, 'Reducing dt by ',dtmod,time
     !   U_m=U_m_backup
     !   U_h=U_h_backup
     !else 
		 ! Output of simulation data  ---------------------------------------
		 if (dt.ne.dt) print *, my_rank,dt
		 time=time+dt !! NB: dt can be modified by STS routines
		 call ts_write(U_m)   !time series (ts_dt > 0)
		 call output(0)
		 dtmod=1.d0
	     ! Error check  -----------------------------------------------------
		 call stop_sim
		 if (flag_stop .eq.1) then
		    call output(1)
		    exit
		 endif
	 !endif
  enddo
  !----------------------------------------------------------------------|
  ! End of simulation
  !----------------------------------------------------------------------|
  if(flag_nei.ge.1) call nei_complete(U_h,U_m)
  print *, my_rank, tend,time
  call epilogue  
end program main
