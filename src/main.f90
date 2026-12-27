!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    copyright@ An-Kang Gao
!    The main program, 3D Lattice Boltzmann Method
!    flow past a flexible plate (uniform flow past a flag or flapping plate, and so on)
!    flexible Plates or shells move in fluid.
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

PROGRAM main
    USE omp_lib
    USE ConstParams
    USE FlowCondition
    USE SolidBody
    USE FluidDomain
    USE LBMBlockComm
    USE ParallelDomain, only: start_parallel, finish_parallel, is_root
    implicit none
    character(LEN=40):: parameterFile='inFlow.dat',checkFile='check.dat'
    integer:: step=0,start_ave,saved_start_ave=0
    logical:: continued_any=.false.,continued_exact=.false.,restored_tau=.false.,restored_ave=.false.
    real(8):: dt_fluid
    real(8):: time=0.0d0,start_time=0.0d0,g(3)=[0,0,0]
    real(8):: time_collision,time_streaming,time_IBM,time_FEM,time_begine1,time_begine2,time_end1,time_end2
    !==================================================================================================
    ! Read all parameters from input file
    call start_parallel()
    call get_now_time(time_begine1) ! begine time for the preparation before computing
    call read_flow_conditions(parameterFile)
    call read_solid_files(parameterFile)
    call read_fuild_blocks(parameterFile)
    call read_probe_params(parameterFile)
    call bluid_block_tree()
    call check_blocks_params(blockTreeRoot)
    !==================================================================================================
    ! Set parallel compute cores
    call omp_set_num_threads(flow%npsize)
    !==================================================================================================
    ! Allocate the memory for simulation
    call allocate_solid_memory(flow%Asfac,flow%Lchod,flow%Lspan,flow%AR,flow%LrefType,flow%Lref)
    !==================================================================================================
    ! Calculate all the reference values
    call calculate_reference_params(flow)
    call set_solidbody_parameters(flow%denIn,flow%uvwIn,LBMblks(blockTreeRoot)%BndConds,&
        flow%Aref,flow%Eref,flow%Fref,flow%Lref,flow%Pref,flow%Tref,flow%Uref,flow%ntolLBM,flow%dtolLBM)
    !==================================================================================================
    ! Initialization before simulation
    call initialise_solid_bodies(0.d0, g)
    call FindCarrierFluidBlock()
    call distribute_fluid_blocks()
    call allocate_fuild_memory_blocks(flow%npsize)
    call initialise_fuild_blocks(time)
    !==================================================================================================
    ! Check blocks number and check the tau of each block
    if (is_root) then
        call write_parameter_check_file(checkFile)
        call Write_solid_Check(checkFile)
    endif
    !==================================================================================================
    ! Determine whether to continue calculating and write output informantion titles
    call check_is_continue(step,start_time,flow%isConCmpt, &
                           continued_any=continued_any,continued_exact=continued_exact, &
                           restored_tau=restored_tau,restored_ave=restored_ave, &
                           saved_start_ave=saved_start_ave) ! read dimensionless time in continue file as the computing start time
    dt_fluid = LBMblks(blockTreeRoot)%dh     !time step of the fluid
    if (flow%isConCmpt == 1 .and. continued_any) then
        time = start_time * flow%Tref        !calculate the computing start time
    else
        start_time = 0.0d0
        step = 0
        time = 0.0d0
    endif
    LBMblks(:)%blktime = time
    if (flow%timeWriteBegin >= start_time) then
        start_ave = step + nint((flow%timeWriteBegin - start_time) * flow%Tref / dt_fluid)  !the first step for fluid averaging
    elseif (flow%isConCmpt == 1 .and. restored_ave) then
        start_ave = saved_start_ave
    elseif (flow%isConCmpt == 1 .and. continued_any) then
        start_ave = step + 1
    else
        start_ave = step
    endif
    if (is_root) then
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(flow%isConCmpt)
    endif
    !==================================================================================================
    ! Update the volume forces and calculate the macro quantities
    call update_volume_force_blocks()
    if (.not. continued_exact) then
        call tree_set_boundary_conditions_block(blockTreeRoot)
    endif
    call calculate_macro_quantities_blocks()
    if (continued_any .and. (.not. restored_tau)) then
        call reconstruct_les_tau_blocks()
    endif
    !==================================================================================================
    if (is_root) then
        write(*,*)'the start step for fluid averaging(if used):', start_ave
        write(*,'(A)') '========================================================='
        flush(6)
    endif
    !==================================================================================================
    ! Write the initial fluid and solid data
    call write_flow_blocks(time)
    if (is_root) then
        call write_solid_field(time)
        call Write_solid_v_bodies(time)
        if (flow%isConCmpt == 0) call write_magnetic_dipoles(step, time, flow%timeBodyDelta, force=.true.)
    endif
    call get_now_time(time_end1)             !end time for the preparation before computing
    if (is_root) then
        write(*,*)'Time for preparation before computing:', (time_end1 - time_begine1)
        write(*,'(A)') '========================================================='
        write(*,*) 'Time loop beginning'
    endif
    do while(time/flow%Tref < flow%timeSimTotal)
        call get_now_time(time_begine1)
        time = time + dt_fluid
        step = step + 1
        LBMblks(:)%blktime = time
        if (is_root) then
            write(*,'(A)') '========================================================='
            write(*,'(A,I8,A,F14.8)')' Steps:',step,'  Time/Tref:',time/flow%Tref
            write(*,'(A)')' --------------------- fluid solver ---------------------'
        endif
        ! LBM solver
        time_collision = 0.d0
        time_streaming = 0.d0
        time_IBM       = 0.d0
        time_FEM       = 0.d0
        call tree_collision_streaming_IBM_FEM(blockTreeRoot,time_collision,time_streaming,time_IBM,time_FEM)
        call calculate_macro_quantities_blocks()
        call calculate_turbulent_statistic_blocks(step,start_ave)
        if (is_root) then
            write(*,*)'Time for collision step:', time_collision
            write(*,*)'Time for streaming step:', time_streaming
            write(*,*)'Time for       IBM step:', time_IBM
            write(*,'(A)')' --------------------- solid solver ---------------------'
            write(*,*)'Time for     solid step:', time_FEM
            write(*,'(A)')' ---------------------- write info ----------------------'
        endif
        call get_now_time(time_begine2)
        ! write data for continue computing
        if(DABS(time/flow%Tref-flow%timeContiDelta*dble(NINT(time/flow%Tref/flow%timeContiDelta))) <= 0.5d0*dt_fluid/flow%Tref)then
            call write_continue_blocks(step,time / flow%Tref,start_ave)   ! output dimensionless time
        endif
        ! write fluid and soild data
        if((time/flow%Tref - flow%timeWriteBegin) >= -0.5d0*dt_fluid/flow%Tref .and. (time/flow%Tref - flow%timeWriteEnd) <= 0.5d0*dt_fluid/flow%Tref) then
            if(DABS(time/flow%Tref-flow%timeBodyDelta*dble(NINT(time/flow%Tref/flow%timeBodyDelta))) <= 0.5d0*dt_fluid/flow%Tref)then
                if (is_root) then
                    call write_solid_field(time)
                    call Write_solid_v_bodies(time)
                    call write_magnetic_dipoles(step, time, flow%timeBodyDelta)
                endif
            endif
            if(DABS(time/flow%Tref-flow%timeFlowDelta*dble(NINT(time/flow%Tref/flow%timeFlowDelta))) <= 0.5d0*dt_fluid/flow%Tref)then
                call write_flow_blocks(time)
            endif
        endif
        ! write processing informations
        if(DABS(time/flow%Tref-flow%timeInfoDelta*dble(NINT(time/flow%Tref/flow%timeInfoDelta))) <= 0.5d0*dt_fluid/flow%Tref)then
            call write_fluid_flux(blockTreeRoot, time)
            if (flow%inWhichBlock >= 1 .and. flow%inWhichBlock <= m_nblocks) then
                call write_fluid_probes(flow%inWhichBlock, time)
            else
                if (is_root) write(*,'(A,I0,A,I0,A)') 'Warning: invalid flow%inWhichBlock = ', flow%inWhichBlock, '; it must be in [1, ', m_nblocks, '].'
            endif
            if (is_root) call write_solid_Information(time,flow%solidProbingNum,flow%solidProbingNode)
        endif
        call get_now_time(time_end2)
        if (is_root) then
            write(*,*)'Time for   writing step:', (time_end2 - time_begine2)
            write(*,'(A)')' ----------------------- one step -----------------------'
        endif
        call get_now_time(time_end1)
        if (is_root) write(*,*)'Time for       one step:', (time_end1 - time_begine1)
    enddo
    ! write validation informations
    if (is_root) write(*,'(A)') '========================================================='
    call computeFieldStat_blocks()
    call finish_parallel()
END PROGRAM main
