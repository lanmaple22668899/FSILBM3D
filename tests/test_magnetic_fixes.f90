program test_magnetic_fixes
    use ConstParams, only: Pi, BCSymmetric, BCstationary_Wall
    use FlowCondition, only: flow, read_flow_conditions
    use SolidBody, only: VBodies, read_solid_files, allocate_solid_memory, set_solidbody_parameters, &
        initialise_solid_bodies, calculate_reference_params, Write_solid_Check
    use FluidDomain, only: LBMblks, read_fuild_blocks, allocate_fuild_memory_blocks, &
        initialise_fuild_blocks, FindCarrierFluidBlock
    use LBMBlockComm, only: blockTreeRoot, bluid_block_tree, tree_collision_streaming_IBM_FEM
    implicit none

    character(len=32) :: mode
    integer :: ios

    call get_command_argument(1, mode, status=ios)
    if (ios /= 0 .or. len_trim(mode) == 0) then
        error stop 'Usage: test_magnetic_fixes <array|check|shorthand|blktime>'
    endif

    select case (trim(mode))
    case ('array')
        call test_array_coords_and_phase()
    case ('check')
        call test_check_global_moment()
    case ('shorthand')
        call test_shorthand_input()
    case ('blktime')
        call test_nested_blktime()
    case default
        error stop 'Unknown test mode; expected array, check, shorthand, or blktime'
    end select

contains

    subroutine write_chain_mesh(path, n_el, length)
        character(len=*), intent(in) :: path
        integer, intent(in) :: n_el
        real(8), intent(in) :: length
        integer :: u, i, n_nd
        real(8) :: z

        n_nd = n_el + 1
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Frame3D'
        write(u,'(I0,1X,I0,1X,I0)') n_nd, n_el, 1
        write(u,'(A)') 'POINT'
        write(u,'(I0,A)') n_nd, ' X Y Z Lspan Rspan dirX dirY dirZ'
        do i = 1, n_nd
            z = length * dble(i - 1) / dble(n_el)
            write(u,'(I0,A,F12.6,A)') i, ' 0 0 ', z, ' 0 1 1 0 0'
        enddo
        write(u,'(A)') 'ELEMENT'
        write(u,'(I0,A)') n_el, ' I J K TYPE MAT LEN'
        do i = 1, n_el
            write(u,'(I0,1X,I0,1X,I0,1X,I0,A)') i, i, i + 1, i + 1, ' 2 1 1'
        enddo
        write(u,'(A)') 'BOUNDARY'
        write(u,'(A)') '1 NODE_6DOF'
        write(u,'(A)') '1 1 1 1 1 1 1'
        write(u,'(A)') 'MATERIAL'
        write(u,'(A)') '1 E G A RHO GAMMA JT IY IZ'
        write(u,'(A)') '1 8 3.076923076923077 0.7853981633974483 1.2 0 0.09817477042468103 0.04908738521234052 0.04908738521234052'
        write(u,'(A)') 'END'
        close(u)
    end subroutine write_chain_mesh

    subroutine write_test_inflow(path, mesh_path, nfish, nx, ny, nz, mag_line1, mag_line5, use_nested)
        character(len=*), intent(in) :: path, mesh_path, mag_line1, mag_line5
        integer, intent(in) :: nfish, nx, ny, nz
        logical, intent(in) :: use_nested
        integer :: u

        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Parallel'
        write(u,'(A)') '1'
        write(u,'(A)') 'EndParallel'
        write(u,'(A)') 'FlowCondition'
        write(u,'(A)') '0 1'
        write(u,'(A)') '0.004 1'
        write(u,'(A)') '2 3'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '20 1'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '1 10'
        write(u,'(A)') '1 500'
        write(u,'(A)') '5 0.02'
        write(u,'(A)') '12 1e-3'
        write(u,'(A)') '1'
        write(u,'(A)') 'ENDFlowCondition'
        write(u,'(A)') 'FluidBlocks'
        if (use_nested) then
            write(u,'(A)') '3'
            write(u,'(A)') '1 1 0 0'
            write(u,'(A)') '25 25 25'
            write(u,'(A)') '1 -12 -12 0'
            write(u,'(A)') '101 103 302 302 201 302'
            write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
            write(u,'(A)') '='
            write(u,'(A)') '2 1 0 0'
            write(u,'(A)') '25 25 33'
            write(u,'(A)') '0.5 -6 -6 0'
            write(u,'(A)') '0 0 0 0 201 0'
            write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
            write(u,'(A)') '='
            write(u,'(A)') '3 1 0 0'
            write(u,'(A)') '17 17 49'
            write(u,'(A)') '0.25 -2 -2 0'
            write(u,'(A)') '0 0 0 0 201 0'
            write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
        else
            write(u,'(A)') '1'
            write(u,'(A)') '1 1 0 0'
            write(u,'(A)') '17 17 49'
            write(u,'(A)') '0.25 -2 -2 0'
            write(u,'(A)') '101 103 302 302 201 302'
            write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
        endif
        write(u,'(A)') 'ENDFluidBlocks'
        write(u,'(A)') 'SolidBody'
        write(u,'(A)') '0.03'
        write(u,'(I0,A)') nfish, ' 1'
        write(u,'(I0,1X,I0,1X,I0,1X,I0)') nfish, nx, ny, nz
        write(u,'(A)') trim(mesh_path)
        write(u,'(A)') '3 2 16 2'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1.2 0.3'
        write(u,'(A)') '20000 0.1'
        write(u,'(A)') '0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') 'ENDSolidBody'
        write(u,'(A)') 'MagneticDipole'
        write(u,'(A)') trim(mag_line1)
        write(u,'(A)') '0 0 0.8660254'
        write(u,'(A)') '0.5 0 0'
        write(u,'(A)') '0 0.5 0'
        write(u,'(A)') trim(mag_line5)
        write(u,'(A)') 'ENDMagneticDipole'
        close(u)
    end subroutine write_test_inflow

    subroutine delete_file(path)
        character(len=*), intent(in) :: path
        integer :: u, ios
        logical :: ex
        inquire(file=path, exist=ex)
        if (ex) then
            open(newunit=u, file=path, status='old', iostat=ios)
            if (ios == 0) close(u, status='delete')
        endif
    end subroutine delete_file

    subroutine test_array_coords_and_phase()
        character(len=*), parameter :: inflow = 'tmp_mag_array_inFlow.dat'
        character(len=*), parameter :: mesh = 'tmp_mag_array_cilia.dat'
        integer :: ix, iy, iz, idx
        real(8) :: exp_xyz(3), exp_phase

        call write_chain_mesh(mesh, 4, 10.d0)
        call write_test_inflow(inflow, mesh, 8, 2, 2, 2, '100 1 0 0', '0.002 5 10 20 30', .false.)
        call read_solid_files(inflow)

        idx = 0
        do iz = 0, 1
            do iy = 0, 1
                do ix = 0, 1
                    idx = idx + 1
                    exp_xyz = [dble(ix), dble(iy), dble(iz)]
                    exp_phase = 5.d0 + 10.d0 * exp_xyz(1) + 20.d0 * exp_xyz(2) + 30.d0 * exp_xyz(3)
                    if (maxval(abs(VBodies(idx)%rbm%XYZo - exp_xyz)) > 1.d-12) &
                        error stop '3D array XYZo mismatch'
                    if (abs(VBodies(idx)%rbm%mag_phase_deg - exp_phase) > 1.d-12) &
                        error stop '3D array magnetic phase gradient mismatch'
                enddo
            enddo
        enddo

        call delete_file(inflow)
        call delete_file(mesh)
        write(*,'(A)') 'Magnetic fix test [array] passed: 2x2x2 coordinates and phase gradient exact'
    end subroutine test_array_coords_and_phase

    subroutine test_check_global_moment()
        character(len=*), parameter :: inflow = 'tmp_mag_check_inFlow.dat'
        character(len=*), parameter :: mesh = 'tmp_mag_check_cilia.dat'
        character(len=40), parameter :: chk = 'tmp_mag_check.dat'
        integer, parameter :: bcs(6) = [BCSymmetric, BCSymmetric, BCSymmetric, BCSymmetric, BCstationary_Wall, BCSymmetric]
        real(8) :: area, chord, span, ar, m_free(3), m_all(3), exp_all, exp_free, mag_stress, sec_area, dl
        character(len=256) :: line
        integer :: u, ios, eqpos
        logical :: found_free, found_all

        call write_chain_mesh(mesh, 160, 10.d0)
        call write_test_inflow(inflow, mesh, 1, 1, 1, 1, '100 1 0 0', '0.002 0 0 0 0', .false.)
        call read_solid_files(inflow)
        call allocate_solid_memory(area, chord, span, ar, 1, 10.d0)
        call set_solidbody_parameters(1.d0, [0.d0, 0.d0, 0.d0], bcs, 1.d0, 1.d0, 1.d0, 10.d0, 1.d0, 500.d0, 0.02d0, 12, 1.d-3)
        call initialise_solid_bodies(0.d0, [0.d0, 0.d0, 0.d0])

        call delete_file(chk)
        call Write_solid_Check(chk)

        found_free = .false.
        found_all = .false.
        m_free = 0.d0
        m_all = 0.d0
        open(newunit=u, file=chk, status='old', action='read')
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            if (index(line, 'Magnetic init global m*Bref (free) =') > 0) then
                eqpos = index(line, '=')
                read(line(eqpos+1:), *) m_free(1:3)
                found_free = .true.
            elseif (index(line, 'Magnetic init global m*Bref (all)  =') > 0) then
                eqpos = index(line, '=')
                read(line(eqpos+1:), *) m_all(1:3)
                found_all = .true.
            endif
        enddo
        close(u)

        if (.not. (found_free .and. found_all)) &
            error stop 'Missing global magnetic moment lines in check.dat'

        mag_stress = 100.d0 * 1.d0 * (0.02d0**2)
        sec_area = Pi * (1.d0**2) / 4.d0
        dl = 10.d0 / 160.d0
        exp_all = mag_stress * sec_area * 10.d0
        exp_free = mag_stress * sec_area * (10.d0 - 0.5d0 * dl)

        if (maxval(abs(m_free(1:2))) > 1.d-12 .or. abs(m_free(3) - exp_free) > 1.d-6) &
            error stop 'Incorrect free global magnetic moment in check.dat'
        if (maxval(abs(m_all(1:2))) > 1.d-12 .or. abs(m_all(3) - exp_all) > 1.d-6) &
            error stop 'Incorrect total global magnetic moment in check.dat'

        call delete_file(inflow)
        call delete_file(mesh)
        call delete_file(chk)
        write(*,'(A,2ES14.6)') 'Magnetic fix test [check] passed: global +Z free/all =', m_free(3), m_all(3)
    end subroutine test_check_global_moment

    subroutine test_shorthand_input()
        character(len=*), parameter :: inflow = 'tmp_mag_short_inFlow.dat'
        character(len=*), parameter :: mesh = 'tmp_mag_short_cilia.dat'

        call write_chain_mesh(mesh, 4, 10.d0)
        call write_test_inflow(inflow, mesh, 1, 1, 1, 1, '100 ! only magR', '0.002 15 ! freq and phase only', .false.)
        call read_solid_files(inflow)

        if (abs(VBodies(1)%rbm%magR - 100.d0) > 1.d-12) error stop 'Shorthand magR mismatch'
        if (maxval(abs(VBodies(1)%rbm%mag_dir - [1.d0, 0.d0, 0.d0])) > 1.d-12) &
            error stop 'Shorthand default mag_dir mismatch'
        if (abs(VBodies(1)%rbm%mag_freq - 0.002d0) > 1.d-12) error stop 'Shorthand mag_freq mismatch'
        if (abs(VBodies(1)%rbm%mag_phase_deg - 15.d0) > 1.d-12) error stop 'Shorthand mag_phase_deg mismatch'

        call delete_file(inflow)
        call delete_file(mesh)
        write(*,'(A)') 'Magnetic fix test [shorthand] passed: 1-arg line 1 and 2-arg line 5 accepted'
    end subroutine test_shorthand_input

    subroutine test_nested_blktime()
        character(len=40), parameter :: inflow = 'tmp_mag_blktime_inFlow.dat'
        character(len=*), parameter :: mesh = 'tmp_mag_blktime_cilia.dat'
        real(8) :: tc, ts, ti, tf
        real(8), parameter :: g(3) = 0.d0

        call write_chain_mesh(mesh, 10, 10.d0)
        call write_test_inflow(inflow, mesh, 1, 1, 1, 1, '100 1 0 0', '0.002 0 0 0 0', .true.)
        call read_flow_conditions(inflow)
        call read_solid_files(inflow)
        call read_fuild_blocks(inflow)
        call bluid_block_tree()
        call allocate_solid_memory(flow%Asfac, flow%Lchod, flow%Lspan, flow%AR, flow%LrefType, flow%Lref)
        call allocate_fuild_memory_blocks(1)
        call calculate_reference_params(flow)
        call set_solidbody_parameters(flow%denIn, flow%uvwIn, LBMblks(blockTreeRoot)%BndConds, &
            flow%Aref, flow%Eref, flow%Fref, flow%Lref, flow%Pref, flow%Tref, flow%Uref, flow%ntolLBM, flow%dtolLBM)
        call initialise_solid_bodies(0.d0, g)
        call FindCarrierFluidBlock()
        call initialise_fuild_blocks(0.d0)

        tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
        LBMblks(:)%blktime = 1.d0
        call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
        if (abs(LBMblks(2)%blktime - 1.d0) > 1.d-12 .or. abs(LBMblks(3)%blktime - 1.d0) > 1.d-12) then
            write(*,*) 'Step 1 blktime:', LBMblks(1)%blktime, LBMblks(2)%blktime, LBMblks(3)%blktime
            error stop 'Nested blktime mismatch after root step 1'
        endif

        LBMblks(:)%blktime = 2.d0
        call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
        if (abs(LBMblks(2)%blktime - 2.d0) > 1.d-12 .or. abs(LBMblks(3)%blktime - 2.d0) > 1.d-12) then
            write(*,*) 'Step 2 blktime:', LBMblks(1)%blktime, LBMblks(2)%blktime, LBMblks(3)%blktime
            error stop 'Nested blktime mismatch after root step 2'
        endif

        call delete_file(inflow)
        call delete_file(mesh)
        write(*,'(A)') 'Magnetic fix test [blktime] passed: 3-level nested blktime ends at 1.0 and 2.0'
    end subroutine test_nested_blktime

end program test_magnetic_fixes
