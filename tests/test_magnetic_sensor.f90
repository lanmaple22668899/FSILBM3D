program test_magnetic_sensor
    use ConstParams, only: Pi
    use VFIFEBeam, only: CircularBeam, concentric_ring_weights, vector_length, cross_product, evaluate_rod_sensor_field
    use FlowCondition, only: flow, read_flow_conditions, write_information_titles
    use FluidDomain, only: LBMblks, read_fuild_blocks, allocate_fuild_memory_blocks, initialise_fuild_blocks, FindCarrierFluidBlock
    use LBMBlockComm, only: bluid_block_tree, blockTreeRoot, tree_collision_streaming_IBM_FEM
    use SolidBody, only: VBodies, m_nGroup, read_solid_files, allocate_solid_memory, calculate_reference_params, &
                         set_solidbody_parameters, initialise_solid_bodies, write_magnetic_sensor_titles, &
                         write_magnetic_sensors
    implicit none

    character(len=32) :: mode_arg
    integer :: arg_len, arg_stat

    call get_command_argument(1, mode_arg, length=arg_len, status=arg_stat)
    if (arg_stat == 0 .and. arg_len > 0) then
        select case (trim(mode_arg))
        case ('unit')
            call test_analytical_and_modes()
            call test_covariance_and_reversal()
        case ('fsi_off')
            call run_fsi_case(0, 'snap_off.dat')
        case ('fsi_m1')
            call run_fsi_case(1, 'snap_m1.dat')
        case ('fsi_m2')
            call run_fsi_case(2, 'snap_m2.dat')
        case ('compare')
            call compare_fsi_snapshots()
        case default
            error stop 'Unknown test_magnetic_sensor subcommand'
        end select
    else
        call test_analytical_and_modes()
        call test_covariance_and_reversal()
    endif
    if (arg_stat /= 0 .or. arg_len == 0) mode_arg = 'unit'
    write(*,'(A)') 'Magnetic sensor test passed: ' // trim(mode_arg)

contains

    subroutine test_analytical_and_modes()
        integer, parameter :: nel = 160, n = nel + 1
        real(8), parameter :: length = 10.d0, diam = 1.d0, radius = 0.5d0
        real(8), parameter :: young = 8.d0, shear = young / 2.6d0, rho = 1.2d0
        type(CircularBeam) :: beam
        real(8) :: ref(n,3), frame(3,3,n), inertia(n,6), eye3(3,3)
        real(8) :: b_pt(3), b_r8(3), b_r16(3), b_far_pt(3), b_far_r8(3), b_ref, err_r8, err_r16, err_far
        real(8) :: b_manual, gap, z_i, dz_i, m_i, r_abs, w8(8)
        integer :: i

        eye3 = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, young, shear, rho, frame, inertia)

        ! Verify ring weights sum strictly to 1 and match the 8-ring table (9,16,24,32,40,48,56,31)/256
        call concentric_ring_weights(8, w8)
        if (abs(sum(w8) - 1.d0) > 1.d-15) error stop '8-ring weights do not sum to 1'
        if (maxval(abs(w8 - [9.d0,16.d0,24.d0,32.d0,40.d0,48.d0,56.d0,31.d0] / 256.d0)) > 1.d-15) &
            error stop '8-ring weights mismatch table'

        ! Gap d/D = 0.25 (on-axis below root): mode 2 (8x256) vs analytical cylinder formula
        gap = 0.25d0
        b_ref = 0.5d0 * ((length + gap) / sqrt((length + gap)**2 + radius**2) - gap / sqrt(gap**2 + radius**2))
        call evaluate_rod_sensor_field(beam, ref, frame, 1.d0, [1.d0,0.d0,0.d0], 2, 8, 256, &
            [0.d0,0.d0,-gap], eye3, b_r8)
        err_r8 = 100.d0 * abs(b_r8(3) / b_ref - 1.d0)
        if (abs(b_r8(1)) > 1.d-12 .or. abs(b_r8(2)) > 1.d-12 .or. err_r8 > 0.35d0) then
            write(*,*) 'gap=0.25 mode 2 (8x256) B=', b_r8, 'ref=', b_ref, 'err%=', err_r8
            error stop 'Mode 2 (8x256) failed gap=0.25 benchmark'
        endif

        ! Verify mode 1 (point) equals exact 161-node lumped centerline dipole sum
        call evaluate_rod_sensor_field(beam, ref, frame, 1.d0, [1.d0,0.d0,0.d0], 1, 8, 256, &
            [0.d0,0.d0,-gap], eye3, b_pt)
        b_manual = 0.d0
        do i = 1, n
            dz_i = length / dble(nel)
            if (i == 1 .or. i == n) dz_i = 0.5d0 * dz_i
            m_i = (Pi * radius**2) * dz_i
            z_i = gap + ref(i,3)
            b_manual = b_manual + m_i / (2.d0 * Pi * z_i**3)
        enddo
        if (abs(b_pt(3) - b_manual) > 1.d-12 .or. maxval(abs(b_pt(1:2))) > 1.d-14) &
            error stop 'Mode 1 point dipole sum mismatch'
        if (abs(b_pt(3) / b_ref - 1.d0) < 0.1d0) &
            error stop 'Expected mode 1 near-field error to exceed mode 2 at gap=0.25'

        ! Gap d/D = 0.10: mode 2 (16x256) error < 0.40%
        gap = 0.10d0
        b_ref = 0.5d0 * ((length + gap) / sqrt((length + gap)**2 + radius**2) - gap / sqrt(gap**2 + radius**2))
        call evaluate_rod_sensor_field(beam, ref, frame, 1.d0, [1.d0,0.d0,0.d0], 2, 16, 256, &
            [0.d0,0.d0,-gap], eye3, b_r16)
        err_r16 = 100.d0 * abs(b_r16(3) / b_ref - 1.d0)
        if (err_r16 > 0.40d0) then
            write(*,*) 'gap=0.10 mode 2 (16x256) B=', b_r16, 'ref=', b_ref, 'err%=', err_r16
            error stop 'Mode 2 (16x256) failed gap=0.10 benchmark'
        endif

        ! Far field d/D = 10.0: mode 1 and mode 2 agree with analytical formula (< 0.25%)
        gap = 10.0d0
        b_ref = 0.5d0 * ((length + gap) / sqrt((length + gap)**2 + radius**2) - gap / sqrt(gap**2 + radius**2))
        call evaluate_rod_sensor_field(beam, ref, frame, 1.d0, [1.d0,0.d0,0.d0], 1, 8, 256, &
            [0.d0,0.d0,-gap], eye3, b_far_pt)
        call evaluate_rod_sensor_field(beam, ref, frame, 1.d0, [1.d0,0.d0,0.d0], 2, 8, 256, &
            [0.d0,0.d0,-gap], eye3, b_far_r8)
        err_far = 100.d0 * abs(b_far_pt(3) / b_far_r8(3) - 1.d0)
        if (err_far > 0.25d0 .or. 100.d0 * abs(b_far_pt(3) / b_ref - 1.d0) > 0.25d0) then
            write(*,*) 'far field pt=', b_far_pt(3), 'r8=', b_far_r8(3), 'ref=', b_ref
            error stop 'Far-field agreement between mode 1, mode 2, and analytical failed'
        endif

        r_abs = b_pt(3) / b_ref
        write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') 'Sensor test [benchmark] passed: r8(0.25)=', &
            err_r8, '%, r16(0.10)=', err_r16, '%, far(10.0)=', err_far, '%, r8(10.0)=', &
            100.d0 * abs(b_far_r8(3) / b_ref - 1.d0)
    end subroutine test_analytical_and_modes

    subroutine test_covariance_and_reversal()
        integer, parameter :: nel = 24, n = nel + 1
        real(8), parameter :: length = 10.d0, diam = 1.d0
        type(CircularBeam) :: beam
        real(8) :: ref(n,3), pos(n,3), pos_rot(n,3), frame(3,3,n), frame_rot(3,3,n), inertia(n,6)
        real(8) :: rot(3,3), shift(3), sens(3), sens_rot(3), axes(3,3), axes_rot(3,3)
        real(8) :: b1(3), b2(3), b1_neg(3), b2_neg(3), phi, axis(3), s, c, t, kx(3,3)
        integer :: i, mode

        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame, inertia)

        ! Create a curved + twisted configuration
        do i = 1, n
            s = dble(i - 1) / dble(nel)
            phi = 0.55d0 * s
            pos(i,:) = [1.2d0 * s**2, 0.4d0 * s**3, length * s - 0.15d0 * s**2]
            axis = [0.d0, 0.d0, 1.d0]
            c = cos(phi); t = 1.d0 - c
            rot = reshape([c,sin(phi),0.d0, -sin(phi),c,0.d0, 0.d0,0.d0,1.d0], [3,3])
            frame(:,:,i) = matmul(rot, frame(:,:,i))
        enddo

        ! Arbitrary 3D rigid rotation (Rodrigues) + translation
        axis = [0.3d0, -0.6d0, 0.7416198487095663d0]
        axis = axis / vector_length(axis)
        phi = 1.13d0
        kx = reshape([0.d0,axis(3),-axis(2), -axis(3),0.d0,axis(1), axis(2),-axis(1),0.d0], [3,3])
        rot = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3]) + &
              sin(phi) * kx + (1.d0 - cos(phi)) * matmul(kx, kx)
        shift = [3.5d0, -2.1d0, 4.7d0]
        sens = [0.35d0, -0.20d0, -0.40d0]
        axes = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])

        do i = 1, n
            pos_rot(i,:) = matmul(rot, pos(i,:)) + shift
            frame_rot(:,:,i) = matmul(rot, frame(:,:,i))
        enddo
        sens_rot = matmul(rot, sens) + shift
        axes_rot = matmul(rot, axes)

        do mode = 1, 2
            call evaluate_rod_sensor_field(beam, pos, frame, 2.5d0, [0.8d0,0.6d0,0.d0], mode, 8, 64, sens, axes, b1)
            call evaluate_rod_sensor_field(beam, pos_rot, frame_rot, 2.5d0, [0.8d0,0.6d0,0.d0], mode, 8, 64, &
                sens_rot, axes_rot, b2)
            call evaluate_rod_sensor_field(beam, pos, frame, 2.5d0, [-0.8d0,-0.6d0,0.d0], mode, 8, 64, sens, axes, b1_neg)
            call evaluate_rod_sensor_field(beam, pos_rot, frame_rot, 2.5d0, [-0.8d0,-0.6d0,0.d0], mode, 8, 64, &
                sens_rot, axes_rot, b2_neg)
            if (maxval(abs(b1 - b2)) > 1.d-13) error stop 'Sensor field broke rigid-motion covariance'
            if (maxval(abs(b1 + b1_neg)) > 1.d-14 .or. maxval(abs(b2 + b2_neg)) > 1.d-14) &
                error stop 'Sensor field failed sign reversal on negated magnetization'
        enddo
        write(*,'(A)') 'Sensor test [covariance] passed: rigid SE(3) covariance and sign reversal verified (modes 1 & 2)'
    end subroutine test_covariance_and_reversal

    subroutine run_fsi_case(sensor_mode, snap_file)
        integer, intent(in) :: sensor_mode
        character(len=*), intent(in) :: snap_file
        character(len=*), parameter :: mesh = 'tmp_sens_cilia.dat'
        character(len=40) :: inflow
        real(8) :: b_row(7), b_base(7)
        integer :: u, ios, nrows

        call write_chain_mesh(mesh, 20, 10.d0)
        call execute_command_line('mkdir -p DatInfo')
        if (sensor_mode == 0) then
            inflow = 'tmp_sens_off.dat'
        elseif (sensor_mode == 1) then
            inflow = 'tmp_sens_m1.dat'
        else
            inflow = 'tmp_sens_m2.dat'
        endif
        call write_fsi_inflow(inflow, mesh, sensor_mode)
        call run_short_fsi(inflow, 4)

        if (sensor_mode > 0) then
            open(newunit=u, file='./DatInfo/MagneticSensor_001.dat', status='old', action='read', iostat=ios)
            if (ios /= 0) error stop 'Missing DatInfo/MagneticSensor_001.dat'
            read(u, *)
            read(u, *) b_base(1:7)
            nrows = 1
            b_row = b_base
            do
                read(u, *, iostat=ios) b_row(1:7)
                if (ios /= 0) exit
                nrows = nrows + 1
            enddo
            close(u)
            if (nrows < 5) error stop 'Expected baseline + 4 output rows in MagneticSensor_001.dat'
            if (maxval(abs(b_base(5:7))) /= 0.d0) error stop 'Baseline differential signal must be zero'
            if (vector_length(b_row(5:7)) <= 0.d0) error stop 'Expected nonzero bending differential signal'
            write(*,'(A,I0,A,3ES12.4)') 'Sensor FSI mode ', sensor_mode, ' final dB = ', b_row(5:7)
        endif

        open(newunit=u, file=snap_file, form='unformatted', status='replace', action='write')
        write(u) LBMblks(blockTreeRoot)%uuu
        write(u) VBodies(1)%rbm%xyzful
        close(u)
    end subroutine run_fsi_case

    subroutine compare_fsi_snapshots()
        real(8), allocatable :: u0(:,:,:,:), u1(:,:,:,:), u2(:,:,:,:)
        real(8), allocatable :: x0(:,:), x1(:,:), x2(:,:)
        integer :: u

        allocate(u0(97,33,49,3), u1(97,33,49,3), u2(97,33,49,3))
        allocate(x0(21,6), x1(21,6), x2(21,6))
        open(newunit=u, file='snap_off.dat', form='unformatted', status='old', action='read')
        read(u) u0; read(u) x0; close(u)
        open(newunit=u, file='snap_m1.dat',  form='unformatted', status='old', action='read')
        read(u) u1; read(u) x1; close(u)
        open(newunit=u, file='snap_m2.dat',  form='unformatted', status='old', action='read')
        read(u) u2; read(u) x2; close(u)

        if (maxval(abs(u1 - u0)) /= 0.d0 .or. maxval(abs(u2 - u0)) /= 0.d0) &
            error stop 'MagneticSensor modified fluid velocity!'
        if (maxval(abs(x1 - x0)) /= 0.d0 .or. maxval(abs(x2 - x0)) /= 0.d0) &
            error stop 'MagneticSensor modified structure coordinates!'
        write(*,'(A)') 'Sensor test [zero-feedback] passed: exact 0.0 bit-identical diff (modes 1 & 2 vs off)'
    end subroutine compare_fsi_snapshots

    subroutine run_short_fsi(inflow_file, nsteps)
        character(len=40), intent(in) :: inflow_file
        integer, intent(in) :: nsteps
        real(8) :: tc, ts, ti, tf, t, dt
        integer :: step
        real(8), parameter :: g(3) = 0.d0

        call read_flow_conditions(inflow_file)
        call read_solid_files(inflow_file)
        call read_fuild_blocks(inflow_file)
        call bluid_block_tree()
        call allocate_solid_memory(flow%Asfac, flow%Lchod, flow%Lspan, flow%AR, flow%LrefType, flow%Lref)
        call allocate_fuild_memory_blocks(1)
        call calculate_reference_params(flow)
        call set_solidbody_parameters(flow%denIn, flow%uvwIn, LBMblks(blockTreeRoot)%BndConds, &
            flow%Aref, flow%Eref, flow%Fref, flow%Lref, flow%Pref, flow%Tref, flow%Uref, flow%ntolLBM, flow%dtolLBM)
        call initialise_solid_bodies(0.d0, g)
        call FindCarrierFluidBlock()
        call initialise_fuild_blocks(0.d0)
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(0)

        dt = LBMblks(blockTreeRoot)%dh
        t = 0.d0
        do step = 1, nsteps
            t = t + dt
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call write_magnetic_sensors(t)
        enddo
    end subroutine run_short_fsi

    subroutine write_chain_mesh(path, nel, length)
        character(len=*), intent(in) :: path
        integer, intent(in) :: nel
        real(8), intent(in) :: length
        integer :: u, i
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Frame3D'
        write(u,'(I0,1X,I0,1X,I0)') nel + 1, nel, 1
        write(u,'(A)') 'POINT'
        write(u,'(I0,A)') nel + 1, ' X Y Z Lspan Rspan dirX dirY dirZ'
        do i = 1, nel + 1
            write(u,'(I0,A,F12.6,A)') i, ' 0 0 ', length * dble(i - 1) / dble(nel), ' 0 1 1 0 0'
        enddo
        write(u,'(A)') 'ELEMENT'
        write(u,'(I0,A)') nel, ' I J K TYPE MAT LEN'
        do i = 1, nel
            write(u,'(I0,1X,I0,1X,I0,1X,I0,A)') i, i, i + 1, i + 1, ' 2 1 1'
        enddo
        write(u,'(A)') 'BOUNDARY'
        write(u,'(A)') '1 NODE_6DOF'
        write(u,'(A)') '1 1 1 1 1 1 1'
        write(u,'(A)') 'MATERIAL'
        write(u,'(A)') '1 E G A RHO GAMMA JT IY IZ'
        write(u,'(A)') '1 8.0 3.076923 0.785398 1.2 0 0.098175 0.049087 0.049087'
        write(u,'(A)') 'END'
        close(u)
    end subroutine write_chain_mesh

    subroutine write_fsi_inflow(path, mesh, sensor_mode)
        character(len=*), intent(in) :: path, mesh
        integer, intent(in) :: sensor_mode
        integer :: u
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Parallel'
        write(u,'(A)') '1'
        write(u,'(A)') 'EndParallel'
        write(u,'(A)') 'FlowCondition'
        write(u,'(A)') '0 1'
        write(u,'(A)') '0.01 0.01'
        write(u,'(A)') '0 0.01'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '20 1'
        write(u,'(A)') '0.02 0 0'
        write(u,'(A)') '0 0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '1 10'
        write(u,'(A)') '0 500'
        write(u,'(A)') '0 0.02'
        write(u,'(A)') '4 1e-3'
        write(u,'(A)') '1'
        write(u,'(A)') 'ENDFlowCondition'
        write(u,'(A)') 'FluidBlocks'
        write(u,'(A)') '1'
        write(u,'(A)') '1 1 0 0'
        write(u,'(A)') '49 33 97'
        write(u,'(A)') '0.125 -2 -2 0'
        write(u,'(A)') '101 103 302 302 201 302'
        write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
        write(u,'(A)') 'ENDFluidBlocks'
        write(u,'(A)') 'SolidBody'
        write(u,'(A)') '0.03'
        write(u,'(A)') '1 1'
        write(u,'(A)') '1 1 1 1'
        write(u,'(A)') trim(mesh)
        write(u,'(A)') '3 2 32 4'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1.2 0.3'
        write(u,'(A)') '2000 0.1'
        write(u,'(A)') '0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') 'ENDSolidBody'
        if (sensor_mode > 0) then
            write(u,'(A)') 'MagneticSensor'
            if (sensor_mode == 1) then
                write(u,'(A)') '1'
            else
                write(u,'(A)') '2 8 64'
            endif
            write(u,'(A)') '1.0 1 0 0'
            write(u,'(A)') '1'
            write(u,'(A)') '0.35 0.0 -0.25'
            write(u,'(A)') 'ENDMagneticSensor'
        endif
        close(u)
    end subroutine write_fsi_inflow

end program test_magnetic_sensor
