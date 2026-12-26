program test_magnetic_sensor
    use ConstParams, only: Pi
    use VFIFEBeam, only: CircularBeam, concentric_ring_weights, vector_length, cross_product, &
                         evaluate_rod_sensor_field, write_rod_magnetic_dipoles
    use FlowCondition, only: flow, read_flow_conditions, write_information_titles
    use FluidDomain, only: LBMblks, read_fuild_blocks, allocate_fuild_memory_blocks, initialise_fuild_blocks, &
                           FindCarrierFluidBlock, check_is_continue, write_continue_blocks, &
                           update_volume_force_blocks, calculate_macro_quantities_blocks
    use LBMBlockComm, only: bluid_block_tree, blockTreeRoot, tree_collision_streaming_IBM_FEM, &
                            tree_set_boundary_conditions_block
    use SolidBody, only: VBodies, m_nGroup, read_solid_files, allocate_solid_memory, calculate_reference_params, &
                         set_solidbody_parameters, initialise_solid_bodies, write_magnetic_sensor_titles, &
                         write_magnetic_sensors, write_magnetic_dipoles
    implicit none

    character(len=32) :: mode_arg
    integer :: arg_len, arg_stat

    call get_command_argument(1, mode_arg, length=arg_len, status=arg_stat)
    if (arg_stat == 0 .and. arg_len > 0) then
        select case (trim(mode_arg))
        case ('unit')
            call test_analytical_and_modes()
            call test_covariance_and_reversal()
            call test_dipole_output_roundtrip()
        case ('fsi_off')
            call run_fsi_case(0, 'snap_off.dat')
        case ('fsi_m1')
            call run_fsi_case(1, 'snap_m1.dat')
        case ('fsi_m2')
            call run_fsi_case(2, 'snap_m2.dat')
        case ('compare')
            call compare_fsi_snapshots()
        case ('highfreq')
            call test_highfreq_no_overwrite()
        case ('restart_cont')
            call test_restart_continuous()
        case ('restart_resume')
            call test_restart_resumed()
        case ('bad_nan')
            call test_bad_scale('NaN')
        case ('bad_neg')
            call test_bad_scale('-0.12')
        case default
            error stop 'Unknown test_magnetic_sensor subcommand'
        end select
    else
        call test_analytical_and_modes()
        call test_covariance_and_reversal()
        call test_dipole_output_roundtrip()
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

    subroutine test_dipole_output_roundtrip()
        integer, parameter :: nel = 160, n = nel + 1, n_rings = 8, n_az = 256
        real(8), parameter :: length = 10.d0, diam = 1.d0, radius = 0.5d0
        real(8), parameter :: l_ref = 10.d0, m_scale = 1.35d0
        real(8), parameter :: two_pi = 2.d0 * acos(-1.d0)
        real(8), parameter :: inv_four_pi = 1.d0 / (4.d0 * acos(-1.d0))
        type(CircularBeam) :: beam
        real(8) :: ref(n,3), pos(n,3), frame(3,3,n), inertia(n,6), eye3(3,3)
        real(8) :: mag_dir(3), sens(3), sens_nd(3), b_direct(3), b_recon(3)
        real(8) :: s, phi, c, sn, rot(3,3), rot_y(3,3), ang_y
        real(8) :: x_nd(3), mhat(3), r_ring, m_pt, e2(3), e3(3)
        real(8) :: pt(3), rv(3), mp(3), dist2, inv_r, inv_r3, inv_r5, mdotr, theta, u_rad(3)
        real(8) :: m_total, m_expected, m_node_sum(n), m_mid, vol_rod, diff_b
        integer :: i, k, j, u, mode, n_rows, expected_rows, node_id, ring_id, n_pts, ios
        character(len=32) :: out_file
        character(len=256) :: line

        eye3 = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
        mag_dir = [1.d0, 2.d0, -0.5d0]
        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame, inertia)

        ! Bent and twisted 3D beam configuration
        do i = 1, n
            s = dble(i - 1) / dble(nel)
            pos(i,:) = [1.4d0 * s**2, -0.6d0 * s**3, length * s - 0.25d0 * s**2]
            phi = 0.72d0 * s
            c = cos(phi); sn = sin(phi)
            rot = reshape([c,sn,0.d0, -sn,c,0.d0, 0.d0,0.d0,1.d0], [3,3])
            ang_y = 0.35d0 * s
            rot_y = reshape([cos(ang_y),0.d0,-sin(ang_y), 0.d0,1.d0,0.d0, sin(ang_y),0.d0,cos(ang_y)], [3,3])
            frame(:,:,i) = matmul(rot, matmul(rot_y, frame(:,:,i)))
        enddo

        sens = [0.65d0, -0.45d0, -0.30d0]
        sens_nd = sens / l_ref
        vol_rod = (acos(-1.d0) * radius**2) * length
        m_expected = m_scale * vol_rod / (l_ref**3)

        do mode = 1, 2
            if (mode == 1) then
                out_file = 'tmp_dipoles_m1.dat'
                expected_rows = n
            else
                out_file = 'tmp_dipoles_m2.dat'
                expected_rows = n * n_rings
            endif

            open(newunit=u, file=out_file, status='replace', action='write')
            write(u,'(A)') 'TITLE = "RoundtripTest"'
            write(u,'(A)') 'VARIABLES = "node_id" "ring_id" "x" "y" "z" "mx_hat" "my_hat" "mz_hat" ' // &
                '"r_ring" "n_pts" "m_pt" "e2x" "e2y" "e2z" "e3x" "e3y" "e3z"'
            call write_rod_magnetic_dipoles(beam, u, 'roundtrip', pos, frame, l_ref, m_scale, &
                mag_dir, mode, n_rings, n_az)
            close(u)

            call evaluate_rod_sensor_field(beam, pos, frame, m_scale, mag_dir, mode, n_rings, n_az, &
                sens, eye3, b_direct)

            ! Parse back and reconstruct the 3D dipole field strictly from the file
            open(newunit=u, file=out_file, status='old', action='read')
            read(u,'(A)') line
            read(u,'(A)') line
            read(u,'(A)') line
            n_rows = 0
            m_total = 0.d0
            m_node_sum = 0.d0
            b_recon = 0.d0
            do
                read(u, *, iostat=ios) node_id, ring_id, x_nd(1:3), mhat(1:3), r_ring, n_pts, m_pt, e2(1:3), e3(1:3)
                if (ios /= 0) exit
                n_rows = n_rows + 1
                if (abs(vector_length(mhat) - 1.d0) > 1.d-11) error stop 'Output m_hat is not unit length'
                if (abs(vector_length(e2) - 1.d0) > 1.d-11 .or. abs(vector_length(e3) - 1.d0) > 1.d-11) &
                    error stop 'Output e2/e3 basis vector is not unit length'
                if (abs(dot_product(e2, e3)) > 1.d-11) error stop 'Output e2/e3 basis vectors are not orthogonal'
                if (mode == 1) then
                    if (ring_id /= 0 .or. n_pts /= 1 .or. abs(r_ring) > 1.d-15) &
                        error stop 'Mode 1 ring_id/n_pts/r_ring mismatch'
                else
                    if (ring_id < 1 .or. ring_id > n_rings .or. n_pts /= n_az) &
                        error stop 'Mode 2 ring_id/n_pts mismatch'
                    if (abs(r_ring - (radius / l_ref) * dble(ring_id) / dble(n_rings)) > 1.d-11) &
                        error stop 'Mode 2 r_ring mismatch'
                endif
                m_total = m_total + dble(n_pts) * m_pt
                m_node_sum(node_id) = m_node_sum(node_id) + dble(n_pts) * m_pt
                do j = 1, n_pts
                    if (mode == 1) then
                        pt = x_nd
                    else
                        theta = two_pi * dble(j - 1) / dble(n_pts)
                        u_rad = cos(theta) * e2 + sin(theta) * e3
                        pt = x_nd + r_ring * u_rad
                    endif
                    rv = sens_nd - pt
                    dist2 = dot_product(rv, rv)
                    inv_r = 1.d0 / sqrt(dist2)
                    inv_r3 = inv_r * inv_r * inv_r
                    inv_r5 = inv_r3 * inv_r * inv_r
                    mp = m_pt * mhat
                    mdotr = dot_product(mp, rv)
                    b_recon = b_recon + (3.d0 * mdotr * inv_r5) * rv - inv_r3 * mp
                enddo
            enddo
            close(u)
            b_recon = inv_four_pi * b_recon

            if (n_rows /= expected_rows) error stop 'Unexpected row count in dipole output file'
            if (abs(m_total - m_expected) > 1.d-12) then
                write(*,*) 'mode=', mode, 'm_total=', m_total, 'expected=', m_expected
                error stop 'Dipole output total moment conservation failed'
            endif
            m_mid = m_node_sum(2)
            if (abs(m_node_sum(1) - 0.5d0 * m_mid) > 1.d-12 .or. abs(m_node_sum(n) - 0.5d0 * m_mid) > 1.d-12) &
                error stop 'Dipole output root/tip half-node volume allocation mismatch'
            diff_b = maxval(abs(b_recon - b_direct))
            if (diff_b > 1.d-11) then
                write(*,*) 'mode=', mode, 'b_direct=', b_direct, 'b_recon=', b_recon, 'diff=', diff_b
                error stop 'Lossless dipole field reconstruction exceeded tolerance'
            endif
            write(*,'(A,I0,A,I0,A,ES10.3)') 'Dipole output test [roundtrip] mode=', mode, &
                ' rows=', n_rows, ' max|B_recon - B_direct|=', diff_b
        enddo
    end subroutine test_dipole_output_roundtrip

    subroutine run_fsi_case(sensor_mode, snap_file)
        integer, intent(in) :: sensor_mode
        character(len=*), intent(in) :: snap_file
        character(len=*), parameter :: mesh = 'tmp_sens_cilia.dat'
        character(len=40) :: inflow
        character(len=256) :: dip_line
        real(8) :: b_row(7), b_base(7)
        integer :: u, ios, nrows, dip_rows, expected_dip_rows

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

            open(newunit=u, file='./DatMag/MagDipoles_0000000000.dat', status='old', action='read', iostat=ios)
            if (ios /= 0) error stop 'Missing DatMag/MagDipoles_0000000000.dat'
            read(u,'(A)') dip_line
            read(u,'(A)') dip_line
            read(u,'(A)') dip_line
            dip_rows = 0
            do
                read(u,'(A)', iostat=ios) dip_line
                if (ios /= 0) exit
                if (len_trim(dip_line) > 0) dip_rows = dip_rows + 1
            enddo
            close(u)
            if (sensor_mode == 1) then
                expected_dip_rows = VBodies(1)%rbm%nND
            else
                expected_dip_rows = VBodies(1)%rbm%nND * 8
            endif
            if (dip_rows /= expected_dip_rows) then
                write(*,*) 'mode=', sensor_mode, 'dip_rows=', dip_rows, 'expected=', expected_dip_rows
                error stop 'Unexpected row count in DatMag/MagDipoles_0000000000.dat'
            endif
            write(*,'(A,I0,A,I0)') 'Dipole output FSI mode ', sensor_mode, ' DatMag rows = ', dip_rows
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
        call write_magnetic_dipoles(0, 0.d0, flow%timeBodyDelta, force=.true.)

        dt = LBMblks(blockTreeRoot)%dh
        t = 0.d0
        do step = 1, nsteps
            t = t + dt
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call write_magnetic_sensors(t)
            call write_magnetic_dipoles(step, t, flow%timeBodyDelta)
        enddo
    end subroutine run_short_fsi

    subroutine test_highfreq_no_overwrite()
        character(len=*), parameter :: mesh = 'tmp_hf_cilia.dat'
        character(len=40) :: inflow
        real(8) :: tc, ts, ti, tf, t, dt, t_parsed, l_parsed, s_parsed
        integer :: step, u, ios, s_int
        character(len=48) :: fname
        character(len=512) :: title
        logical :: exists
        real(8), parameter :: g(3) = 0.d0
        real(8) :: z_tip0, z_tip

        inflow = 'tmp_hf_inflow.dat'

        call execute_command_line('rm -rf DatMag DatInfo')
        call execute_command_line('mkdir -p DatInfo DatMag')
        call write_chain_mesh(mesh, 20, 10.d0)
        call write_custom_inflow(inflow, mesh, 0, 2, 62500.d0, 2.d-6, 1, '1.0')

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
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(0)

        dt = LBMblks(blockTreeRoot)%dh
        t = 0.d0
        call write_magnetic_dipoles(0, t, flow%timeBodyDelta, force=.true.)
        z_tip0 = VBodies(1)%rbm%xyzful(VBodies(1)%rbm%nND, 3) / flow%Lref
        do step = 1, 4
            t = t + dt
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call calculate_macro_quantities_blocks()
            call write_magnetic_dipoles(step, t, flow%timeBodyDelta)
        enddo

        do step = 0, 4
            write(fname, '(A,I10.10,A)') './DatMag/MagDipoles_', step, '.dat'
            inquire(file=trim(fname), exist=exists)
            if (.not. exists) error stop 'High-frequency dipole snapshot missing (overwritten?)'
            open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
            if (ios /= 0) error stop 'Failed to open high-frequency dipole snapshot'
            read(u, '(A)') title
            close(u)
            call parse_title_kv_int(title, 'step=', s_int)
            call parse_title_kv_real(title, 't_star=', t_parsed)
            call parse_title_kv_real(title, 'Lref=', l_parsed)
            call parse_title_kv_real(title, 'm_scale=', s_parsed)
            if (s_int /= step) error stop 'High-frequency snapshot TITLE step mismatch'
            if (abs(t_parsed - dble(step) * 2.d-6) > 1.d-13) error stop 'High-frequency snapshot t_star mismatch'
            if (abs(l_parsed - flow%Lref) > 1.d-12) error stop 'High-frequency snapshot Lref mismatch'
            if (abs(s_parsed - 1.d0) > 1.d-12) error stop 'High-frequency snapshot m_scale mismatch'
        enddo

        ! Verify step 0 retains initial t*=0 position
        open(newunit=u, file='./DatMag/MagDipoles_0000000000.dat', status='old', action='read')
        read(u, '(A)') title
        read(u, '(A)') title
        read(u, '(A)') title
        do step = 1, (VBodies(1)%rbm%nND - 1) * 8 + 1
            read(u, '(A)') title
        enddo
        read(title, *) s_int, ios, t_parsed, l_parsed, z_tip
        close(u)
        if (abs(z_tip - z_tip0) > 1.d-11) error stop 'Initial t*=0 snapshot geometry was overwritten'
        write(*,'(A)') 'Dipole output test [highfreq] passed: 5 distinct files (0000000000..0000000004), exact TITLE metadata'
    end subroutine test_highfreq_no_overwrite

    subroutine test_restart_continuous()
        character(len=*), parameter :: mesh = 'tmp_rst_cilia.dat'
        character(len=40) :: inflow
        real(8) :: tc, ts, ti, tf, t, dt, body_delta
        integer :: step, k
        logical :: exists
        character(len=48) :: fname
        real(8), parameter :: g(3) = 0.d0

        inflow = 'tmp_rst_cont.dat'

        call execute_command_line('rm -rf DatMag DatInfo DatContinue')
        call execute_command_line('mkdir -p DatInfo DatMag DatContinue')
        call write_chain_mesh(mesh, 20, 10.d0)
        ! Lref=10, Uref=0.02 -> Tref=500; dh=0.125 -> dt/Tref = 2.5e-4
        body_delta = 0.125d0 / 500.d0
        call write_custom_inflow(inflow, mesh, 0, 0, 500.d0, body_delta, 2, '1.0')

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
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(0)
        call update_volume_force_blocks()
        call tree_set_boundary_conditions_block(blockTreeRoot)
        call calculate_macro_quantities_blocks()

        dt = LBMblks(blockTreeRoot)%dh
        t = 0.d0
        call write_magnetic_dipoles(0, t, flow%timeBodyDelta, force=.true.)
        do step = 1, 6
            t = t + dt
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call calculate_macro_quantities_blocks()
            if (step == 3) then
                call write_continue_blocks(step, t / flow%Tref)
                call execute_command_line('cp ./DatContinue/continue0* ./DatContinue/continue')
            endif
            call write_magnetic_dipoles(step, t, flow%timeBodyDelta)
        enddo

        do k = 0, 6
            write(fname, '(A,I10.10,A)') './DatMag/MagDipoles_', k, '.dat'
            inquire(file=trim(fname), exist=exists)
            if (mod(k, 2) == 0 .and. .not. exists) error stop 'Continuous stride=2 run missing even-step dipole file'
            if (mod(k, 2) /= 0 .and. exists) error stop 'Continuous stride=2 run wrote unexpected odd-step dipole file'
        enddo
        call execute_command_line('cp ./DatMag/MagDipoles_0000000004.dat ./cont_04.dat')
        call execute_command_line('cp ./DatMag/MagDipoles_0000000006.dat ./cont_06.dat')
        write(*,'(A)') 'Dipole output test [restart_cont] passed: steps {0,2,4,6} written, checkpoint saved at step 3'
    end subroutine test_restart_continuous

    subroutine test_restart_resumed()
        character(len=*), parameter :: mesh = 'tmp_rst_cilia.dat'
        character(len=40) :: inflow
        real(8) :: tc, ts, ti, tf, t, start_time, dt, body_delta
        integer :: step, k, stat4, stat6
        logical :: exists
        character(len=48) :: fname
        real(8), parameter :: g(3) = 0.d0

        inflow = 'tmp_rst_res.dat'

        call execute_command_line('rm -rf DatMag && mkdir -p DatMag')
        body_delta = 0.125d0 / 500.d0
        call write_custom_inflow(inflow, mesh, 1, 0, 500.d0, body_delta, 2, '1.0')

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
        call check_is_continue(step, start_time, flow%isConCmpt)
        if (step /= 3) error stop 'Expected checkpoint step == 3 on restart'
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(flow%isConCmpt)
        call update_volume_force_blocks()
        call tree_set_boundary_conditions_block(blockTreeRoot)
        call calculate_macro_quantities_blocks()

        dt = LBMblks(blockTreeRoot)%dh
        t = start_time * flow%Tref
        if (flow%isConCmpt == 0) call write_magnetic_dipoles(step, t, flow%timeBodyDelta, force=.true.)
        do k = 1, 3
            t = t + dt
            step = step + 1
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call calculate_macro_quantities_blocks()
            call write_magnetic_dipoles(step, t, flow%timeBodyDelta)
        enddo

        do k = 0, 6
            write(fname, '(A,I10.10,A)') './DatMag/MagDipoles_', k, '.dat'
            inquire(file=trim(fname), exist=exists)
            if ((k == 4 .or. k == 6) .and. .not. exists) error stop 'Restarted stride=2 run missing step 4 or 6'
            if ((k /= 4 .and. k /= 6) .and. exists) error stop 'Restarted stride=2 run wrote unexpected step'
        enddo
        call execute_command_line('cmp -s ./DatMag/MagDipoles_0000000004.dat ./cont_04.dat', exitstat=stat4)
        call execute_command_line('cmp -s ./DatMag/MagDipoles_0000000006.dat ./cont_06.dat', exitstat=stat6)
        if (stat4 /= 0 .or. stat6 /= 0) error stop 'Restarted dipole snapshots differ from continuous run'
        write(*,'(A)') 'Dipole output test [restart_resume] passed: steps {4,6} exact byte-identical match to continuous run'
    end subroutine test_restart_resumed

    subroutine test_bad_scale(scale_str)
        character(len=*), intent(in) :: scale_str
        character(len=*), parameter :: mesh = 'tmp_bad_cilia.dat', inflow = 'tmp_bad_inflow.dat'
        call write_chain_mesh(mesh, 20, 10.d0)
        call write_custom_inflow(inflow, mesh, 0, 0, 500.d0, 2.5d-4, 1, scale_str)
        call read_solid_files(inflow)
    end subroutine test_bad_scale

    subroutine parse_title_kv_int(line, key, val)
        character(len=*), intent(in) :: line, key
        integer, intent(out) :: val
        integer :: p, ios
        p = index(line, key)
        if (p <= 0) then
            write(*,*) 'Missing integer key in dipole TITLE: ', key
            error stop 'Missing integer key in dipole TITLE'
        endif
        read(line(p + len(key):), *, iostat=ios) val
        if (ios /= 0) then
            write(*,*) 'Failed to parse integer key in dipole TITLE: ', key
            error stop 'Failed to parse integer key in dipole TITLE'
        endif
    end subroutine parse_title_kv_int

    subroutine parse_title_kv_real(line, key, val)
        character(len=*), intent(in) :: line, key
        real(8), intent(out) :: val
        integer :: p, ios
        p = index(line, key)
        if (p <= 0) then
            write(*,*) 'Missing real key in dipole TITLE: ', key
            error stop 'Missing real key in dipole TITLE'
        endif
        read(line(p + len(key):), *, iostat=ios) val
        if (ios /= 0) then
            write(*,*) 'Failed to parse real key in dipole TITLE: ', key
            error stop 'Failed to parse real key in dipole TITLE'
        endif
    end subroutine parse_title_kv_real

    subroutine write_custom_inflow(path, mesh, is_cont, tref_type, tref_val, body_delta, stride_val, scale_str)
        character(len=*), intent(in) :: path, mesh, scale_str
        integer, intent(in) :: is_cont, tref_type, stride_val
        real(8), intent(in) :: tref_val, body_delta
        integer :: u
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Parallel'
        write(u,'(A)') '1'
        write(u,'(A)') 'EndParallel'
        write(u,'(A)') 'FlowCondition'
        write(u,'(I0,A)') is_cont, ' 1'
        write(u,'(A)') '0.01 0.01'
        write(u,'(A)') '0 0.01'
        write(u,'(A,ES18.10,A)') '1 ', body_delta, ' 1'
        write(u,'(A)') '20 1'
        write(u,'(A)') '0.02 0 0'
        write(u,'(A)') '0 0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '1 10'
        write(u,'(I0,1X,ES18.10)') tref_type, tref_val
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
        write(u,'(A)') 'MagneticSensor'
        write(u,'(A)') '2 8 64'
        write(u,'(A)') '1.0 1 0 0'
        write(u,'(A)') '1'
        write(u,'(A)') '0.35 0.0 -0.25'
        write(u,'(A)') 'ENDMagneticSensor'
        write(u,'(A)') 'MagneticOutput'
        write(u,'(A)') '0'
        write(u,'(A)') trim(scale_str)
        write(u,'(I0)') stride_val
        write(u,'(A)') 'ENDMagneticOutput'
        close(u)
    end subroutine write_custom_inflow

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
            write(u,'(A)') 'MagneticOutput'
            write(u,'(A)') '0'
            write(u,'(A)') '0'
            write(u,'(A)') '1'
            write(u,'(A)') 'ENDMagneticOutput'
        endif
        close(u)
    end subroutine write_fsi_inflow

end program test_magnetic_sensor
