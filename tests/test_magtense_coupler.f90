program test_magtense_coupler
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    use ConstParams, only: Pi
    use VFIFEBeam, only: CircularBeam, MagneticDipole, vector_length, cross_product, &
                         evaluate_rod_sensor_field, evaluate_magnetic_loads, set_mutual_magnetic
    use TileNComponents, only: MagTile, magnetTypeHard, magnetTypeSoftConstPerm
    use MagTenseCoupler, only: frame_to_magtense_euler, build_rod_magtense_tiles, &
                               solve_magtense_system, evaluate_rod_magtense_sensor, &
                               evaluate_inter_cilia_loads
    use FlowCondition, only: flow, read_flow_conditions, write_information_titles
    use FluidDomain, only: LBMblks, read_fuild_blocks, allocate_fuild_memory_blocks, initialise_fuild_blocks, &
                           FindCarrierFluidBlock, check_is_continue, write_continue_blocks, &
                           update_volume_force_blocks, calculate_macro_quantities_blocks
    use LBMBlockComm, only: bluid_block_tree, blockTreeRoot, tree_collision_streaming_IBM_FEM, &
                            tree_set_boundary_conditions_block
    use SolidBody, only: VBodies, m_nGroup, read_solid_files, allocate_solid_memory, calculate_reference_params, &
                         set_solidbody_parameters, initialise_solid_bodies, write_magnetic_sensor_titles, &
                         write_magnetic_sensors
    implicit none

    interface
        function c_chdir(path) bind(C, name='chdir') result(res)
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: res
        end function c_chdir
    end interface

    character(len=32) :: mode_arg
    integer :: arg_len, arg_stat

    call get_command_argument(1, mode_arg, length=arg_len, status=arg_stat)
    if (arg_stat == 0 .and. arg_len > 0) then
        select case (trim(mode_arg))
        case ('unit')
            call test_analytical_coaxial_and_prism()
            call test_bent_covariance_and_gimbal()
            call test_soft_and_recoil_demagnetization()
            call test_inter_cilia_forces()
        case ('fsi_none')
            call run_two_cilia_fsi_snap(0, 0, 0.d0, 1.d0, 4, 'mt_none', 'snap_none.dat')
        case ('fsi_off')
            call run_two_cilia_fsi_snap(1, 0, 0.d0, 1.d0, 4, 'mt_off', 'snap_off.dat')
        case ('fsi_on')
            call run_two_cilia_fsi_snap(1, 1, 200.d0, 1.d0, 4, 'mt_on', 'snap_on.dat')
        case ('fsi_compare')
            call compare_fsi_flow_sensing()
        case ('restart_cont')
            call run_two_cilia_fsi_snap(1, 1, 200.d0, 1.1d0, 4, 'mt_cont', 'snap_cont.dat', ckpt_step=2)
        case ('restart_resume')
            call run_two_cilia_fsi_snap(1, 1, 200.d0, 1.1d0, 4, 'mt_res', 'snap_res.dat', resume_from='mt_cont')
        case ('restart_compare')
            call compare_restart_magtense()
        case ('bad_mode')
            call test_bad_input('9', '1.0')
        case ('bad_mur')
            call test_bad_input('1', '0.5')
        case default
            error stop 'Unknown test_magtense_coupler subcommand'
        end select
    else
        call test_analytical_coaxial_and_prism()
        call test_bent_covariance_and_gimbal()
        call test_soft_and_recoil_demagnetization()
        call test_inter_cilia_forces()
    endif
    if (arg_stat /= 0 .or. arg_len == 0) mode_arg = 'unit'
    write(*,'(A)') 'MagTense coupler test passed: ' // trim(mode_arg)

contains

    subroutine test_analytical_coaxial_and_prism()
        integer, parameter :: nel = 160, n = nel + 1
        real(8), parameter :: length = 10.d0, diam = 1.d0, radius = 0.5d0
        real(8), parameter :: young = 8.d0, shear = young / 2.6d0, rho = 1.2d0
        type(CircularBeam) :: beam
        real(8) :: ref(n,3), frame(3,3,n), inertia(n,6), eye3(3,3)
        real(8) :: gaps(3), b_m3(3), b_prism(3), b_far_c(3), b_ref, rel_err, max_err, far_err
        real(8) :: b_near_check(3), b_off_low(3), b_off_high(3), cont_err
        integer :: i, g, n_tiles_list(2), nt

        eye3 = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, young, shear, rho, frame, inertia)

        gaps = [0.25d0, 0.10d0, 0.01d0]
        n_tiles_list = [20, 160]
        max_err = 0.d0
        do nt = 1, 2
            do g = 1, 3
                b_ref = 0.5d0 * ((length + gaps(g)) / sqrt((length + gaps(g))**2 + radius**2) - &
                                 gaps(g) / sqrt(gaps(g)**2 + radius**2))
                call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
                    n_tiles_list(nt), 1, [0.d0, 0.d0, -gaps(g)], eye3, b_m3)
                rel_err = abs(b_m3(3) / b_ref - 1.d0)
                max_err = max(max_err, rel_err)
                if (abs(b_m3(1)) > 1.d-12 .or. abs(b_m3(2)) > 1.d-12 .or. rel_err > 1.d-10) then
                    write(*,*) 'Coaxial cylinder failed nt=', n_tiles_list(nt), 'gap=', gaps(g), &
                        'B=', b_m3, 'ref=', b_ref, 'rel_err=', rel_err
                    error stop 'MagTense mode-3 coaxial cylinder benchmark failed'
                endif
            enddo
        enddo

        ! Verify smooth continuity across the r = 1e-3 * R handoff between axis Taylor and QuadPack
        call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            20, 1, [0.9999d-3 * radius, 0.d0, -0.25d0], eye3, b_off_low)
        call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            20, 1, [1.0001d-3 * radius, 0.d0, -0.25d0], eye3, b_off_high)
        call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            20, 1, [0.d0, 0.d0, -0.25d0], eye3, b_near_check)
        cont_err = vector_length(b_off_high - b_off_low) / max(1.d-12, vector_length(b_near_check))
        if (cont_err > 5.d-7) then
            write(*,*) 'Handoff discontinuity at r=1e-3*R:', cont_err, 'low=', b_off_low, 'high=', b_off_high
            error stop 'MagTense cylinder near-axis handoff discontinuity too large'
        endif

        ! Verify prism (tile_type=2) matches cylinder (tile_type=1) in far field (< 0.5%)
        call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            20, 1, [0.d0, 0.d0, -10.d0], eye3, b_far_c)
        call evaluate_rod_magtense_sensor(beam, ref, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            20, 2, [0.d0, 0.d0, -10.d0], eye3, b_prism)
        far_err = abs(b_prism(3) / b_far_c(3) - 1.d0)
        if (far_err > 5.d-3) then
            write(*,*) 'Prism vs cylinder far field mismatch:', b_prism, b_far_c, far_err
            error stop 'MagTense prism far-field agreement failed'
        endif

        write(*,'(A,ES10.3,A,ES10.3,A,F7.4,A)') 'MagTense [analytical] passed: max_coax_err=', &
            max_err, ', handoff_err=', cont_err, ', prism_far_err=', 100.d0 * far_err, '%'
    end subroutine test_analytical_coaxial_and_prism

    subroutine test_bent_covariance_and_gimbal()
        integer, parameter :: nel = 160, n = nel + 1
        real(8), parameter :: length = 10.d0, diam = 1.d0
        type(CircularBeam) :: beam
        real(8) :: ref(n,3), pos(n,3), pos_rot(n,3), frame(3,3,n), frame_rot(3,3,n), inertia(n,6)
        real(8) :: rot(3,3), shift(3), sens(3), sens_rot(3), axes(3,3), axes_rot(3,3)
        real(8) :: b_m2(3), b_m3(3), b_m3_rot(3), b_gimbal(3), b_gimbal_ref(3)
        real(8) :: phi, axis(3), s, kx(3,3), diff_m2, cov_err, gim_err
        real(8) :: t_vec(3), r_init(3), e1(3), e2(3), e3(3)
        integer :: i

        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame, inertia)

        do i = 1, n
            s = dble(i - 1) / dble(nel)
            pos(i,:) = [1.4d0 * s**2, -0.6d0 * s**3, length * s - 0.25d0 * s**2]
            t_vec = [2.8d0 * s, -1.8d0 * s**2, length - 0.5d0 * s]
            e1 = t_vec / vector_length(t_vec)
            phi = 0.55d0 * s
            r_init = [cos(phi), sin(phi), 0.d0]
            e2 = r_init - dot_product(r_init, e1) * e1
            e2 = e2 / vector_length(e2)
            e3 = cross_product(e1, e2)
            frame(:,1,i) = e1
            frame(:,2,i) = e2
            frame(:,3,i) = e3
        enddo

        sens = [0.65d0, -0.45d0, -0.30d0]
        axes = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])

        call evaluate_rod_sensor_field(beam, pos, frame, 1.d0, [1.d0,0.d0,0.d0], 2, 16, 256, sens, axes, b_m2)
        call evaluate_rod_magtense_sensor(beam, pos, frame, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            32, 1, sens, axes, b_m3)
        diff_m2 = vector_length(b_m3 - b_m2) / vector_length(b_m2)
        if (diff_m2 > 0.005d0) then
            write(*,*) 'Bent beam mode 3 vs mode 2 diff:', diff_m2, 'm3=', b_m3, 'm2=', b_m2
            error stop 'MagTense mode 3 bent-beam agreement with mode 2 failed'
        endif

        ! Arbitrary 3D rotation + translation SE(3) covariance
        axis = [0.3d0, -0.6d0, 0.7416198487095663d0]
        axis = axis / vector_length(axis)
        phi = 1.13d0
        kx = reshape([0.d0,axis(3),-axis(2), -axis(3),0.d0,axis(1), axis(2),-axis(1),0.d0], [3,3])
        rot = axes + sin(phi) * kx + (1.d0 - cos(phi)) * matmul(kx, kx)
        shift = [3.5d0, -2.1d0, 4.7d0]
        do i = 1, n
            pos_rot(i,:) = matmul(rot, pos(i,:)) + shift
            frame_rot(:,:,i) = matmul(rot, frame(:,:,i))
        enddo
        sens_rot = matmul(rot, sens) + shift
        axes_rot = matmul(rot, axes)

        call evaluate_rod_magtense_sensor(beam, pos_rot, frame_rot, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            32, 1, sens_rot, axes_rot, b_m3_rot)
        cov_err = vector_length(b_m3_rot - b_m3) / vector_length(b_m3)
        if (cov_err > 1.d-8) then
            write(*,*) 'SE(3) covariance error:', cov_err, 'b=', b_m3, 'b_rot=', b_m3_rot
            error stop 'MagTense mode 3 broke SE(3) covariance'
        endif

        ! Gimbal-lock orientation: rod aligned with +X global
        rot = reshape([0.d0,0.d0,-1.d0, 0.d0,1.d0,0.d0, 1.d0,0.d0,0.d0], [3,3])
        do i = 1, n
            pos_rot(i,:) = matmul(rot, ref(i,:))
            frame_rot(:,:,i) = matmul(rot, frame(:,:,1))
        enddo
        sens_rot = [-0.25d0, 0.d0, 0.d0]
        axes_rot = axes
        call evaluate_rod_magtense_sensor(beam, ref, spread(reshape([0.d0,0.d0,1.d0, 1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0], [3,3]), 3, n), &
            1.d0, 1.d0, [1.d0,0.d0,0.d0], 10, 1, [0.d0, 0.d0, -0.25d0], axes, b_gimbal_ref)
        do i = 1, n
            frame_rot(:,:,i) = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
        enddo
        call evaluate_rod_magtense_sensor(beam, pos_rot, frame_rot, 1.d0, 1.d0, [1.d0,0.d0,0.d0], &
            10, 1, sens_rot, axes_rot, b_gimbal)
        gim_err = abs(b_gimbal(1) - b_gimbal_ref(3)) / abs(b_gimbal_ref(3))
        if (gim_err > 1.d-10 .or. abs(b_gimbal(2)) > 1.d-12 .or. abs(b_gimbal(3)) > 1.d-12) then
            write(*,*) 'Gimbal-lock +X error:', b_gimbal, 'ref z:', b_gimbal_ref(3)
            error stop 'MagTense mode 3 failed gimbal-lock +X orientation'
        endif

        write(*,'(A,F7.4,A,ES10.3,A,ES10.3)') 'MagTense [covariance] passed: m3_vs_m2=', &
            100.d0 * diff_m2, '%, SE3_err=', cov_err, ', gimbal_err=', gim_err
    end subroutine test_bent_covariance_and_gimbal

    subroutine test_soft_and_recoil_demagnetization()
        integer, parameter :: nel = 10, n = nel + 1
        real(8), parameter :: length = 10.d0, diam = 1.d0, mu_r = 10.d0
        type(CircularBeam) :: beam
        type(MagTile), allocatable :: tiles(:), tiles_h(:)
        integer, allocatable :: elem_map(:)
        real(8), allocatable :: h_app(:,:)
        real(8) :: ref(n,3), frame(3,3,n), inertia(n,6), m_par, m_perp, ratio, tau(3), h_tilt(3), hard_mz
        integer :: i

        ref = 0.d0
        do i = 1, n
            ref(i,3) = length * dble(i - 1) / dble(nel)
        enddo
        call beam%initialise(ref, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame, inertia)

        ! Single slender soft cylinder (mu_r = 10) in axial vs transverse uniform field
        call build_rod_magtense_tiles(beam, ref, frame, 1.d0, 1, 1, magnetTypeSoftConstPerm, &
            mu_r, mu_r, 0.d0, [1.d0,0.d0,0.d0], tiles, elem_map)
        allocate(h_app(1,3))
        h_app(1,:) = [0.d0, 0.d0, 1.d0]
        call solve_magtense_system(tiles, 1, h_app, 1.d-10, 200)
        m_par = tiles(1)%M(3)

        tiles(1)%M = 0.d0
        h_app(1,:) = [1.d0, 0.d0, 0.d0]
        call solve_magtense_system(tiles, 1, h_app, 1.d-10, 200)
        m_perp = tiles(1)%M(1)
        ratio = m_par / m_perp
        if (m_par <= 0.d0 .or. m_perp <= 0.d0 .or. ratio <= 2.5d0) then
            write(*,*) 'Soft cylinder shape anisotropy failed: m_par=', m_par, 'm_perp=', m_perp, 'ratio=', ratio
            error stop 'Soft cylinder axial/transverse susceptibility check failed'
        endif

        ! 45-deg field in XZ plane produces restoring +y torque aligning rod (+z) toward H_app
        tiles(1)%M = 0.d0
        h_tilt = [sqrt(0.5d0), 0.d0, sqrt(0.5d0)]
        h_app(1,:) = h_tilt
        call solve_magtense_system(tiles, 1, h_app, 1.d-10, 200)
        tau = cross_product(tiles(1)%M, h_tilt)
        if (tau(2) <= 0.1d0) then
            write(*,*) 'Soft cylinder restoring torque wrong:', tau, 'M=', tiles(1)%M
            error stop 'Soft cylinder shape-anisotropy torque sign/magnitude failed'
        endif

        ! Hard magnet with recoil permeability mu_r = 1.15 slightly reduces self-demagnetized M < 1.0
        call build_rod_magtense_tiles(beam, ref, frame, 1.d0, 1, 1, magnetTypeHard, &
            1.15d0, 1.15d0, 1.d0, [1.d0,0.d0,0.d0], tiles_h, elem_map)
        h_app(1,:) = 0.d0
        call solve_magtense_system(tiles_h, 1, h_app, 1.d-10, 200)
        if (tiles_h(1)%M(3) >= 1.d0 .or. tiles_h(1)%M(3) <= 0.90d0) then
            write(*,*) 'Hard recoil demag M_z out of range:', tiles_h(1)%M
            error stop 'Hard magnet recoil permeability demagnetization check failed'
        endif

        hard_mz = tiles_h(1)%M(3)
        deallocate(tiles, tiles_h, elem_map, h_app)
        write(*,'(A,F7.3,A,F7.4,A,F7.4)') 'MagTense [soft+recoil] passed: chi_par/chi_perp=', &
            ratio, ', tau_y=', tau(2), ', hard_recoil_Mz=', hard_mz
    end subroutine test_soft_and_recoil_demagnetization

    subroutine test_inter_cilia_forces()
        integer, parameter :: nel = 10, n = nel + 1, n_seg = 10
        real(8), parameter :: length = 10.d0, diam = 1.d0, sep = 4.d0
        type(CircularBeam) :: beam1, beam2
        type(MagneticDipole) :: mag1, mag2
        type(MagTile), allocatable :: t1(:), t2(:), tall(:)
        integer, allocatable :: emap1(:), emap2(:)
        real(8), allocatable :: c1(:,:), c2(:,:), r1(:), r2(:), v1(:), v2(:)
        real(8) :: ref1(n,3), ref2(n,3), frame1(3,3,n), frame2(3,3,n), in1(n,6), in2(n,6)
        real(8) :: m1(n_seg,3), m2(n_seg,3), b1(n_seg,3), b2(n_seg,3), g1(3,3,n_seg), g2(3,3,n_seg)
        real(8) :: load1(n,6), load2(n,6), f1(3), f2(3), f1_tot(3), f2_tot(3), bal_err, bal_tot_err
        integer :: i, s

        ref1 = 0.d0; ref2 = 0.d0
        do i = 1, n
            ref1(i,3) = length * dble(i - 1) / dble(nel)
            ref2(i,1) = sep
            ref2(i,3) = ref1(i,3)
        enddo
        call beam1%initialise(ref1, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame1, in1)
        call beam2%initialise(ref2, [1.d0,0.d0,0.d0], diam, 8.d0, 8.d0/2.6d0, 1.2d0, frame2, in2)

        ! Parallel axial magnetization -> repulsive lateral force (F1x < 0 < F2x)
        call build_rod_magtense_tiles(beam1, ref1, frame1, 1.d0, n_seg, 1, magnetTypeHard, &
            1.d0, 1.d0, 1.d0, [1.d0,0.d0,0.d0], t1, emap1, c1, r1, v1)
        call build_rod_magtense_tiles(beam2, ref2, frame2, 1.d0, n_seg, 1, magnetTypeHard, &
            1.d0, 1.d0, 1.d0, [1.d0,0.d0,0.d0], t2, emap2, c2, r2, v2)
        allocate(tall(2 * n_seg))
        tall(1:n_seg) = t1
        tall(n_seg+1:2*n_seg) = t2

        call evaluate_inter_cilia_loads(tall, 2*n_seg, 1, n_seg, c1, r1, 1.d0, .true., b1, g1)
        call evaluate_inter_cilia_loads(tall, 2*n_seg, n_seg+1, 2*n_seg, c2, r2, 1.d0, .true., b2, g2)
        f1_tot = 0.d0; f2_tot = 0.d0
        do s = 1, n_seg
            m1(s,:) = t1(s)%M
            m2(s,:) = t2(s)%M
            f1_tot = f1_tot + v1(s) * matmul(transpose(g1(:,:,s)), m1(s,:))
            f2_tot = f2_tot + v2(s) * matmul(transpose(g2(:,:,s)), m2(s,:))
        enddo
        bal_tot_err = vector_length(f1_tot + f2_tot) / max(1.d-12, vector_length(f1_tot))
        call beam1%set_mutual_magnetic(mag1, 1.d0, frame1, m1, emap1, b1, g1, .true.)
        call beam2%set_mutual_magnetic(mag2, 1.d0, frame2, m2, emap2, b2, g2, .true.)
        call evaluate_magnetic_loads(mag1, 0.d0, ref1, frame1, load1)
        call evaluate_magnetic_loads(mag2, 0.d0, ref2, frame2, load2)
        f1 = sum(load1(2:n,1:3), dim=1)
        f2 = sum(load2(2:n,1:3), dim=1)
        bal_err = vector_length([f1(1) + f2(1), f1(2) + f2(2), 0.d0]) / max(1.d-12, vector_length([f1(1), f1(2), 0.d0]))
        if (f1(1) >= 0.d0 .or. f2(1) <= 0.d0 .or. bal_err > 1.d-12 .or. bal_tot_err > 1.d-12) then
            write(*,*) 'Parallel repulsion failed: f1=', f1, 'f2=', f2, 'f1_tot=', f1_tot, 'f2_tot=', f2_tot
            error stop 'Inter-cilia parallel repulsion / Newton 3rd law failed'
        endif

        ! Anti-parallel axial magnetization -> attractive lateral force (F1x > 0 > F2x)
        do s = 1, n_seg
            tall(n_seg + s)%M = -t2(s)%M
            m2(s,:) = -t2(s)%M
        enddo
        call evaluate_inter_cilia_loads(tall, 2*n_seg, 1, n_seg, c1, r1, 1.d0, .true., b1, g1)
        call beam1%set_mutual_magnetic(mag1, 1.d0, frame1, m1, emap1, b1, g1, .true.)
        call evaluate_magnetic_loads(mag1, 0.d0, ref1, frame1, load1)
        f1 = sum(load1(2:n,1:3), dim=1)
        if (f1(1) <= 0.d0) then
            write(*,*) 'Anti-parallel attraction failed: f1=', f1
            error stop 'Inter-cilia anti-parallel attraction failed'
        endif

        deallocate(t1, t2, tall, emap1, emap2, c1, c2, r1, r2, v1, v2)
        write(*,'(A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') 'MagTense [interaction] passed: F1x_rep=', &
            -abs(f1(1)), ', F1x_att=', f1(1), ', free_xy_err=', bal_err, ', full_3d_err=', bal_tot_err
    end subroutine test_inter_cilia_forces

    subroutine run_two_cilia_fsi_snap(use_mt, interact_mode, self_R, mu_r, nsteps, tag, snap_file, &
                                      ckpt_step, resume_from)
        integer, intent(in) :: use_mt, interact_mode, nsteps
        real(8), intent(in) :: self_R, mu_r
        character(len=*), intent(in) :: tag, snap_file
        integer, intent(in), optional :: ckpt_step
        character(len=*), intent(in), optional :: resume_from
        real(8), allocatable :: xyz_tip_all(:,:)
        real(8) :: b_last(6)
        integer :: u

        call run_two_cilia_fsi(use_mt, interact_mode, self_R, mu_r, nsteps, tag, xyz_tip_all, b_last, &
            ckpt_step, resume_from)
        open(newunit=u, file=trim(snap_file), status='replace', action='write')
        write(u, '(6ES25.16)') xyz_tip_all(1,1:3), xyz_tip_all(2,1:3)
        write(u, '(6ES25.16)') b_last(1:6)
        close(u)
        deallocate(xyz_tip_all)
    end subroutine run_two_cilia_fsi_snap

    subroutine read_snap(path, xyz_tip, b_last)
        character(len=*), intent(in) :: path
        real(8), intent(out) :: xyz_tip(2,3), b_last(6)
        integer :: u
        open(newunit=u, file=trim(path), status='old', action='read')
        read(u, *) xyz_tip(1,1:3), xyz_tip(2,1:3)
        read(u, *) b_last(1:6)
        close(u)
    end subroutine read_snap

    subroutine compare_fsi_flow_sensing()
        real(8) :: xyz_a(2,3), xyz_b(2,3), xyz_c(2,3)
        real(8) :: b_a(6), b_b(6), b_c(6), diff_ab, diff_bc, dB_flow

        call read_snap('snap_none.dat', xyz_a, b_a)
        call read_snap('snap_off.dat', xyz_b, b_b)
        call read_snap('snap_on.dat', xyz_c, b_c)

        diff_ab = maxval(abs(xyz_a - xyz_b))
        diff_bc = maxval(abs(xyz_c - xyz_b))
        dB_flow = vector_length(b_a(4:6))

        if (dB_flow <= 1.d-10) then
            write(*,*) 'Expected nonzero flow-induced dB_s, got:', b_a(4:6)
            error stop 'Passive flow sensing produced zero magnetic readout change'
        endif
        if (diff_ab > 1.d-13 .or. vector_length(b_a(1:3) - b_b(1:3)) > 1.d-13 .or. &
            vector_length(b_a(4:6) - b_b(4:6)) > 1.d-13) then
            write(*,*) 'interact_mode=0 differed from no-MagTense: dxyz=', diff_ab, 'dB=', b_a - b_b
            error stop 'MagTense interact_mode=0 should match no-MagTense baseline'
        endif
        if (diff_bc <= 1.d-6) then
            write(*,*) 'interact_mode=1 produced insufficient cilia separation:', diff_bc
            error stop 'MagTense interact_mode=1 failed to affect cilia dynamics'
        endif

        write(*,'(A,ES10.3,A,ES10.3,A,ES10.3)') 'MagTense [fsi_flow_sensing] passed: |dB_flow|=', &
            dB_flow, ', |xyz_off-none|=', diff_ab, ', |xyz_on-off|=', diff_bc
    end subroutine compare_fsi_flow_sensing

    subroutine compare_restart_magtense()
        real(8) :: xyz_cont(2,3), xyz_res(2,3)
        real(8) :: b_cont(6), b_res(6), pos_err, sens_err

        call read_snap('snap_cont.dat', xyz_cont, b_cont)
        call read_snap('snap_res.dat', xyz_res, b_res)

        pos_err = maxval(abs(xyz_cont - xyz_res))
        sens_err = max(vector_length(b_cont(1:3) - b_res(1:3)), vector_length(b_cont(4:6) - b_res(4:6)))
        if (pos_err > 1.d-12 .or. sens_err > 1.d-12) then
            write(*,*) 'Restart mismatch: pos_err=', pos_err, 'sens_err=', sens_err
            error stop 'MagTense restart failed to match continuous run'
        endif
        write(*,'(A,ES10.3,A,ES10.3)') 'MagTense [restart] passed: pos_err=', pos_err, ', sens_err=', sens_err
    end subroutine compare_restart_magtense

    subroutine test_bad_input(mode_str, mur_str)
        character(len=*), intent(in) :: mode_str, mur_str
        character(len=*), parameter :: mesh = 'tmp_bad_mt_cilia.dat', inflow = 'tmp_bad_mt_inflow.dat'
        integer :: u
        call write_chain_mesh(mesh, 12, 10.d0)
        open(newunit=u, file=inflow, status='replace', action='write')
        write(u,'(A)') 'Parallel'
        write(u,'(A)') '1'
        write(u,'(A)') 'EndParallel'
        write(u,'(A)') 'SolidBody'
        write(u,'(A)') '0.03'
        write(u,'(A)') '1 1'
        write(u,'(A)') '1 1 1 1'
        write(u,'(A)') trim(mesh)
        write(u,'(A)') '3 2 16 2'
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
        write(u,'(A)') 'MagTense'
        write(u,'(A)') trim(mode_str) // ' 1'
        write(u,'(A)') '6 1 1'
        write(u,'(A)') '100.0 1 0 0'
        write(u,'(A)') '1 ' // trim(mur_str)
        write(u,'(A)') 'ENDMagTense'
        close(u)
        call read_solid_files(inflow)
    end subroutine test_bad_input

    subroutine run_two_cilia_fsi(use_mt, interact_mode, self_R, mu_r, nsteps, tag, xyz_tip_all, b_last, &
                                 ckpt_step, resume_from)
        integer, intent(in) :: use_mt, interact_mode, nsteps
        real(8), intent(in) :: self_R, mu_r
        character(len=*), intent(in) :: tag
        real(8), allocatable, intent(out) :: xyz_tip_all(:,:)
        real(8), intent(out) :: b_last(6)
        integer, intent(in), optional :: ckpt_step
        character(len=*), intent(in), optional :: resume_from

        character(len=64) :: run_dir, mesh, inflow
        real(8) :: g(3), dt, t, tc, ts, ti, tf, start_time, t_dummy
        integer :: step, k, is_cont, u, ios, total_steps

        run_dir = 'dir_' // trim(tag)
        if (present(resume_from)) then
            call execute_command_line('rm -rf ' // trim(run_dir) // ' && mkdir -p ' // trim(run_dir) // &
                '/DatInfo ' // trim(run_dir) // '/DatContinue && cp dir_' // trim(resume_from) // &
                '/DatContinue/continue ' // trim(run_dir) // '/DatContinue/continue && cp dir_' // &
                trim(resume_from) // '/DatInfo/MagneticSensor_001.dat ' // trim(run_dir) // &
                '/DatInfo/MagneticSensor_001.dat')
            is_cont = 1
        else
            call execute_command_line('rm -rf ' // trim(run_dir) // ' && mkdir -p ' // trim(run_dir) // &
                '/DatInfo ' // trim(run_dir) // '/DatContinue')
            is_cont = 0
        endif
        if (c_chdir(trim(run_dir) // c_null_char) /= 0_c_int) error stop 'Failed to chdir into run_dir'

        mesh = 'cilia.dat'
        inflow = 'inFlow.dat'
        call write_chain_mesh(mesh, 12, 10.d0)
        call write_two_cilia_inflow(inflow, mesh, is_cont, use_mt, interact_mode, self_R, mu_r)

        g = 0.d0
        step = 0
        start_time = 0.d0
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
        call write_information_titles(m_nGroup)
        call write_magnetic_sensor_titles(flow%isConCmpt)
        call update_volume_force_blocks()
        call tree_set_boundary_conditions_block(blockTreeRoot)
        call calculate_macro_quantities_blocks()

        dt = LBMblks(blockTreeRoot)%dh
        if (flow%isConCmpt == 1) then
            t = start_time * flow%Tref
        else
            step = 0
            t = 0.d0
        endif

        total_steps = nsteps - step
        do k = 1, total_steps
            t = t + dt
            step = step + 1
            LBMblks(:)%blktime = t
            tc = 0.d0; ts = 0.d0; ti = 0.d0; tf = 0.d0
            call tree_collision_streaming_IBM_FEM(blockTreeRoot, tc, ts, ti, tf)
            call calculate_macro_quantities_blocks()
            if (present(ckpt_step)) then
                if (step == ckpt_step) then
                    call write_continue_blocks(step, t / flow%Tref)
                    call execute_command_line('cp DatContinue/continue* DatContinue/continue 2>/dev/null || true')
                endif
            endif
        enddo
        call write_magnetic_sensors(t)

        allocate(xyz_tip_all(2, 3))
        xyz_tip_all(1,:) = VBodies(1)%rbm%xyzful(VBodies(1)%rbm%nND, 1:3)
        xyz_tip_all(2,:) = VBodies(2)%rbm%xyzful(VBodies(2)%rbm%nND, 1:3)

        open(newunit=u, file='./DatInfo/MagneticSensor_001.dat', status='old', action='read')
        read(u,*) ! VARIABLES header
        b_last = 0.d0
        do
            read(u, *, iostat=ios) t_dummy, b_last(1:6)
            if (ios /= 0) exit
        enddo
        close(u)
        if (c_chdir('..' // c_null_char) /= 0_c_int) error stop 'Failed to chdir back to parent dir'
    end subroutine run_two_cilia_fsi

    subroutine write_two_cilia_inflow(path, mesh, is_cont, use_mt, interact_mode, self_R, mu_r)
        character(len=*), intent(in) :: path, mesh
        integer, intent(in) :: is_cont, use_mt, interact_mode
        real(8), intent(in) :: self_R, mu_r
        integer :: u
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') 'Parallel'
        write(u,'(A)') '1'
        write(u,'(A)') 'EndParallel'
        write(u,'(A)') 'FlowCondition'
        write(u,'(I0,A)') is_cont, ' 1'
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
        write(u,'(A)') '49 25 49'
        write(u,'(A)') '0.25 -2 -3 0'
        write(u,'(A)') '101 103 302 302 201 302'
        write(u,'(A)') '0 0 0 0 0 0 0 0 0 0'
        write(u,'(A)') 'ENDFluidBlocks'
        write(u,'(A)') 'SolidBody'
        write(u,'(A)') '0.03'
        write(u,'(A)') '2 1'
        write(u,'(A)') '2 2 1 1'
        write(u,'(A)') trim(mesh)
        write(u,'(A)') '3 2 16 2'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1 1 1'
        write(u,'(A)') '1.2 0.3'
        write(u,'(A)') '200 0.1'
        write(u,'(A)') '0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '2.5 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') '0 0 0'
        write(u,'(A)') 'ENDSolidBody'
        write(u,'(A)') 'MagneticSensor'
        write(u,'(A)') '3 6 1'
        write(u,'(A)') '1.0 1 0 0'
        write(u,'(A)') '1'
        write(u,'(A)') '0.0 0.0 -0.25'
        write(u,'(A)') 'ENDMagneticSensor'
        if (use_mt == 1) then
            write(u,'(A)') 'MagTense'
            write(u,'(I0,A)') interact_mode, ' 1'
            write(u,'(A)') '6 1 1'
            write(u,'(ES14.6,A)') self_R, ' 1 0 0'
            write(u,'(A,F8.4,1X,F8.4,A)') '1 ', mu_r, mu_r, ' 1e-8 100'
            write(u,'(A)') 'ENDMagTense'
        endif
        close(u)
    end subroutine write_two_cilia_inflow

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

end program test_magtense_coupler
