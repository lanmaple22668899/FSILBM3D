! Bridge between FSILBM3D circular VFIFE beams and the vendored MagTense
! pure-Fortran magnetostatics demagnetization-tensor engine.
!
! Supported capabilities:
!   1. Mode-3 MagneticSensor readout: evaluate B(x_s) from finite 3D cylinder
!      (tile_type=1) or prism (tile_type=2) tiles with exact analytical tensors.
!   2. Optional inter-cilia magnetic interaction (interact_mode=0 off, 1 on)
!      with torque and optional Kelvin gradient force (enable_grad_force=1).
!   3. Optional self-consistent demagnetization for hard magnets with recoil
!      permeability (magnet_type=1, mu_r>=1) and constant-mu_r soft-magnetic
!      cilia (magnet_type=3, mu_r>=1).
module MagTenseCoupler
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use TileNComponents, only: MagTile, tileTypeCylPiece, tileTypePrism, tileTypeUniformField, &
                               magnetTypeHard, magnetTypeSoftConstPerm, setupEvaluationPoints
    use DemagFieldGetSolution, only: getFieldFromTiles, getRotationMatrices
    use IterateMagnetSolution, only: iterateMagnetization, selfConsistentFieldConstMurTile, &
                                       getM_SoftConstMur, getM_HardMagnet_1
    use MagParameters, only: MagStateFunction
    use IO_GENERAL, only: io_general_silent
    use VFIFEBeam, only: CircularBeam, make_frame, vector_length, cross_product
    implicit none
    private

    real(8), parameter :: m_pi = acos(-1.d0)

    public :: MagTenseConfig, frame_to_magtense_euler, build_rod_magtense_tiles, &
              solve_magtense_system, evaluate_magtense_sensor_from_tiles, &
              evaluate_rod_magtense_sensor, evaluate_inter_cilia_loads

    type :: MagTenseConfig
        logical :: active = .false.
        integer :: interact_mode = 0        ! 0 = independent cilia, 1 = inter-cilia coupling
        logical :: enable_grad_force = .true.
        integer :: n_tiles = 0              ! 0 = one tile per beam element
        integer :: tile_type = 1            ! 1 = cylinder (tileTypeCylPiece), 2 = prism (tileTypePrism)
        integer :: update_stride = 1        ! update every N LBM steps
        real(8) :: mag_self_R = 0.d0        ! mu0 * Mr^2 / (rho_f * Uref^2) (or B_ref^2 / (mu0 * rho_f * Uref^2) for soft)
        real(8) :: mag_dir(3) = [1.d0, 0.d0, 0.d0]
        integer :: magnet_type = 1          ! 1 = hard, 3 = soft with constant mu_r
        real(8) :: mu_r_ea = 1.d0
        real(8) :: mu_r_oa = 1.d0
        real(8) :: max_err = 1.d-6
        integer :: max_it = 100
    end type MagTenseConfig

contains

    ! Map a right-handed beam frame [e1, e2, e3] (e1 = rod tangent) into MagTense
    ! Euler angles [ax, ay, az] such that rotMatInv = RotX(ax)*RotY(ay)*RotZ(az) = [e2, e3, e1]
    ! (tile local +z axis aligned with e1).
    pure subroutine frame_to_magtense_euler(beam_frame, rot_angles)
        real(8), intent(in) :: beam_frame(3,3)
        real(8), intent(out) :: rot_angles(3)
        real(8) :: q(3,3), sy, ay, cy, ax, az

        q(:,1) = beam_frame(:,2)
        q(:,2) = beam_frame(:,3)
        q(:,3) = beam_frame(:,1)

        sy = max(-1.d0, min(1.d0, q(1,3)))
        ay = asin(sy)
        cy = cos(ay)
        if (cy > 1.d-8) then
            ax = atan2(-q(2,3), q(3,3))
            az = atan2(-q(1,2), q(1,1))
        else
            az = 0.d0
            ax = atan2(q(3,2), q(2,2))
        endif
        rot_angles = [ax, ay, az]
    end subroutine frame_to_magtense_euler

    ! Partition one circular VFIFE rod into contiguous MagTense tiles in dimensionless
    ! coordinates x_tilde = x / Lref.
    subroutine build_rod_magtense_tiles(beam, position, frame, l_ref, n_tiles_req, tile_type, &
                                        magnet_type, mu_r_ea, mu_r_oa, m_rem, mag_dir_local, &
                                        tiles, elem_tile_map, tile_centers, tile_radii, tile_vols)
        type(CircularBeam), intent(in) :: beam
        real(8), intent(in) :: position(:,:), frame(:,:,:)
        real(8), intent(in) :: l_ref, mu_r_ea, mu_r_oa, m_rem, mag_dir_local(3)
        integer, intent(in) :: n_tiles_req, tile_type, magnet_type
        type(MagTile), allocatable, intent(out) :: tiles(:)
        integer, allocatable, intent(out) :: elem_tile_map(:)
        real(8), allocatable, intent(out), optional :: tile_centers(:,:), tile_radii(:), tile_vols(:)

        real(8) :: mhat(3), dir_len, inv_lref, inv_lref3, sum_len, vol_s, len_s, rad_s, side_s
        real(8) :: c_s(3), chord(3), axis(3), avg_e2(3), f_s(3,3), rot_ang(3)
        real(8) :: u_ea(3), u_oa1(3), u_oa2(3), ref_vec(3)
        integer :: nel, n_seg, s, e1, e2, e, n_nodes

        if (.not. allocated(beam%length)) &
            error stop 'Call CircularBeam%initialise before build_rod_magtense_tiles'
        if ((.not. ieee_is_finite(l_ref)) .or. l_ref <= 0.d0) &
            error stop 'MagTense coupler requires finite l_ref > 0'
        if (tile_type /= 1 .and. tile_type /= 2) &
            error stop 'MagTense coupler supports tile_type 1 (cylinder) or 2 (prism)'
        if (magnet_type /= magnetTypeHard .and. magnet_type /= magnetTypeSoftConstPerm) &
            error stop 'MagTense coupler supports magnet_type 1 (hard) or 3 (soft const mu_r)'
        if (mu_r_ea < 1.d0 .or. mu_r_oa < 1.d0) &
            error stop 'MagTense coupler requires mu_r_ea >= 1 and mu_r_oa >= 1'

        dir_len = vector_length(mag_dir_local)
        if ((.not. all(ieee_is_finite(mag_dir_local))) .or. dir_len <= 1.d-12) &
            error stop 'MagTense coupler requires a finite nonzero magnetization direction'
        mhat = mag_dir_local / dir_len

        nel = size(beam%length)
        n_nodes = nel + 1
        if (size(position,1) /= n_nodes .or. size(frame,3) /= n_nodes) &
            error stop 'Array size mismatch in build_rod_magtense_tiles'

        if (n_tiles_req <= 0) then
            n_seg = nel
        else
            n_seg = min(n_tiles_req, nel)
        endif
        inv_lref = 1.d0 / l_ref
        inv_lref3 = inv_lref * inv_lref * inv_lref

        allocate(tiles(n_seg), elem_tile_map(nel))
        if (present(tile_centers)) allocate(tile_centers(n_seg,3))
        if (present(tile_radii)) allocate(tile_radii(n_seg))
        if (present(tile_vols)) allocate(tile_vols(n_seg))

        do s = 1, n_seg
            e1 = ((s - 1) * nel) / n_seg + 1
            e2 = (s * nel) / n_seg
            elem_tile_map(e1:e2) = s

            sum_len = 0.d0
            vol_s = 0.d0
            c_s = 0.d0
            avg_e2 = 0.d0
            do e = e1, e2
                sum_len = sum_len + beam%length(e)
                vol_s = vol_s + (beam%area * beam%length(e)) * inv_lref3
                c_s = c_s + beam%length(e) * (0.5d0 * (position(e,1:3) + position(e+1,1:3)) * inv_lref)
                avg_e2 = avg_e2 + beam%length(e) * (0.5d0 * (frame(:,2,e) + frame(:,2,e+1)))
            enddo
            c_s = c_s / sum_len

            chord = (position(e2 + 1, 1:3) - position(e1, 1:3)) * inv_lref
            len_s = vector_length(chord)
            if (len_s <= 1.d-12) then
                axis = frame(:,1,e1)
                len_s = sum_len * inv_lref
            else
                axis = chord / len_s
            endif
            rad_s = sqrt(vol_s / (m_pi * len_s))

            call make_frame(axis, avg_e2, f_s)
            call frame_to_magtense_euler(f_s, rot_ang)

            u_ea = matmul(f_s, mhat)
            u_ea = u_ea / vector_length(u_ea)
            if (abs(u_ea(1)) < 0.9d0) then
                ref_vec = [1.d0, 0.d0, 0.d0]
            else
                ref_vec = [0.d0, 1.d0, 0.d0]
            endif
            u_oa1 = ref_vec - dot_product(ref_vec, u_ea) * u_ea
            u_oa1 = u_oa1 / vector_length(u_oa1)
            u_oa2 = cross_product(u_ea, u_oa1)
            u_oa2 = u_oa2 / vector_length(u_oa2)

            tiles(s)%offset = c_s
            tiles(s)%rotAngles = rot_ang
            tiles(s)%u_ea = u_ea
            tiles(s)%u_oa1 = u_oa1
            tiles(s)%u_oa2 = u_oa2
            tiles(s)%mu_r_ea = mu_r_ea
            tiles(s)%mu_r_oa = mu_r_oa
            tiles(s)%Mrem = m_rem
            tiles(s)%magnetType = magnet_type
            tiles(s)%stateFunctionIndex = 1
            tiles(s)%includeInIteration = 1
            tiles(s)%exploitSymmetry = 0
            tiles(s)%excludeFromSummation = .false.
            tiles(s)%symmetryOps = [1.d0, 1.d0, 1.d0]
            tiles(s)%Mrel = 0.d0

            if (tile_type == 1) then
                tiles(s)%tileType = tileTypeCylPiece
                tiles(s)%r0 = 0.5d0 * rad_s
                tiles(s)%dr = rad_s
                tiles(s)%theta0 = m_pi
                tiles(s)%dtheta = 2.d0 * m_pi
                tiles(s)%z0 = 0.d0
                tiles(s)%dz = len_s
                call setupEvaluationPoints(tiles(s))
            else
                tiles(s)%tileType = tileTypePrism
                side_s = sqrt(m_pi) * rad_s
                tiles(s)%a = side_s
                tiles(s)%b = side_s
                tiles(s)%c = len_s
                tiles(s)%r0 = 0.d0
                tiles(s)%dr = 0.d0
                tiles(s)%theta0 = 0.d0
                tiles(s)%dtheta = 0.d0
                tiles(s)%z0 = 0.d0
                tiles(s)%dz = 0.d0
            endif

            if (magnet_type == magnetTypeHard) then
                tiles(s)%M = m_rem * u_ea
            else
                tiles(s)%M = 0.d0
            endif

            if (present(tile_centers)) tile_centers(s,:) = c_s
            if (present(tile_radii)) tile_radii(s) = rad_s
            if (present(tile_vols)) tile_vols(s) = vol_s
        enddo
    end subroutine build_rod_magtense_tiles

    ! Solve self-consistent magnetization for an array of tiles (already populated with
    ! geometry, material type, and initial M). Supports both uniform external H_app
    ! (via MagTense iterateMagnetization) and per-tile external H_app (via exact 3x3
    ! self-consistent updates calling MagTense getFieldFromTiles).
    subroutine solve_magtense_system(tiles, n_tiles, h_app_tiles, max_err, max_it)
        integer, intent(in) :: n_tiles, max_it
        type(MagTile), intent(inout) :: tiles(n_tiles)
        real(8), intent(in) :: h_app_tiles(n_tiles, 3), max_err

        type(MagTile), allocatable :: work_tiles(:)
        type(MagStateFunction) :: dummy_stf(1)
        real(8), allocatable :: h_cur(:,:), h_old(:,:), m_norm(:), m_norm_old(:), err_val(:)
        real(8), allocatable :: n_self(:,:,:,:)
        real(8) :: pts(1,3), h_tmp(1,3), h_ref(3), h_diff, err, lambda, max_diff(4)
        logical :: need_iter, uniform_h, has_h_app, l_ch
        integer :: i, cnt, lam_cnt

        io_general_silent = .true.
        need_iter = .false.
        do i = 1, n_tiles
            if (tiles(i)%magnetType == magnetTypeSoftConstPerm) need_iter = .true.
            if (abs(tiles(i)%mu_r_ea - 1.d0) > 1.d-12 .or. abs(tiles(i)%mu_r_oa - 1.d0) > 1.d-12) &
                need_iter = .true.
        enddo
        if (.not. need_iter) then
            do i = 1, n_tiles
                if (tiles(i)%magnetType == magnetTypeHard) then
                    tiles(i)%M = tiles(i)%Mrem * tiles(i)%u_ea
                else
                    tiles(i)%M = 0.d0
                endif
            enddo
            return
        endif

        h_ref = h_app_tiles(1,:)
        uniform_h = .true.
        do i = 2, n_tiles
            h_diff = vector_length(h_app_tiles(i,:) - h_ref)
            if (h_diff > 1.d-12 * max(1.d0, vector_length(h_ref))) then
                uniform_h = .false.
                exit
            endif
        enddo
        has_h_app = (vector_length(h_ref) > 0.d0)

        if (uniform_h) then
            if (has_h_app) then
                allocate(work_tiles(n_tiles + 1))
                work_tiles(1:n_tiles) = tiles(1:n_tiles)
                work_tiles(n_tiles + 1)%tileType = tileTypeUniformField
                work_tiles(n_tiles + 1)%magnetType = magnetTypeHard
                work_tiles(n_tiles + 1)%includeInIteration = 0
                work_tiles(n_tiles + 1)%excludeFromSummation = .false.
                work_tiles(n_tiles + 1)%M = h_ref
                call iterateMagnetization(work_tiles, n_tiles + 1, dummy_stf, 1, 300.d0, max_err, max_it, 0.d0)
                tiles(1:n_tiles) = work_tiles(1:n_tiles)
                deallocate(work_tiles)
            else
                call iterateMagnetization(tiles, n_tiles, dummy_stf, 1, 300.d0, max_err, max_it, 0.d0)
            endif
            return
        endif

        ! Non-uniform per-tile external field (e.g. phase gradient or spatial gradient)
        allocate(h_cur(n_tiles,3), h_old(n_tiles,3), m_norm(n_tiles), m_norm_old(n_tiles), err_val(n_tiles))
        h_cur = 0.d0
        h_old = 0.d0
        m_norm = 0.d0
        m_norm_old = 0.d0
        max_diff = 0.d0
        lambda = 1.d0
        lam_cnt = 1

        do i = 1, n_tiles
            if (tiles(i)%magnetType == magnetTypeHard) then
                tiles(i)%M = tiles(i)%Mrem * tiles(i)%u_ea
            else
                tiles(i)%M = 0.d0
            endif
            m_norm(i) = vector_length(tiles(i)%M)
        enddo

        do cnt = 1, max_it + 2
            m_norm_old = m_norm
            if (cnt > 1) then
                do i = 1, n_tiles
                    if (tiles(i)%magnetType == magnetTypeHard) then
                        call getM_HardMagnet_1(h_cur(i,:), tiles(i))
                    else
                        call getM_SoftConstMur(tiles(i), h_cur(i,:))
                    endif
                    m_norm(i) = vector_length(tiles(i)%M)
                enddo
            endif

            h_old = h_cur
            do i = 1, n_tiles
                if (tiles(i)%tileType == tileTypeCylPiece) then
                    if (.not. allocated(tiles(i)%H_ave_pts)) call setupEvaluationPoints(tiles(i))
                    pts(1,:) = tiles(i)%H_ave_pts(1,:)
                else
                    pts(1,:) = tiles(i)%offset
                endif

                if (tiles(i)%magnetType == magnetTypeSoftConstPerm) then
                    tiles(i)%excludeFromSummation = .true.
                    if (allocated(n_self)) deallocate(n_self)
                    call getFieldFromTiles(tiles, h_tmp, pts, n_tiles, 1, n_self)
                    h_tmp(1,:) = h_tmp(1,:) + h_app_tiles(i,:)
                    call selfConsistentFieldConstMurTile(h_tmp(1,:), n_self(i,1,:,:), tiles(i))
                    tiles(i)%excludeFromSummation = .false.
                else
                    call getFieldFromTiles(tiles, h_tmp, pts, n_tiles, 1)
                    h_tmp(1,:) = h_tmp(1,:) + h_app_tiles(i,:)
                endif
                h_cur(i,:) = h_old(i,:) + lambda * (h_tmp(1,:) - h_old(i,:))
            enddo

            if (cnt > 2) then
                err_val = 0.d0
                do i = 1, n_tiles
                    if (m_norm_old(i) > 0.d0) then
                        err_val(i) = abs(m_norm(i) - m_norm_old(i)) / m_norm_old(i)
                    endif
                    tiles(i)%Mrel = err_val(i)
                enddo
                err = maxval(err_val)
                max_diff = cshift(max_diff, 1)
                max_diff(1) = err
                if (err < max_err * lambda) exit
                if (cnt > 4 .and. lam_cnt > 4) then
                    l_ch = .false.
                    if ((max_diff(1) > max_diff(2) .and. max_diff(2) < max_diff(3) .and. max_diff(3) > max_diff(4)) .or. &
                        (max_diff(4) > max_diff(3) .and. max_diff(3) > max_diff(2) .and. max_diff(2) > max_diff(1)) .or. &
                        (max_diff(4) > max_diff(3) .and. max_diff(3) > max_diff(2) .and. max_diff(2) < max_diff(1))) then
                        lambda = lambda * 0.5d0
                        l_ch = .true.
                    endif
                    if (l_ch) lam_cnt = 1
                endif
                lam_cnt = lam_cnt + 1
            endif
        enddo

        if (allocated(n_self)) deallocate(n_self)
        deallocate(h_cur, h_old, m_norm, m_norm_old, err_val)
    end subroutine solve_magtense_system

    ! Evaluate 3-axis sensor field B_sensor from an array of already-solved MagTense tiles.
    subroutine evaluate_magtense_sensor_from_tiles(tiles, n_tiles, l_ref, b_scale, sensor_pos, sensor_axes, b_sensor)
        integer, intent(in) :: n_tiles
        type(MagTile), intent(inout) :: tiles(n_tiles)
        real(8), intent(in) :: l_ref, b_scale, sensor_pos(3), sensor_axes(3,3)
        real(8), intent(out) :: b_sensor(3)
        real(8) :: pts(1,3), h_out(1,3)
        logical :: saved_excl(n_tiles)
        integer :: i

        if ((.not. ieee_is_finite(l_ref)) .or. l_ref <= 0.d0) &
            error stop 'MagTense sensor requires finite l_ref > 0'
        if ((.not. ieee_is_finite(b_scale)) .or. b_scale < 0.d0) &
            error stop 'MagTense sensor b_scale must be finite and nonnegative'

        do i = 1, n_tiles
            saved_excl(i) = tiles(i)%excludeFromSummation
            if (tiles(i)%tileType >= 100) tiles(i)%excludeFromSummation = .true.
        enddo

        pts(1,:) = sensor_pos / l_ref
        h_out = 0.d0
        call getFieldFromTiles(tiles, h_out, pts, n_tiles, 1)

        do i = 1, n_tiles
            tiles(i)%excludeFromSummation = saved_excl(i)
        enddo

        if (.not. all(ieee_is_finite(h_out(1,:)))) &
            error stop 'Nonfinite MagTense sensor field evaluation'
        b_sensor = matmul(transpose(sensor_axes), b_scale * h_out(1,:))
    end subroutine evaluate_magtense_sensor_from_tiles

    ! Convenience single-rod Mode-3 sensor readout (used by standalone solid_driver or
    ! passive hard-magnet sensing when global MagTense block is absent).
    subroutine evaluate_rod_magtense_sensor(beam, position, frame, l_ref, b_scale, mag_dir_local, &
                                            n_tiles_req, tile_type, sensor_pos, sensor_axes, b_sensor, &
                                            magnet_type, mu_r_ea, mu_r_oa, h_app, max_err, max_it)
        type(CircularBeam), intent(in) :: beam
        real(8), intent(in) :: position(:,:), frame(:,:,:), l_ref, b_scale, mag_dir_local(3)
        real(8), intent(in) :: sensor_pos(3), sensor_axes(3,3)
        integer, intent(in) :: n_tiles_req, tile_type
        real(8), intent(out) :: b_sensor(3)
        integer, intent(in), optional :: magnet_type, max_it
        real(8), intent(in), optional :: mu_r_ea, mu_r_oa, h_app(3), max_err

        type(MagTile), allocatable :: tiles(:)
        integer, allocatable :: elem_map(:)
        real(8), allocatable :: h_app_tiles(:,:)
        integer :: mt, mit, n_seg
        real(8) :: mr_e, mr_o, merr, mrem
        real(8) :: h_ext(3)

        mt = magnetTypeHard
        if (present(magnet_type)) mt = magnet_type
        mr_e = 1.d0
        if (present(mu_r_ea)) mr_e = mu_r_ea
        mr_o = 1.d0
        if (present(mu_r_oa)) mr_o = mu_r_oa
        merr = 1.d-6
        if (present(max_err)) merr = max_err
        mit = 100
        if (present(max_it)) mit = max_it
        h_ext = 0.d0
        if (present(h_app)) h_ext = h_app
        mrem = merge(1.d0, 0.d0, mt == magnetTypeHard)

        call build_rod_magtense_tiles(beam, position, frame, l_ref, n_tiles_req, tile_type, &
            mt, mr_e, mr_o, mrem, mag_dir_local, tiles, elem_map)
        n_seg = size(tiles)
        if (mt == magnetTypeSoftConstPerm .or. abs(mr_e - 1.d0) > 1.d-12 .or. abs(mr_o - 1.d0) > 1.d-12) then
            allocate(h_app_tiles(n_seg, 3))
            h_app_tiles(:,1) = h_ext(1)
            h_app_tiles(:,2) = h_ext(2)
            h_app_tiles(:,3) = h_ext(3)
            call solve_magtense_system(tiles, n_seg, h_app_tiles, merr, mit)
            deallocate(h_app_tiles)
        endif
        call evaluate_magtense_sensor_from_tiles(tiles, n_seg, l_ref, b_scale, sensor_pos, sensor_axes, b_sensor)
        deallocate(tiles, elem_map)
    end subroutine evaluate_rod_magtense_sensor

    ! Compute inter-cilia field and optional Kelvin gradient at every tile of cilium idx
    ! excluding all tiles of cilium idx itself.
    subroutine evaluate_inter_cilia_loads(tiles, n_total, t_start, t_end, tile_centers, tile_radii, &
                                          l_ref, enable_grad, b_inter, grad_b_inter)
        integer, intent(in) :: n_total, t_start, t_end
        type(MagTile), intent(inout) :: tiles(n_total)
        real(8), intent(in) :: tile_centers(:,:), tile_radii(:), l_ref
        logical, intent(in) :: enable_grad
        real(8), intent(out) :: b_inter(:,:), grad_b_inter(:,:,:)

        real(8), allocatable :: pts(:,:), h_out(:,:)
        real(8) :: delta_s, inv_2d_phys
        integer :: n_seg, n_eval, s, base, j

        n_seg = size(tile_centers, 1)
        if (size(tile_radii) < n_seg .or. size(b_inter, 1) < n_seg .or. size(grad_b_inter, 3) < n_seg) &
            error stop 'Buffer size mismatch in evaluate_inter_cilia_loads'
        if (enable_grad) then
            n_eval = 7 * n_seg
        else
            n_eval = n_seg
        endif
        allocate(pts(n_eval, 3), h_out(n_eval, 3))

        do s = 1, n_seg
            if (enable_grad) then
                base = (s - 1) * 7 + 1
                delta_s = max(1.d-4, 0.02d0 * tile_radii(s))
                pts(base,:) = tile_centers(s,:)
                do j = 1, 3
                    pts(base + 2*j - 1,:) = tile_centers(s,:)
                    pts(base + 2*j - 1, j) = pts(base + 2*j - 1, j) + delta_s
                    pts(base + 2*j,:) = tile_centers(s,:)
                    pts(base + 2*j, j) = pts(base + 2*j, j) - delta_s
                enddo
            else
                pts(s,:) = tile_centers(s,:)
            endif
        enddo

        tiles(t_start:t_end)%excludeFromSummation = .true.
        h_out = 0.d0
        call getFieldFromTiles(tiles, h_out, pts, n_total, n_eval)
        tiles(t_start:t_end)%excludeFromSummation = .false.

        grad_b_inter = 0.d0
        do s = 1, n_seg
            if (enable_grad) then
                base = (s - 1) * 7 + 1
                delta_s = max(1.d-4, 0.02d0 * tile_radii(s))
                inv_2d_phys = 1.d0 / (2.d0 * delta_s * l_ref)
                b_inter(s,:) = h_out(base,:)
                do j = 1, 3
                    grad_b_inter(:, j, s) = (h_out(base + 2*j - 1, :) - h_out(base + 2*j, :)) * inv_2d_phys
                enddo
            else
                b_inter(s,:) = h_out(s,:)
            endif
        enddo
        where (b_inter == 0.d0) b_inter = 0.d0
        where (grad_b_inter == 0.d0) grad_b_inter = 0.d0

        deallocate(pts, h_out)
    end subroutine evaluate_inter_cilia_loads

end module MagTenseCoupler
