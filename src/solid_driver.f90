! Standalone VFIFE solid-only driver linking only VFIFEBeam.o and SolidSolver.o
! (zero fluid, LBM, or IBM dependencies).
program solid_driver
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use SolidSolver, only: BeamSolver, BodyModelVFIFE, Set_SolidSolver_Params
    use VFIFEBeam, only: evaluate_magnetic_loads, vector_length
    implicit none

    character(len=40) :: mesh_file = 'cilia.dat'
    character(len=128) :: config_file = '', history_file = 'solid_history.dat', tecplot_file = ''
    real(8) :: Lref = 0.d0, Uref = 0.02d0, denIn = 1.d0
    real(8) :: denR = 1.2d0, psR = 0.3d0, EmR = 20000.d0, tcR = 0.1d0
    real(8) :: dampK = 0.d0, dampM = 0.d0
    real(8) :: XYZo(3) = 0.d0, AoAo(3) = 0.d0
    real(8) :: dt = 0.0625d0
    integer :: nsteps = 20, output_every = 1
    real(8) :: gravity(3) = 0.d0
    real(8) :: tip_force(3) = 0.d0, tip_moment(3) = 0.d0
    real(8) :: uniform_force(3) = 0.d0, uniform_moment(3) = 0.d0
    real(8) :: magR = 0.d0, mag_dir(3) = [1.d0, 0.d0, 0.d0]
    real(8) :: B_const(3) = 0.d0, B_cos(3) = 0.d0, B_sin(3) = 0.d0
    real(8) :: B_freq = 0.d0, B_phase = 0.d0
    integer :: sensor_mode = 0, sensor_rings = 8, sensor_azimuth = 256
    real(8) :: sensor_Bscale = 1.d0, sensor_mag_dir(3) = [1.d0, 0.d0, 0.d0]
    real(8) :: sensor_pos(3) = [0.d0, 0.d0, -0.25d0]
    real(8) :: sensor_axes(3,3) = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
    character(len=128) :: sensor_file = ''
    integer :: dipole_mode = 0, dipole_rings = 8, dipole_azimuth = 256
    real(8) :: dipole_scale = 0.d0, dipole_mag_dir(3) = 0.d0
    character(len=128) :: dipole_file = ''
    real(8) :: b_base(3) = 0.d0, b_cur(3) = 0.d0
    integer :: sens_unit, dip_unit
    logical :: write_sens, write_dip
    character(len=8) :: step_tag
    character(len=24) :: l_str, s_str

    real(8), parameter :: zeros(3) = 0.d0
    type(BeamSolver) :: beam
    real(8) :: nAsfac, nLchod, uMax, diameter, Aref, Fref, time, e_tot
    integer :: cfg_unit, hist_unit, tec_unit, ios, step
    logical :: has_config, write_hist, write_tec

    namelist /solid_run/ mesh_file, Lref, Uref, denIn, denR, psR, EmR, tcR, &
        dampK, dampM, XYZo, AoAo, dt, nsteps, output_every, gravity, &
        tip_force, tip_moment, uniform_force, uniform_moment, &
        magR, mag_dir, B_const, B_cos, B_sin, B_freq, B_phase, &
        sensor_mode, sensor_rings, sensor_azimuth, sensor_Bscale, sensor_mag_dir, &
        sensor_pos, sensor_axes, sensor_file, &
        dipole_mode, dipole_rings, dipole_azimuth, dipole_scale, dipole_mag_dir, dipole_file, &
        history_file, tecplot_file

    ! Read optional namelist configuration from CLI argument or default solid.nml.
    call get_command_argument(1, config_file, status=ios)
    if (ios == 0 .and. len_trim(config_file) > 0) then
        open(newunit=cfg_unit, file=trim(config_file), status='old', action='read', iostat=ios)
        if (ios /= 0) error stop 'Cannot open configuration file specified on command line'
        read(cfg_unit, nml=solid_run, iostat=ios)
        close(cfg_unit)
        if (ios /= 0) error stop 'Failed to read namelist /solid_run/ from configuration file'
    else
        inquire(file='solid.nml', exist=has_config)
        if (has_config) then
            open(newunit=cfg_unit, file='solid.nml', status='old', action='read', iostat=ios)
            if (ios /= 0) error stop 'Cannot open solid.nml'
            read(cfg_unit, nml=solid_run, iostat=ios)
            close(cfg_unit)
            if (ios /= 0) error stop 'Failed to read namelist /solid_run/ from solid.nml'
        endif
    endif

    if (dt <= 0.d0 .or. nsteps < 0 .or. output_every < 1) &
        error stop 'Invalid time-stepping parameters: require dt>0, nsteps>=0, output_every>=1'
    if ((.not. ieee_is_finite(magR)) .or. magR < 0.d0) &
        error stop 'magR must be finite and nonnegative'
    if (sensor_mode == 1 .or. sensor_mode == 2) then
        if ((.not. ieee_is_finite(sensor_Bscale)) .or. sensor_Bscale <= 0.d0) &
            error stop 'sensor_Bscale must be finite and positive'
        if ((.not. all(ieee_is_finite(sensor_mag_dir))) .or. &
            (.not. all(ieee_is_finite(sensor_pos))) .or. &
            (.not. all(ieee_is_finite(sensor_axes)))) &
            error stop 'sensor_mag_dir, sensor_pos, and sensor_axes must be finite'
    endif

    ! Configure and initialise standalone VFIFE circular beam solver.
    call Set_SolidSolver_Params(dampK, dampM)
    beam%circular_section = .true.
    call beam%SetSolver(mesh_file, BodyModelVFIFE, [1, 1, 1, 1, 1, 1], &
        denR, EmR, psR, tcR, 0.d0, 0.d0, &
        zeros, XYZo, zeros, zeros, AoAo, zeros, zeros)
    call beam%SetMagnetic(magR, mag_dir, B_const, B_cos, B_sin, B_freq, B_phase)
    call beam%Allocate_solid(nAsfac, nLchod)
    if (Lref <= 0.d0) Lref = nLchod
    uMax = 0.d0
    call beam%calculate_angle_material(Lref, Uref, denIn, uMax, [Uref, 0.d0, 0.d0], diameter)
    call beam%Initialise(0.d0, gravity)

    Aref = Uref**2 / Lref
    Fref = 0.5d0 * denIn * Uref**2 * (diameter * Lref)

    write(*,'(A)') '========================================================='
    write(*,'(A,A)') 'Standalone VFIFE solid driver | mesh = ', trim(adjustl(mesh_file))
    write(*,'(A,I0,A,I0,A,ES12.4,A,ES12.4)') 'nND = ', beam%nND, ', nEL = ', beam%nEL, &
        ', Lref = ', Lref, ', D = ', diameter
    write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') 'E = ', beam%prop(1,1), &
        ', G = ', beam%prop(1,2), ', rho = ', beam%prop(1,4)
    write(*,'(A,ES12.4,A,ES12.4,A,I0)') 'vfife max_step = ', beam%vfife%max_step, &
        ', dt = ', dt, ', nsteps = ', nsteps
    if (beam%mag%active) then
        write(*,'(A,ES12.4,A,3F7.3,A,2ES12.4)') 'Magnetic active: magR = ', magR, &
            ', dir = ', mag_dir, ', B_freq/phase = ', B_freq, B_phase
    endif
    write(*,'(A)') '========================================================='

    write_hist = (len_trim(history_file) > 0)
    write_tec = (len_trim(tecplot_file) > 0)
    write_sens = ((sensor_mode == 1 .or. sensor_mode == 2) .and. len_trim(sensor_file) > 0)
    write_dip = (len_trim(dipole_file) > 0)
    if (write_dip) then
        if (dipole_mode == 0) then
            if (sensor_mode == 1 .or. sensor_mode == 2) then
                dipole_mode = sensor_mode
                dipole_rings = sensor_rings
                dipole_azimuth = sensor_azimuth
            else
                error stop 'dipole_mode=0 requires sensor_mode=1 or 2; set dipole_mode explicitly'
            endif
        elseif (dipole_mode /= 1 .and. dipole_mode /= 2) then
            error stop 'dipole_mode must be 0 (inherit), 1 (point), or 2 (section rings)'
        endif
        if (dipole_mode == 2 .and. (dipole_rings < 1 .or. dipole_azimuth < 3)) &
            error stop 'dipole_mode=2 requires dipole_rings >= 1 and dipole_azimuth >= 3'
        if ((.not. ieee_is_finite(dipole_scale)) .or. dipole_scale < 0.d0) &
            error stop 'dipole_scale must be finite and nonnegative (use 0 to inherit)'
        if (dipole_scale == 0.d0) then
            if (sensor_mode == 1 .or. sensor_mode == 2) then
                dipole_scale = sensor_Bscale
            else
                dipole_scale = 1.d0
            endif
        endif
        if (.not. all(ieee_is_finite(dipole_mag_dir))) &
            error stop 'dipole_mag_dir must be finite'
        if (vector_length(dipole_mag_dir) <= 1.d-12) then
            if (sensor_mode == 1 .or. sensor_mode == 2) then
                dipole_mag_dir = sensor_mag_dir
            else
                dipole_mag_dir = mag_dir
            endif
        endif
        if (.not. all(ieee_is_finite(dipole_mag_dir)) .or. vector_length(dipole_mag_dir) <= 1.d-12) &
            error stop 'dipole_mag_dir must be finite and nonzero'
        write(l_str, '(ES24.16)') Lref
        write(s_str, '(ES24.16)') dipole_scale
        open(newunit=dip_unit, file=trim(dipole_file), status='replace', action='write')
        if (dipole_mode == 1) then
            write(dip_unit,'(A,A,A,A,A)') 'TITLE = "MagneticDipoles mode=1 Lref=', trim(adjustl(l_str)), &
                ' m_scale=', trim(adjustl(s_str)), ' m_pt=m_scale*V_i/Lref^3"'
        else
            write(dip_unit,'(A,I0,A,I0,A,A,A,A,A)') 'TITLE = "MagneticDipoles mode=2 q=', dipole_rings, &
                ' P=', dipole_azimuth, ' Lref=', trim(adjustl(l_str)), &
                ' m_scale=', trim(adjustl(s_str)), ' m_pt=(w_k/P)*m_scale*V_i/Lref^3"'
        endif
        write(dip_unit,'(A)') 'VARIABLES = "node_id" "ring_id" "x" "y" "z" "mx_hat" "my_hat" "mz_hat" ' // &
            '"r_ring" "n_pts" "m_pt" "e2x" "e2y" "e2z" "e3x" "e3y" "e3z"'
        call beam%vfife%write_magnetic_dipoles(dip_unit, 'dipoles_step_00000000', &
            beam%xyzful, beam%triad_nn, Lref, dipole_scale, dipole_mag_dir, &
            dipole_mode, dipole_rings, dipole_azimuth)
    endif
    if (write_sens) then
        call beam%vfife%evaluate_sensor_field(beam%xyzful, beam%triad_nn, sensor_Bscale, sensor_mag_dir, &
            sensor_mode, sensor_rings, sensor_azimuth, sensor_pos, sensor_axes, b_base)
        open(newunit=sens_unit, file=trim(sensor_file), status='replace', action='write')
        write(sens_unit,'(A)') '# step time Bx By Bz dBx dBy dBz'
        write(sens_unit,'(I8,1X,7ES22.12)') 0, 0.d0, b_base(1:3), 0.d0, 0.d0, 0.d0
    endif
    if (write_hist) then
        open(newunit=hist_unit, file=trim(history_file), status='replace', action='write')
        write(hist_unit,'(A)') '# step time tip_x tip_y tip_z tip_vx tip_vy tip_vz ' // &
            'tip_rx tip_ry tip_rz E_stretch E_bend E_kin E_total'
        call write_history_row(hist_unit, 0, 0.d0, beam, e_tot)
    else
        call compute_energy(beam, 0.d0, e_tot)
    endif
    if (write_tec) then
        open(newunit=tec_unit, file=trim(tecplot_file), status='replace', action='write')
        write(tec_unit,'(A)') 'TITLE = "Standalone VFIFE Solid"'
        write(tec_unit,'(A)') 'VARIABLES = "x" "y" "z" "u" "v" "w" "ax" "ay" "az" ' // &
            '"fxi" "fyi" "fzi" "fxr" "fyr" "fzr"'
        call beam%write_solid(Lref, Uref, Aref, Fref, 1, tec_unit)
    endif

    ! Time integration loop with external-load hook (no fluid/LBM calls).
    do step = 1, nsteps
        time = dble(step) * dt
        call apply_external_loads(beam, time, tip_force, tip_moment, uniform_force, uniform_moment)
        call beam%structure(1, time, 1, dt, dt)
        if (mod(step, output_every) == 0 .or. step == nsteps) then
            if (write_hist) then
                call write_history_row(hist_unit, step, time, beam, e_tot)
            elseif (step == nsteps) then
                call compute_energy(beam, time, e_tot)
            endif
            if (write_tec) call beam%write_solid(Lref, Uref, Aref, Fref, 1, tec_unit)
            if (write_sens) then
                call beam%vfife%evaluate_sensor_field(beam%xyzful, beam%triad_nn, sensor_Bscale, sensor_mag_dir, &
                    sensor_mode, sensor_rings, sensor_azimuth, sensor_pos, sensor_axes, b_cur)
                write(sens_unit,'(I8,1X,7ES22.12)') step, time, b_cur(1:3), b_cur(1:3) - b_base(1:3)
            endif
            if (write_dip) then
                write(step_tag, '(I8.8)') step
                call beam%vfife%write_magnetic_dipoles(dip_unit, 'dipoles_step_'//step_tag, &
                    beam%xyzful, beam%triad_nn, Lref, dipole_scale, dipole_mag_dir, &
                    dipole_mode, dipole_rings, dipole_azimuth)
            endif
        endif
    enddo

    if (write_hist) close(hist_unit)
    if (write_tec) close(tec_unit)
    if (write_sens) close(sens_unit)
    if (write_dip) close(dip_unit)

    write(*,'(A,I0,A,ES12.4,A,3ES14.6,A,ES14.6)') 'Done: step=', nsteps, ', time=', dble(nsteps)*dt, &
        ', tip=', beam%xyzful(beam%nND,1:3), ', E_total=', e_tot

contains

    subroutine apply_external_loads(solver, t, tip_f, tip_m, unif_f, unif_m)
        ! Plug-in point for magnetic dipole torques/forces, virtual sensors,
        ! analytical fluid drag, or time-varying load replay.
        type(BeamSolver), intent(inout) :: solver
        real(8), intent(in) :: t, tip_f(3), tip_m(3), unif_f(3), unif_m(3)
        real(8) :: half_len
        integer :: e

        solver%extful = 0.d0
        if (t < 0.d0) return
        if (any(unif_f /= 0.d0) .or. any(unif_m /= 0.d0)) then
            do e = 1, solver%nEL
                half_len = 0.5d0 * solver%vfife%length(e)
                solver%extful(e,1:3)   = solver%extful(e,1:3)   + half_len * unif_f
                solver%extful(e+1,1:3) = solver%extful(e+1,1:3) + half_len * unif_f
                solver%extful(e,4:6)   = solver%extful(e,4:6)   + half_len * unif_m
                solver%extful(e+1,4:6) = solver%extful(e+1,4:6) + half_len * unif_m
            enddo
        endif
        solver%extful(solver%nND,1:3) = solver%extful(solver%nND,1:3) + tip_f
        solver%extful(solver%nND,4:6) = solver%extful(solver%nND,4:6) + tip_m
    end subroutine apply_external_loads

    subroutine compute_energy(solver, t, total_energy, strain_energy, kinetic_energy)
        type(BeamSolver), intent(in) :: solver
        real(8), intent(in) :: t
        real(8), intent(out) :: total_energy
        real(8), intent(out), optional :: strain_energy(2), kinetic_energy
        real(8) :: internal(solver%nND,6), mag_load(solver%nND,6), es(2), e_kin, e_mag, omega_local(3)
        integer :: i

        call solver%vfife%internal_loads(solver%xyzful, solver%triad_nn, internal, es)
        e_kin = 0.5d0 * sum(solver%mssful(:,1:3) * solver%velful(:,1:3)**2)
        do i = 1, solver%nND
            omega_local = matmul(transpose(solver%triad_nn(:,:,i)), solver%velful(i,4:6))
            e_kin = e_kin + 0.5d0 * sum(solver%mssful(i,4:6) * omega_local**2)
        enddo
        e_mag = 0.d0
        if (solver%mag%active) call evaluate_magnetic_loads(solver%mag, t, solver%xyzful, solver%triad_nn, mag_load, e_mag)
        if (present(strain_energy)) strain_energy = es
        if (present(kinetic_energy)) kinetic_energy = e_kin
        total_energy = es(1) + es(2) + e_kin + e_mag
    end subroutine compute_energy

    subroutine write_history_row(unit_id, step_idx, t, solver, total_energy)
        integer, intent(in) :: unit_id, step_idx
        real(8), intent(in) :: t
        type(BeamSolver), intent(in) :: solver
        real(8), intent(out) :: total_energy
        real(8) :: es(2), e_kin
        integer :: tip

        tip = solver%nND
        call compute_energy(solver, t, total_energy, es, e_kin)
        write(unit_id,'(I8,1X,14ES20.11)') step_idx, t, &
            solver%xyzful(tip,1:3), solver%velful(tip,1:3), solver%xyzful(tip,4:6), &
            es(1), es(2), e_kin, total_energy
    end subroutine write_history_row

end program solid_driver
