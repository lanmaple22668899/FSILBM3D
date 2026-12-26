! Elastic 3D circular beam using VFIFE point equations and virtual reverse motion.
! The element law uses total corotated deformation and a small-strain Euler-Bernoulli section,
! with optional corotated Kelvin-Voigt stiffness-proportional damping (damp_k)
! and optional body-attached hard-magnetic dipole moments driven by a 3D external field.
module VFIFEBeam
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: CircularBeam, SubstepImpedance, MagneticDipole, cross_product, vector_length, &
              make_frame, orthonormalise_frame, rotation_vector, magnetic_field_at, evaluate_magnetic_loads, &
              concentric_ring_weights, evaluate_rod_sensor_field, write_rod_magnetic_dipoles, &
              set_mutual_magnetic, clear_mutual_magnetic, update_external_moment_from_tiles

    type :: CircularBeam
        real(8) :: area, second_moment, young, shear, density, max_step, largest_eigen
        real(8), allocatable :: length(:)
    contains
        procedure :: initialise
        procedure :: initialise_magnetic
        procedure :: set_mutual_magnetic
        procedure :: update_external_moment_from_tiles
        procedure :: internal_loads
        procedure :: advance
        procedure :: evaluate_sensor_field => evaluate_rod_sensor_field
        procedure :: write_magnetic_dipoles => write_rod_magnetic_dipoles
    end type CircularBeam

    type :: MagneticDipole
        logical :: active = .false.
        real(8), allocatable :: moment_local(:,:) ! (nND, 3), torque scale per unit dimensionless B
        real(8) :: b_const(3) = 0.d0
        real(8) :: b_cos(3)   = 0.d0
        real(8) :: b_sin(3)   = 0.d0
        real(8) :: freq       = 0.d0
        real(8) :: phase      = 0.d0              ! radians
        real(8) :: grad_b(3,3) = 0.d0             ! optional dB_i / dx_j (dimensionless B per length)
        real(8) :: grad_ref(3) = 0.d0
        logical :: has_gradient = .false.
        logical :: has_mutual = .false.
        logical :: has_mutual_grad = .false.
        real(8), allocatable :: mutual_moment_local(:,:) ! (nND, 3), scaled by mag_self_stress * V_i
        real(8), allocatable :: b_mutual(:,:)            ! (nND, 3), dimensionless inter-cilia H/M_ref
        real(8), allocatable :: grad_b_mutual(:,:,:)     ! (3, 3, nND), d(b_mutual_i)/dx_j (1/length)
    end type MagneticDipole

    type :: SubstepImpedance
        logical :: active = .false.
        real(8) :: time_accum = 0.d0
        real(8), allocatable :: c_a0(:)
        real(8), allocatable :: c_s2(:)
        real(8), allocatable :: ring_normal(:,:)
        real(8), allocatable :: inv_span(:)
        real(8), allocatable :: frame0(:,:,:)
        real(8), allocatable :: vel0(:,:)
        real(8), allocatable :: vel_accum(:,:)
        real(8), allocatable :: load_accum(:,:)
    end type SubstepImpedance

contains

    subroutine initialise(this, reference, radial_direction, diameter, young, shear, density, frame, inertia)
        class(CircularBeam), intent(inout) :: this
        real(8), intent(in) :: reference(:,:), radial_direction(3), diameter, young, shear, density
        real(8), intent(out) :: frame(:,:,:), inertia(:,:)
        real(8) :: chord(3), axis(3), axial_mass, rotary_mass, length, axial, bending, torsion, largest
        real(8), parameter :: pi = acos(-1.d0)
        integer :: i, nodes

        nodes = size(reference,1)
        this%young = young
        this%shear = shear
        this%density = density
        this%area = pi*diameter**2/4.d0
        this%second_moment = pi*diameter**4/64.d0
        allocate(this%length(nodes-1))
        axis = reference(nodes,1:3) - reference(1,1:3)
        if (vector_length(axis) <= tiny(1.d0)) error stop 'VFIFE requires a nonzero reference centreline'
        axis = axis/vector_length(axis)
        call make_frame(axis, radial_direction, frame(:,:,1))
        inertia = 0.d0
        largest = 0.d0
        do i = 1, nodes-1
            chord = reference(i+1,1:3) - reference(i,1:3)
            length = dot_product(chord,axis)
            if (length <= tiny(1.d0) .or. vector_length(chord-length*axis) > 1.d-8*length) &
                error stop 'VFIFE requires a straight, ordered reference centreline'
            this%length(i) = length
            frame(:,:,i+1) = frame(:,:,1)
            axial_mass = 0.5d0*density*length*this%area
            rotary_mass = 0.5d0*density*length*this%second_moment
            inertia(i,1:3) = inertia(i,1:3) + axial_mass
            inertia(i+1,1:3) = inertia(i+1,1:3) + axial_mass
            inertia(i,4:6) = inertia(i,4:6) + [2.d0*rotary_mass, rotary_mass, rotary_mass]
            inertia(i+1,4:6) = inertia(i+1,4:6) + [2.d0*rotary_mass, rotary_mass, rotary_mass]
        enddo
        do i = 1, nodes-1
            length = this%length(i)
            axial_mass = sum(1.d0/inertia(i:i+1,1))
            rotary_mass = sum(1.d0/inertia(i:i+1,5))
            axial = young*this%area/length * axial_mass
            torsion = 2.d0*shear*this%second_moment/length * sum(1.d0/inertia(i:i+1,4))
            bending = young*this%second_moment/length * (12.d0*axial_mass/length**2 + 4.d0*rotary_mass)
            largest = max(largest, axial, torsion, bending)
        enddo
        ! Bound the linearized spectral radius by local block traces and a node sharing at most two elements.
        ! Use half the corresponding central-difference stability limit.
        this%largest_eigen = largest
        this%max_step = 1.d0/sqrt(2.d0*largest)
    end subroutine initialise

    subroutine initialise_magnetic(this, mag, mag_stress, mag_dir, b_const, b_cos, b_sin, freq, phase_rad, grad_b, grad_ref)
        class(CircularBeam), intent(in) :: this
        type(MagneticDipole), intent(inout) :: mag
        real(8), intent(in) :: mag_stress, mag_dir(3), b_const(3), b_cos(3), b_sin(3), freq, phase_rad
        real(8), intent(in), optional :: grad_b(3,3), grad_ref(3)
        real(8) :: mhat(3), dir_len, half_vol
        logical :: has_field, has_grad
        integer :: e, nodes

        if (.not. allocated(this%length)) error stop 'Call CircularBeam%initialise before initialise_magnetic'
        if (mag_stress < 0.d0 .or. freq < 0.d0) &
            error stop 'Magnetic dipole requires mag_stress >= 0 and freq >= 0'
        nodes = size(this%length) + 1
        if (allocated(mag%moment_local)) then
            if (size(mag%moment_local,1) /= nodes) deallocate(mag%moment_local)
        endif
        if (.not. allocated(mag%moment_local)) allocate(mag%moment_local(nodes,3))

        mag%moment_local = 0.d0
        mag%b_const = b_const
        mag%b_cos = b_cos
        mag%b_sin = b_sin
        mag%freq = freq
        mag%phase = phase_rad
        mag%grad_b = 0.d0
        mag%grad_ref = 0.d0
        has_grad = .false.
        if (present(grad_b)) then
            mag%grad_b = grad_b
            has_grad = any(grad_b /= 0.d0)
        endif
        if (present(grad_ref)) mag%grad_ref = grad_ref
        mag%has_gradient = has_grad

        has_field = (vector_length(b_const) > 0.d0 .or. vector_length(b_cos) > 0.d0 .or. &
                     vector_length(b_sin) > 0.d0 .or. has_grad)
        if (mag_stress <= 0.d0 .or. .not. has_field) then
            mag%active = .false.
            return
        endif

        dir_len = vector_length(mag_dir)
        if (dir_len <= 1.d-12) error stop 'Magnetic dipole requires a nonzero magnetization direction'
        mhat = mag_dir / dir_len
        do e = 1, nodes - 1
            half_vol = 0.5d0 * this%area * this%length(e)
            mag%moment_local(e,1:3)   = mag%moment_local(e,1:3)   + (mag_stress * half_vol) * mhat
            mag%moment_local(e+1,1:3) = mag%moment_local(e+1,1:3) + (mag_stress * half_vol) * mhat
        enddo
        mag%active = .true.
    end subroutine initialise_magnetic

    subroutine internal_loads(this, position, frame, load, energy, velocity, damp_k)
        class(CircularBeam), intent(in) :: this
        real(8), intent(in) :: position(:,:), frame(:,:,:)
        real(8), intent(out) :: load(:,:), energy(2)
        real(8), intent(in), optional :: velocity(:,:), damp_k
        real(8) :: chord(3), element_frame(3,3), axis(3), spin_axis(3), spin, current, length, stretch
        real(8) :: angle_left(3), angle_right(3), moment_left(3), moment_right(3), force_right(3), bend
        real(8) :: rel_vel(3), chord_omega(3), rate_left(3), rate_right(3), dm_left(3), dm_right(3), axial_force
        logical :: use_kv
        integer :: i

        load = 0.d0
        energy = 0.d0
        use_kv = .false.
        if (present(velocity) .and. present(damp_k)) then
            use_kv = (damp_k > 0.d0)
        endif
        do i = 1, size(this%length)
            chord = position(i+1,1:3) - position(i,1:3)
            current = vector_length(chord)
            length = this%length(i)
            if (.not. ieee_is_finite(current) .or. current < 1.d-8*length) error stop 'VFIFE beam element collapsed'
            axis = chord/current

            ! Rotate the left material frame onto the current chord, then remove that common rigid motion.
            spin_axis = cross_product(frame(:,1,i),axis)
            spin = vector_length(spin_axis)
            if (spin > 1.d-12) then
                spin_axis = spin_axis*(atan2(spin,dot_product(frame(:,1,i),axis))/spin)
            elseif (dot_product(frame(:,1,i),axis) < 0.d0) then
                spin_axis = acos(-1.d0)*frame(:,2,i)
            endif
            element_frame = matmul(rotation_matrix(spin_axis),frame(:,:,i))
            angle_left = rotation_vector(matmul(transpose(element_frame),frame(:,:,i)))
            angle_right = rotation_vector(matmul(transpose(element_frame),frame(:,:,i+1)))

            stretch = current-length
            bend = this%young*this%second_moment/length
            moment_left = bend*(4.d0*angle_left + 2.d0*angle_right)
            moment_right = bend*(2.d0*angle_left + 4.d0*angle_right)
            moment_right(1) = 2.d0*this%shear*this%second_moment/length*(angle_right(1)-angle_left(1))
            moment_left(1) = -moment_right(1)
            axial_force = this%young*this%area*stretch/length
            energy(1) = energy(1) + 0.5d0*this%young*this%area/length*stretch**2
            energy(2) = energy(2) + 0.5d0*(dot_product(moment_left,angle_left) + dot_product(moment_right,angle_right))

            if (use_kv) then
                rel_vel = velocity(i+1,1:3) - velocity(i,1:3)
                chord_omega = cross_product(axis, rel_vel)/current
                rate_left = matmul(transpose(element_frame), velocity(i,4:6) - chord_omega)
                rate_right = matmul(transpose(element_frame), velocity(i+1,4:6) - chord_omega)
                dm_left = damp_k*bend*(4.d0*rate_left + 2.d0*rate_right)
                dm_right = damp_k*bend*(2.d0*rate_left + 4.d0*rate_right)
                dm_right(1) = damp_k*2.d0*this%shear*this%second_moment/length*(rate_right(1)-rate_left(1))
                dm_left(1) = -dm_right(1)
                moment_left = moment_left + dm_left
                moment_right = moment_right + dm_right
                axial_force = axial_force + damp_k*this%young*this%area*dot_product(axis,rel_vel)/length
            endif

            force_right = [axial_force, &
                           -(moment_left(3)+moment_right(3))/current, (moment_left(2)+moment_right(2))/current]
            force_right = matmul(element_frame,force_right)
            load(i,1:3) = load(i,1:3) - force_right
            load(i+1,1:3) = load(i+1,1:3) + force_right
            load(i,4:6) = load(i,4:6) + matmul(element_frame,moment_left)
            load(i+1,4:6) = load(i+1,4:6) + matmul(element_frame,moment_right)
        enddo
    end subroutine internal_loads

    subroutine advance(this, interval, damping, external, inertia, position, frame, velocity, acceleration, &
                       damp_k, imp, mag, t_start, mag_load_out)
        class(CircularBeam), intent(in) :: this
        real(8), intent(in) :: interval, damping, external(:,:), inertia(:,:)
        real(8), intent(inout) :: position(:,:), frame(:,:,:), velocity(:,:)
        real(8), intent(out) :: acceleration(:,:)
        real(8), intent(in), optional :: damp_k, t_start
        type(SubstepImpedance), intent(inout), optional :: imp
        type(MagneticDipole), intent(in), optional :: mag
        real(8), intent(out), optional :: mag_load_out(:,:)
        real(8) :: load(size(position,1),6), momentum(size(position,1),3), vel_work(size(position,1),6), energy(2)
        real(8) :: imp_load(size(position,1),6), mag_load(size(position,1),6), nrate(size(position,1))
        real(8) :: step_cap, step, half, decay, kick, omega(3), midframe(3,3), kv, max_rate, invs2, tlt, w_half
        real(8) :: t0, t_stage, b_bound, mag_eigen, m_norm, grad_span
        logical :: use_imp, use_mag
        integer :: n, stages, stage, i, left, right

        n = size(position,1)
        kv = 0.d0
        if (present(damp_k)) kv = max(0.d0, damp_k)
        use_imp = .false.
        if (present(imp)) use_imp = imp%active
        use_mag = .false.
        if (present(mag)) use_mag = (mag%active .or. mag%has_mutual)
        t0 = 0.d0
        if (present(t_start)) t0 = t_start
        step_cap = this%max_step
        if (kv > 0.d0) step_cap = min(step_cap, 0.25d0/(kv*this%largest_eigen))
        if (use_mag) then
            mag_eigen = 0.d0
            if (mag%active) then
                b_bound = vector_length(mag%b_const) + vector_length(mag%b_cos) + vector_length(mag%b_sin)
                if (mag%has_gradient) then
                    grad_span = 0.d0
                    do i = 2, n
                        grad_span = max(grad_span, vector_length(position(i,1:3) - mag%grad_ref))
                    enddo
                    b_bound = b_bound + sqrt(sum(mag%grad_b**2)) * max(grad_span, sum(this%length))
                endif
                do i = 2, n
                    m_norm = vector_length(mag%moment_local(i,:))
                    mag_eigen = max(mag_eigen, m_norm * b_bound / minval(inertia(i,4:6)))
                enddo
                if (mag%freq > 0.d0) step_cap = min(step_cap, 1.d0 / (32.d0 * mag%freq))
            endif
            if (mag%has_mutual) then
                do i = 2, n
                    m_norm = vector_length(mag%mutual_moment_local(i,:))
                    b_bound = vector_length(mag%b_mutual(i,:))
                    mag_eigen = max(mag_eigen, m_norm * b_bound / minval(inertia(i,4:6)))
                enddo
            endif
            if (mag_eigen > 0.d0) step_cap = min(step_cap, 1.d0 / sqrt(2.d0 * (this%largest_eigen + mag_eigen)))
        endif
        if (use_imp) then
            nrate = 0.d0
            do i = 2, n
                left = i - 1
                right = min(i + 1, n)
                nrate(i) = max(nrate(i), imp%c_a0(i)/inertia(i,1), 2.d0*imp%c_s2(i)/minval(inertia(i,4:6)))
                invs2 = (2.d0 / (1.d0 + dot_product(imp%frame0(:,1,i), imp%ring_normal(:,i))))**2
                tlt = imp%c_s2(i) * invs2 * (imp%inv_span(i)**2) * (1.d0/inertia(left,1) + 1.d0/inertia(right,1))
                nrate(left) = nrate(left) + tlt
                nrate(right) = nrate(right) + tlt
            enddo
            max_rate = maxval(nrate(2:n))
            if (max_rate > 0.d0) step_cap = min(step_cap, 0.5d0 / max_rate)
        endif
        stages = ceiling(interval/step_cap)
        step = interval/dble(stages)
        half = 0.5d0*step
        decay = exp(-damping*half)
        kick = half
        if (damping*half > sqrt(epsilon(1.d0))) kick = (1.d0-decay)/damping
        vel_work = velocity
        do i = 2, n
            momentum(i,:) = matmul(frame(:,:,i), inertia(i,4:6)*matmul(transpose(frame(:,:,i)),velocity(i,4:6)))
        enddo
        call this%internal_loads(position, frame, load, energy, vel_work, kv)
        imp_load = 0.d0
        if (use_imp) then
            call evaluate_substep_impedance(imp, vel_work, imp_load)
            w_half = 0.5d0 * interval / dble(stages)
            imp%time_accum = imp%time_accum + interval
        endif
        mag_load = 0.d0
        if (use_mag) call evaluate_magnetic_loads(mag, t0, position, frame, mag_load)
        do stage = 1, stages
            if (use_imp) then
                imp%vel_accum = imp%vel_accum + w_half * vel_work
                imp%load_accum = imp%load_accum + w_half * imp_load
            endif
            do i = 2, n
                velocity(i,1:3) = decay*velocity(i,1:3) + kick*(external(i,1:3)+imp_load(i,1:3)+mag_load(i,1:3)-load(i,1:3))/inertia(i,1:3)
                momentum(i,:) = decay*momentum(i,:) + kick*(external(i,4:6)+imp_load(i,4:6)+mag_load(i,4:6)-load(i,4:6))
                position(i,1:3) = position(i,1:3) + step*velocity(i,1:3)
                omega = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
                midframe = matmul(rotation_matrix(half*omega),frame(:,:,i))
                omega = angular_velocity(midframe, inertia(i,4:6), momentum(i,:))
                frame(:,:,i) = matmul(rotation_matrix(step*omega),frame(:,:,i))
                vel_work(i,1:3) = velocity(i,1:3)
                vel_work(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
            enddo
            call this%internal_loads(position, frame, load, energy, vel_work, kv)
            if (use_imp) then
                call evaluate_substep_impedance(imp, vel_work, imp_load)
                imp%vel_accum = imp%vel_accum + w_half * vel_work
                imp%load_accum = imp%load_accum + w_half * imp_load
            endif
            t_stage = t0 + dble(stage) * step
            if (use_mag) call evaluate_magnetic_loads(mag, t_stage, position, frame, mag_load)
            do i = 2, n
                velocity(i,1:3) = decay*velocity(i,1:3) + kick*(external(i,1:3)+imp_load(i,1:3)+mag_load(i,1:3)-load(i,1:3))/inertia(i,1:3)
                momentum(i,:) = decay*momentum(i,:) + kick*(external(i,4:6)+imp_load(i,4:6)+mag_load(i,4:6)-load(i,4:6))
                vel_work(i,1:3) = velocity(i,1:3)
                vel_work(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
            enddo
            if (use_imp) call evaluate_substep_impedance(imp, vel_work, imp_load)
        enddo
        do i = 2, n
            call orthonormalise_frame(frame(:,:,i))
            vel_work(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
        enddo
        call this%internal_loads(position, frame, load, energy, vel_work, kv)
        if (use_imp) call evaluate_substep_impedance(imp, vel_work, imp_load)
        if (use_mag) call evaluate_magnetic_loads(mag, t0 + interval, position, frame, mag_load)
        if (present(mag_load_out)) mag_load_out = mag_load
        acceleration = 0.d0
        do i = 2, n
            velocity(i,4:6) = vel_work(i,4:6)
            acceleration(i,1:3) = (external(i,1:3)+imp_load(i,1:3)+mag_load(i,1:3)-load(i,1:3))/inertia(i,1:3) - damping*velocity(i,1:3)
            acceleration(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), &
                external(i,4:6)+imp_load(i,4:6)+mag_load(i,4:6)-load(i,4:6)-cross_product(velocity(i,4:6),momentum(i,:))) - damping*velocity(i,4:6)
        enddo
        if (.not. all(ieee_is_finite(velocity))) error stop 'Nonfinite VFIFE velocity'
    end subroutine advance

    pure subroutine magnetic_field_at(mag, time, position, b_field)
        type(MagneticDipole), intent(in) :: mag
        real(8), intent(in) :: time, position(3)
        real(8), intent(out) :: b_field(3)
        real(8), parameter :: two_pi = 2.d0 * acos(-1.d0)
        real(8) :: angle

        angle = two_pi * mag%freq * time + mag%phase
        b_field = mag%b_const + mag%b_cos * cos(angle) + mag%b_sin * sin(angle)
        if (mag%has_gradient) b_field = b_field + matmul(mag%grad_b, position - mag%grad_ref)
    end subroutine magnetic_field_at

    pure subroutine evaluate_magnetic_loads(mag, time, position, frame, mag_load, mag_energy)
        type(MagneticDipole), intent(in) :: mag
        real(8), intent(in) :: time, position(:,:), frame(:,:,:)
        real(8), intent(out) :: mag_load(:,:)
        real(8), intent(out), optional :: mag_energy
        real(8) :: m_global(3), b_field(3), m_mut(3), pot
        integer :: i, n

        mag_load = 0.d0
        pot = 0.d0
        n = size(position,1)
        if (mag%active) then
            do i = 2, n
                m_global = matmul(frame(:,:,i), mag%moment_local(i,:))
                call magnetic_field_at(mag, time, position(i,1:3), b_field)
                mag_load(i,4:6) = cross_product(m_global, b_field)
                if (mag%has_gradient) mag_load(i,1:3) = matmul(transpose(mag%grad_b), m_global)
                if (present(mag_energy)) pot = pot - dot_product(m_global, b_field)
            enddo
        endif
        if (mag%has_mutual) then
            do i = 2, n
                m_mut = matmul(frame(:,:,i), mag%mutual_moment_local(i,:))
                mag_load(i,4:6) = mag_load(i,4:6) + cross_product(m_mut, mag%b_mutual(i,:))
                if (mag%has_mutual_grad) &
                    mag_load(i,1:3) = mag_load(i,1:3) + matmul(transpose(mag%grad_b_mutual(:,:,i)), m_mut)
                if (present(mag_energy)) pot = pot - dot_product(m_mut, mag%b_mutual(i,:))
            enddo
        endif
        if (present(mag_energy)) mag_energy = pot
    end subroutine evaluate_magnetic_loads

    subroutine clear_mutual_magnetic(mag)
        type(MagneticDipole), intent(inout) :: mag
        mag%has_mutual = .false.
        mag%has_mutual_grad = .false.
        if (allocated(mag%mutual_moment_local)) mag%mutual_moment_local = 0.d0
        if (allocated(mag%b_mutual)) mag%b_mutual = 0.d0
        if (allocated(mag%grad_b_mutual)) mag%grad_b_mutual = 0.d0
    end subroutine clear_mutual_magnetic

    subroutine set_mutual_magnetic(this, mag, mag_self_stress, frame, tile_m_global, elem_tile_map, &
                                   b_inter_tile, grad_b_inter_tile, has_grad)
        class(CircularBeam), intent(in) :: this
        type(MagneticDipole), intent(inout) :: mag
        real(8), intent(in) :: mag_self_stress
        real(8), intent(in) :: frame(:,:,:), tile_m_global(:,:), b_inter_tile(:,:)
        real(8), intent(in) :: grad_b_inter_tile(:,:,:)
        integer, intent(in) :: elem_tile_map(:)
        logical, intent(in) :: has_grad
        real(8), allocatable :: vol_sum(:)
        real(8) :: half_vol, m_loc(3)
        integer :: nodes, nel, e, s, i

        if (.not. allocated(this%length)) error stop 'Call CircularBeam%initialise before set_mutual_magnetic'
        nodes = size(this%length) + 1
        nel = nodes - 1
        if (mag_self_stress <= 0.d0) then
            call clear_mutual_magnetic(mag)
            return
        endif
        if (allocated(mag%mutual_moment_local)) then
            if (size(mag%mutual_moment_local,1) /= nodes) deallocate(mag%mutual_moment_local)
        endif
        if (allocated(mag%b_mutual)) then
            if (size(mag%b_mutual,1) /= nodes) deallocate(mag%b_mutual)
        endif
        if (allocated(mag%grad_b_mutual)) then
            if (size(mag%grad_b_mutual,3) /= nodes) deallocate(mag%grad_b_mutual)
        endif
        if (.not. allocated(mag%mutual_moment_local)) allocate(mag%mutual_moment_local(nodes,3))
        if (.not. allocated(mag%b_mutual)) allocate(mag%b_mutual(nodes,3))
        if (.not. allocated(mag%grad_b_mutual)) allocate(mag%grad_b_mutual(3,3,nodes))

        allocate(vol_sum(nodes))
        vol_sum = 0.d0
        mag%mutual_moment_local = 0.d0
        mag%b_mutual = 0.d0
        mag%grad_b_mutual = 0.d0

        do e = 1, nel
            s = elem_tile_map(e)
            half_vol = 0.5d0 * this%area * this%length(e)
            m_loc = matmul(transpose(frame(:,:,e)), tile_m_global(s,:))
            mag%mutual_moment_local(e,:) = mag%mutual_moment_local(e,:) + (mag_self_stress * half_vol) * m_loc
            mag%b_mutual(e,:) = mag%b_mutual(e,:) + half_vol * b_inter_tile(s,:)
            if (has_grad) mag%grad_b_mutual(:,:,e) = mag%grad_b_mutual(:,:,e) + half_vol * grad_b_inter_tile(:,:,s)
            vol_sum(e) = vol_sum(e) + half_vol

            m_loc = matmul(transpose(frame(:,:,e+1)), tile_m_global(s,:))
            mag%mutual_moment_local(e+1,:) = mag%mutual_moment_local(e+1,:) + (mag_self_stress * half_vol) * m_loc
            mag%b_mutual(e+1,:) = mag%b_mutual(e+1,:) + half_vol * b_inter_tile(s,:)
            if (has_grad) mag%grad_b_mutual(:,:,e+1) = mag%grad_b_mutual(:,:,e+1) + half_vol * grad_b_inter_tile(:,:,s)
            vol_sum(e+1) = vol_sum(e+1) + half_vol
        enddo

        do i = 1, nodes
            if (vol_sum(i) > 0.d0) then
                mag%b_mutual(i,:) = mag%b_mutual(i,:) / vol_sum(i)
                if (has_grad) mag%grad_b_mutual(:,:,i) = mag%grad_b_mutual(:,:,i) / vol_sum(i)
            endif
        enddo
        deallocate(vol_sum)
        mag%has_mutual = .true.
        mag%has_mutual_grad = has_grad
    end subroutine set_mutual_magnetic

    subroutine update_external_moment_from_tiles(this, mag, mag_ext_stress, frame, tile_m_global, elem_tile_map)
        class(CircularBeam), intent(in) :: this
        type(MagneticDipole), intent(inout) :: mag
        real(8), intent(in) :: mag_ext_stress
        real(8), intent(in) :: frame(:,:,:), tile_m_global(:,:)
        integer, intent(in) :: elem_tile_map(:)
        real(8) :: half_vol, m_loc(3)
        logical :: has_field
        integer :: nodes, nel, e, s

        if (.not. allocated(this%length)) &
            error stop 'Call CircularBeam%initialise before update_external_moment_from_tiles'
        nodes = size(this%length) + 1
        nel = nodes - 1
        if (allocated(mag%moment_local)) then
            if (size(mag%moment_local,1) /= nodes) deallocate(mag%moment_local)
        endif
        if (.not. allocated(mag%moment_local)) allocate(mag%moment_local(nodes,3))
        mag%moment_local = 0.d0

        has_field = (vector_length(mag%b_const) > 0.d0 .or. vector_length(mag%b_cos) > 0.d0 .or. &
                     vector_length(mag%b_sin) > 0.d0 .or. mag%has_gradient)
        if (mag_ext_stress <= 0.d0 .or. .not. has_field) then
            mag%active = .false.
            return
        endif

        do e = 1, nel
            s = elem_tile_map(e)
            half_vol = 0.5d0 * this%area * this%length(e)
            m_loc = matmul(transpose(frame(:,:,e)), tile_m_global(s,:))
            mag%moment_local(e,:) = mag%moment_local(e,:) + (mag_ext_stress * half_vol) * m_loc
            m_loc = matmul(transpose(frame(:,:,e+1)), tile_m_global(s,:))
            mag%moment_local(e+1,:) = mag%moment_local(e+1,:) + (mag_ext_stress * half_vol) * m_loc
        enddo
        mag%active = .true.
    end subroutine update_external_moment_from_tiles

    pure subroutine concentric_ring_weights(n_rings, weights)
        integer, intent(in) :: n_rings
        real(8), intent(out) :: weights(n_rings)
        real(8) :: q2
        integer :: k

        if (n_rings <= 1) then
            weights(1) = 1.d0
            return
        endif
        q2 = dble(n_rings)**2
        weights(1) = 9.d0 / (4.d0 * q2)
        do k = 2, n_rings - 1
            weights(k) = 2.d0 * dble(k) / q2
        enddo
        weights(n_rings) = (4.d0 * dble(n_rings) - 1.d0) / (4.d0 * q2)
    end subroutine concentric_ring_weights

    subroutine evaluate_rod_sensor_field(this, position, frame, b_scale, mag_dir_local, mode, n_rings, n_azimuth, &
                                         sensor_pos, sensor_axes, b_sensor)
        class(CircularBeam), intent(in) :: this
        real(8), intent(in) :: position(:,:), frame(:,:,:)
        real(8), intent(in) :: b_scale, mag_dir_local(3), sensor_pos(3), sensor_axes(3,3)
        integer, intent(in) :: mode, n_rings, n_azimuth
        real(8), intent(out) :: b_sensor(3)
        real(8), parameter :: inv_four_pi = 1.d0 / (4.d0 * acos(-1.d0))
        real(8), parameter :: two_pi = 2.d0 * acos(-1.d0)
        real(8) :: mhat(3), dir_len, radius, tol2, min_dist2
        real(8) :: vol_node(size(position,1)), bx, by, bz
        real(8) :: m_node(3), rv(3), e2(3), e3(3), u_rad(3), pt(3), mp(3)
        real(8) :: dist2, inv_r, inv_r3, inv_r5, mdotr, coeff_r, coeff_m, w_frac
        real(8), allocatable :: weights(:), cos_th(:), sin_th(:)
        real(8) :: angle, r_k
        integer :: n, e, i, k, j

        if (.not. allocated(this%length)) error stop 'Call CircularBeam%initialise before evaluate_rod_sensor_field'
        n = size(this%length) + 1
        if (size(position,1) /= n .or. size(frame,3) /= n) &
            error stop 'Array size mismatch in evaluate_rod_sensor_field'
        if ((.not. ieee_is_finite(b_scale)) .or. b_scale < 0.d0) &
            error stop 'Magnetic sensor b_scale must be finite and nonnegative'
        if (.not. all(ieee_is_finite(mag_dir_local))) &
            error stop 'Magnetic sensor magnetization direction must be finite'
        if (mode /= 1 .and. mode /= 2) error stop 'Magnetic sensor mode must be 1 (point) or 2 (section rings)'

        dir_len = vector_length(mag_dir_local)
        if (dir_len <= 1.d-12) error stop 'Magnetic sensor requires a nonzero magnetization direction'
        mhat = mag_dir_local / dir_len
        radius = sqrt(this%area / acos(-1.d0))
        tol2 = (1.d-12 * radius)**2

        vol_node = 0.d0
        do e = 1, n - 1
            vol_node(e)   = vol_node(e)   + 0.5d0 * this%area * this%length(e)
            vol_node(e+1) = vol_node(e+1) + 0.5d0 * this%area * this%length(e)
        enddo

        bx = 0.d0
        by = 0.d0
        bz = 0.d0
        min_dist2 = huge(1.d0)

        if (mode == 1) then
            ! Mode 1: lumped dipole at each centerline VFIFE node (including root node 1)
            do i = 1, n
                m_node = (b_scale * vol_node(i)) * matmul(frame(:,:,i), mhat)
                rv = sensor_pos - position(i,1:3)
                dist2 = dot_product(rv, rv)
                min_dist2 = min(min_dist2, dist2)
                if (dist2 <= tol2) cycle
                inv_r = 1.d0 / sqrt(dist2)
                inv_r3 = inv_r * inv_r * inv_r
                inv_r5 = inv_r3 * inv_r * inv_r
                mdotr = dot_product(m_node, rv)
                coeff_r = 3.d0 * mdotr * inv_r5
                coeff_m = inv_r3
                bx = bx + (coeff_r * rv(1) - coeff_m * m_node(1))
                by = by + (coeff_r * rv(2) - coeff_m * m_node(2))
                bz = bz + (coeff_r * rv(3) - coeff_m * m_node(3))
            enddo
            if (min_dist2 <= tol2) error stop 'Magnetic sensor coincides with a centerline dipole point'
        else
            ! Mode 2: centerless concentric rings on each node's material cross-section frame (e2, e3)
            if (n_rings < 1 .or. n_azimuth < 3) &
                error stop 'Magnetic sensor section mode requires n_rings >= 1 and n_azimuth >= 3'
            allocate(weights(n_rings), cos_th(n_azimuth), sin_th(n_azimuth))
            call concentric_ring_weights(n_rings, weights)
            do j = 1, n_azimuth
                angle = two_pi * dble(j - 1) / dble(n_azimuth)
                cos_th(j) = cos(angle)
                sin_th(j) = sin(angle)
            enddo

            !$OMP PARALLEL DO DEFAULT(SHARED) &
            !$OMP PRIVATE(i, j, k, m_node, e2, e3, u_rad, r_k, pt, rv, dist2, inv_r, inv_r3, inv_r5, w_frac, mp, mdotr, coeff_r, coeff_m) &
            !$OMP REDUCTION(+:bx, by, bz) REDUCTION(MIN:min_dist2) SCHEDULE(STATIC)
            do i = 1, n
                m_node = (b_scale * vol_node(i)) * matmul(frame(:,:,i), mhat)
                e2 = frame(:,2,i)
                e3 = frame(:,3,i)
                do j = 1, n_azimuth
                    u_rad = cos_th(j) * e2 + sin_th(j) * e3
                    do k = 1, n_rings
                        r_k = radius * dble(k) / dble(n_rings)
                        pt = position(i,1:3) + r_k * u_rad
                        rv = sensor_pos - pt
                        dist2 = dot_product(rv, rv)
                        if (dist2 < min_dist2) min_dist2 = dist2
                        if (dist2 <= tol2) cycle
                        w_frac = weights(k) / dble(n_azimuth)
                        mp = w_frac * m_node
                        inv_r = 1.d0 / sqrt(dist2)
                        inv_r3 = inv_r * inv_r * inv_r
                        inv_r5 = inv_r3 * inv_r * inv_r
                        mdotr = dot_product(mp, rv)
                        coeff_r = 3.d0 * mdotr * inv_r5
                        coeff_m = inv_r3
                        bx = bx + (coeff_r * rv(1) - coeff_m * mp(1))
                        by = by + (coeff_r * rv(2) - coeff_m * mp(2))
                        bz = bz + (coeff_r * rv(3) - coeff_m * mp(3))
                    enddo
                enddo
            enddo
            !$OMP END PARALLEL DO
            deallocate(weights, cos_th, sin_th)
            if (min_dist2 <= tol2) error stop 'Magnetic sensor coincides with a cross-section dipole point'
        endif

        b_sensor = matmul(transpose(sensor_axes), inv_four_pi * [bx, by, bz])
    end subroutine evaluate_rod_sensor_field

    subroutine write_rod_magnetic_dipoles(this, unit_id, zone_title, position, frame, l_ref, m_scale, &
                                          mag_dir_local, mode, n_rings, n_azimuth)
        class(CircularBeam), intent(in) :: this
        integer, intent(in) :: unit_id, mode, n_rings, n_azimuth
        character(len=*), intent(in) :: zone_title
        real(8), intent(in) :: position(:,:), frame(:,:,:)
        real(8), intent(in) :: l_ref, m_scale, mag_dir_local(3)
        real(8) :: mhat(3), dir_len, radius, inv_lref, inv_lref3, r_ring, m_node, m_pt
        real(8) :: pos_nd(3), m_dir(3), e2(3), e3(3)
        real(8) :: vol_node(size(position,1))
        real(8), allocatable :: weights(:)
        integer :: n, e, i, k, n_rows

        if (.not. allocated(this%length)) error stop 'Call CircularBeam%initialise before write_rod_magnetic_dipoles'
        n = size(this%length) + 1
        if (size(position,1) /= n .or. size(frame,3) /= n) &
            error stop 'Array size mismatch in write_rod_magnetic_dipoles'
        if ((.not. ieee_is_finite(l_ref)) .or. l_ref <= 0.d0) &
            error stop 'Magnetic dipole output requires finite l_ref > 0'
        if ((.not. ieee_is_finite(m_scale)) .or. m_scale < 0.d0) &
            error stop 'Magnetic dipole output m_scale must be finite and nonnegative'
        if (.not. all(ieee_is_finite(mag_dir_local))) &
            error stop 'Magnetic dipole output magnetization direction must be finite'
        if (mode /= 1 .and. mode /= 2) error stop 'Magnetic dipole output mode must be 1 (point) or 2 (section rings)'

        dir_len = vector_length(mag_dir_local)
        if (dir_len <= 1.d-12) error stop 'Magnetic dipole output requires a nonzero magnetization direction'
        mhat = mag_dir_local / dir_len
        radius = sqrt(this%area / acos(-1.d0))
        inv_lref = 1.d0 / l_ref
        inv_lref3 = inv_lref * inv_lref * inv_lref

        vol_node = 0.d0
        do e = 1, n - 1
            vol_node(e)   = vol_node(e)   + 0.5d0 * this%area * this%length(e)
            vol_node(e+1) = vol_node(e+1) + 0.5d0 * this%area * this%length(e)
        enddo

        if (mode == 1) then
            n_rows = n
            write(unit_id, '(A,A,A,I0,A)') 'ZONE T="', trim(zone_title), '", I=', n_rows, ', DATAPACKING=POINT'
            do i = 1, n
                pos_nd = position(i,1:3) * inv_lref
                m_dir = matmul(frame(:,:,i), mhat)
                e2 = frame(:,2,i)
                e3 = frame(:,3,i)
                m_pt = m_scale * vol_node(i) * inv_lref3
                write(unit_id, '(I6,1X,I4,1X,7ES22.12,1X,I6,1X,7ES22.12)') &
                    i, 0, pos_nd(1:3), m_dir(1:3), 0.d0, 1, m_pt, e2(1:3), e3(1:3)
            enddo
        else
            if (n_rings < 1 .or. n_azimuth < 3) &
                error stop 'Magnetic dipole output section mode requires n_rings >= 1 and n_azimuth >= 3'
            allocate(weights(n_rings))
            call concentric_ring_weights(n_rings, weights)
            n_rows = n * n_rings
            write(unit_id, '(A,A,A,I0,A)') 'ZONE T="', trim(zone_title), '", I=', n_rows, ', DATAPACKING=POINT'
            do i = 1, n
                pos_nd = position(i,1:3) * inv_lref
                m_dir = matmul(frame(:,:,i), mhat)
                e2 = frame(:,2,i)
                e3 = frame(:,3,i)
                m_node = m_scale * vol_node(i) * inv_lref3
                do k = 1, n_rings
                    r_ring = (radius * inv_lref) * dble(k) / dble(n_rings)
                    m_pt = (weights(k) / dble(n_azimuth)) * m_node
                    write(unit_id, '(I6,1X,I4,1X,7ES22.12,1X,I6,1X,7ES22.12)') &
                        i, k, pos_nd(1:3), m_dir(1:3), r_ring, n_azimuth, m_pt, e2(1:3), e3(1:3)
                enddo
            enddo
            deallocate(weights)
        endif
    end subroutine write_rod_magnetic_dipoles

    pure subroutine evaluate_substep_impedance(imp, velocity, imp_load)
        type(SubstepImpedance), intent(in) :: imp
        real(8), intent(in) :: velocity(:,:)
        real(8), intent(out) :: imp_load(:,:)
        real(8) :: dv(size(velocity,1),6), dnr(3,size(velocity,1))
        real(8) :: voff(3), nrm(3), axis(3), om(3), ax_r(3), eb(3), rr(3), Leb(3), dfb(3), rl(3), tl(3), cr(3)
        real(8) :: invs, pj, rt, fc
        integer :: n, nd, left, right, kb

        n = size(velocity,1)
        imp_load = 0.d0
        dv = velocity - imp%vel0
        dv(1,:) = 0.d0
        dnr = 0.d0
        do nd = 2, n
            left = nd - 1
            right = min(nd + 1, n)
            nrm = imp%ring_normal(:,nd)
            voff = (dv(right,1:3) - dv(left,1:3)) * imp%inv_span(nd)
            dnr(:,nd) = voff - nrm * dot_product(nrm, voff)
        enddo
        do nd = 2, n
            left = nd - 1
            right = min(nd + 1, n)
            imp_load(nd,1:3) = imp_load(nd,1:3) - imp%c_a0(nd) * dv(nd,1:3)
            axis = imp%frame0(:,1,nd)
            om = dv(nd,4:6)
            ax_r = cross_product(om, axis)
            nrm = imp%ring_normal(:,nd)
            invs = 1.d0 / (1.d0 + dot_product(axis, nrm))
            do kb = 2, 3
                eb = imp%frame0(:,kb,nd)
                rr = cross_product(om, eb)
                pj = dot_product(eb, nrm) * invs
                rt = (dot_product(rr - pj*ax_r, nrm) + dot_product(eb - pj*axis, dnr(:,nd))) * invs
                Leb = rr - rt*(axis + nrm) - pj*(ax_r + dnr(:,nd))
                dfb = -imp%c_s2(nd) * Leb
                fc = dot_product(dfb, axis + nrm) * invs
                rl = dfb - fc * nrm
                tl = -pj*dfb - fc*(eb - pj*axis)
                imp_load(nd,4:6) = imp_load(nd,4:6) + cross_product(eb - pj*axis, rl)
                cr = (tl - dot_product(tl, nrm)*nrm) * imp%inv_span(nd)
                imp_load(left,1:3) = imp_load(left,1:3) - cr
                imp_load(right,1:3) = imp_load(right,1:3) + cr
            enddo
        enddo
    end subroutine evaluate_substep_impedance

    pure function angular_velocity(frame, inertia, momentum) result(omega)
        real(8), intent(in) :: frame(3,3), inertia(3), momentum(3)
        real(8) :: omega(3)
        omega = matmul(frame,matmul(transpose(frame),momentum)/inertia)
    end function angular_velocity

    pure subroutine make_frame(axis, radial_direction, frame)
        real(8), intent(in) :: axis(3), radial_direction(3)
        real(8), intent(out) :: frame(3,3)
        real(8) :: radial(3)
        integer :: k
        radial = radial_direction - dot_product(radial_direction,axis)*axis
        if (vector_length(radial) <= 1.d-12) then
            k = minloc(abs(axis),dim=1)
            radial = 0.d0
            radial(k) = 1.d0
            radial = radial - axis(k)*axis
        endif
        frame(:,1) = axis
        frame(:,2) = radial/vector_length(radial)
        frame(:,3) = cross_product(frame(:,1),frame(:,2))
    end subroutine make_frame

    pure subroutine orthonormalise_frame(frame)
        real(8), intent(inout) :: frame(3,3)
        real(8) :: e1(3), e2(3), n1, n2
        n1 = vector_length(frame(:,1))
        if (n1 <= tiny(1.d0)) return
        e1 = frame(:,1)/n1
        e2 = frame(:,2) - dot_product(frame(:,2),e1)*e1
        n2 = vector_length(e2)
        if (n2 <= tiny(1.d0)) return
        e2 = e2/n2
        frame(:,1) = e1
        frame(:,2) = e2
        frame(:,3) = cross_product(e1,e2)
    end subroutine orthonormalise_frame

    pure function rotation_matrix(theta) result(matrix)
        real(8), intent(in) :: theta(3)
        real(8) :: matrix(3,3), skew(3,3), angle, sinc, cosc
        angle = vector_length(theta)
        if (angle < 1.d-4) then
            sinc = 1.d0-angle**2/6.d0
            cosc = 0.5d0-angle**2/24.d0
        else
            sinc = sin(angle)/angle
            cosc = 2.d0*(sin(0.5d0*angle)/angle)**2
        endif
        skew = reshape([0.d0,theta(3),-theta(2),-theta(3),0.d0,theta(1),theta(2),-theta(1),0.d0],[3,3])
        matrix = sinc*skew + cosc*matmul(skew,skew)
        matrix(1,1) = matrix(1,1) + 1.d0
        matrix(2,2) = matrix(2,2) + 1.d0
        matrix(3,3) = matrix(3,3) + 1.d0
    end function rotation_matrix

    function rotation_vector(matrix) result(theta)
        real(8), intent(in) :: matrix(3,3)
        real(8) :: theta(3), sine, cosine, diagonal(3)
        integer :: k
        theta = 0.5d0*[matrix(3,2)-matrix(2,3),matrix(1,3)-matrix(3,1),matrix(2,1)-matrix(1,2)]
        sine = vector_length(theta)
        cosine = 0.5d0*(matrix(1,1)+matrix(2,2)+matrix(3,3)-1.d0)
        if (sine > 1.d-6 .or. cosine >= 0.d0) then
            if (sine > 1.d-12) theta = theta*(atan2(sine,cosine)/sine)
        else
            diagonal = [matrix(1,1),matrix(2,2),matrix(3,3)]
            k = maxloc(diagonal,dim=1)
            theta = matrix(:,k)+matrix(k,:)
            theta(k) = theta(k)+2.d0
            if (dot_product(theta,[matrix(3,2)-matrix(2,3),matrix(1,3)-matrix(3,1),matrix(2,1)-matrix(1,2)]) < 0.d0) theta = -theta
            theta = theta*(atan2(sine,cosine)/vector_length(theta))
        endif
    end function rotation_vector

    pure function cross_product(a,b) result(c)
        real(8), intent(in) :: a(3), b(3)
        real(8) :: c(3)
        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
    end function cross_product

    pure function vector_length(a) result(length)
        real(8), intent(in) :: a(3)
        real(8) :: length
        length = sqrt(dot_product(a,a))
    end function vector_length

end module VFIFEBeam
