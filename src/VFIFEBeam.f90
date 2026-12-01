! Elastic 3D circular beam using VFIFE point equations and virtual reverse motion.
! The element law uses total corotated deformation and a small-strain Euler-Bernoulli section.
module VFIFEBeam
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: CircularBeam, cross_product, vector_length, make_frame, rotation_vector

    type :: CircularBeam
        real(8) :: area, second_moment, young, shear, density, max_step
        real(8), allocatable :: length(:)
    contains
        procedure :: initialise
        procedure :: internal_loads
        procedure :: advance
    end type CircularBeam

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
        this%max_step = 1.d0/sqrt(2.d0*largest)
    end subroutine initialise

    subroutine internal_loads(this, position, frame, load, energy)
        class(CircularBeam), intent(in) :: this
        real(8), intent(in) :: position(:,:), frame(:,:,:)
        real(8), intent(out) :: load(:,:), energy(2)
        real(8) :: chord(3), element_frame(3,3), axis(3), spin_axis(3), spin, current, length, stretch
        real(8) :: angle_left(3), angle_right(3), moment_left(3), moment_right(3), force_right(3), bend
        integer :: i

        load = 0.d0
        energy = 0.d0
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
            force_right = [this%young*this%area*stretch/length, &
                           -(moment_left(3)+moment_right(3))/current, (moment_left(2)+moment_right(2))/current]
            force_right = matmul(element_frame,force_right)
            load(i,1:3) = load(i,1:3) - force_right
            load(i+1,1:3) = load(i+1,1:3) + force_right
            load(i,4:6) = load(i,4:6) + matmul(element_frame,moment_left)
            load(i+1,4:6) = load(i+1,4:6) + matmul(element_frame,moment_right)
            energy(1) = energy(1) + 0.5d0*this%young*this%area/length*stretch**2
            energy(2) = energy(2) + 0.5d0*(dot_product(moment_left,angle_left) + dot_product(moment_right,angle_right))
        enddo
    end subroutine internal_loads

    subroutine advance(this, interval, damping, external, inertia, position, frame, velocity, acceleration)
        class(CircularBeam), intent(in) :: this
        real(8), intent(in) :: interval, damping, external(:,:), inertia(:,:)
        real(8), intent(inout) :: position(:,:), frame(:,:,:), velocity(:,:)
        real(8), intent(out) :: acceleration(:,:)
        real(8) :: load(size(position,1),6), momentum(size(position,1),3), energy(2)
        real(8) :: step, half, decay, kick, omega(3), midframe(3,3)
        integer :: n, stages, stage, i

        n = size(position,1)
        stages = ceiling(interval/this%max_step)
        step = interval/dble(stages)
        half = 0.5d0*step
        decay = exp(-damping*half)
        kick = half
        if (damping*half > sqrt(epsilon(1.d0))) kick = (1.d0-decay)/damping
        do i = 2, n
            momentum(i,:) = matmul(frame(:,:,i), inertia(i,4:6)*matmul(transpose(frame(:,:,i)),velocity(i,4:6)))
        enddo
        call this%internal_loads(position, frame, load, energy)
        do stage = 1, stages
            do i = 2, n
                velocity(i,1:3) = decay*velocity(i,1:3) + kick*(external(i,1:3)-load(i,1:3))/inertia(i,1:3)
                momentum(i,:) = decay*momentum(i,:) + kick*(external(i,4:6)-load(i,4:6))
                position(i,1:3) = position(i,1:3) + step*velocity(i,1:3)
                omega = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
                midframe = matmul(rotation_matrix(half*omega),frame(:,:,i))
                omega = angular_velocity(midframe, inertia(i,4:6), momentum(i,:))
                frame(:,:,i) = matmul(rotation_matrix(step*omega),frame(:,:,i))
            enddo
            call this%internal_loads(position, frame, load, energy)
            do i = 2, n
                velocity(i,1:3) = decay*velocity(i,1:3) + kick*(external(i,1:3)-load(i,1:3))/inertia(i,1:3)
                momentum(i,:) = decay*momentum(i,:) + kick*(external(i,4:6)-load(i,4:6))
            enddo
        enddo
        acceleration = 0.d0
        do i = 2, n
            velocity(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), momentum(i,:))
            acceleration(i,1:3) = (external(i,1:3)-load(i,1:3))/inertia(i,1:3) - damping*velocity(i,1:3)
            acceleration(i,4:6) = angular_velocity(frame(:,:,i), inertia(i,4:6), &
                external(i,4:6)-load(i,4:6)-cross_product(velocity(i,4:6),momentum(i,:))) - damping*velocity(i,4:6)
        enddo
        if (.not. all(ieee_is_finite(velocity))) error stop 'Nonfinite VFIFE velocity'
    end subroutine advance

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
