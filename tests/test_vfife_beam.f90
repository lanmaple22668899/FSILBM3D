program test_vfife_beam
    use VFIFEBeam, only: CircularBeam, cross_product, make_frame
    implicit none
    integer, parameter :: n = 17
    real(8), parameter :: length = 4.d0, diameter = 0.4d0, young = 100.d0, shear = young/2.6d0, density = 1.2d0
    type(CircularBeam) :: beam
    real(8) :: reference(n,3), position(n,3), frame(3,3,n), frame0(3,3,n), inertia(n,6)
    real(8) :: velocity(n,6), acceleration(n,6), load(n,6), expected(n,6), external(n,6), energy(2)
    real(8) :: rotation(3,3), theta, moment(3), tip_load, tip_exact
    integer :: i

    reference = 0.d0
    do i = 1, n
        reference(i,1) = length*dble(i-1)/dble(n-1)
    enddo
    call beam%initialise(reference, [0.d0,1.d0,0.d0], diameter, young, shear, density, frame0, inertia)
    if (abs(sum(inertia(:,1))-density*beam%area*length) > 1.d-12) error stop 'Incorrect lumped mass'
    if (abs(sum(inertia(:,4))-density*2.d0*beam%second_moment*length) > 1.d-12) error stop 'Incorrect polar inertia'

    ! Rigidly rotate all points and frames through 120 degrees, then translate them.
    theta = 2.d0*acos(-1.d0)/3.d0
    rotation = reshape([cos(theta),sin(theta),0.d0,-sin(theta),cos(theta),0.d0,0.d0,0.d0,1.d0],[3,3])
    do i = 1, n
        position(i,:) = matmul(rotation,reference(i,:)) + [7.d0,-5.d0,4.d0]
        frame(:,:,i) = matmul(rotation,frame0(:,:,i))
    enddo
    call beam%internal_loads(position, frame, load, energy)
    if (maxval(abs(load)) > 1.d-10) error stop 'Rigid motion created internal load'

    ! A uniform twist produces the analytical free-end moment and zero shear force.
    do i = 1, n
        theta = 0.1d0*reference(i,1)/length
        call make_frame([1.d0,0.d0,0.d0],[0.d0,cos(theta),sin(theta)],frame(:,:,i))
    enddo
    call beam%internal_loads(reference, frame, load, energy)
    if (maxval(abs(load(:,1:3))) > 1.d-12) error stop 'Pure twist created net force at a node'
    if (abs(load(n,4)-2.d0*shear*beam%second_moment*theta/length) > 1.d-12) error stop 'Incorrect torsional moment'

    ! Check force/moment balance and objectivity with nonzero extension, bend and twist.
    position = reference
    position(n,:) = position(n,:) + [0.002d0,0.015d0,-0.01d0]
    call beam%internal_loads(position, frame, expected, energy)
    moment = sum(expected(:,4:6),dim=1)
    do i = 1, n
        moment = moment + cross_product(position(i,:),expected(i,1:3))
        position(i,:) = matmul(rotation,position(i,:)) + [7.d0,-5.d0,4.d0]
        frame(:,:,i) = matmul(rotation,frame(:,:,i))
    enddo
    if (maxval(abs(sum(expected(:,1:3),dim=1))) > 1.d-12) error stop 'Element force imbalance'
    if (maxval(abs(moment)) > 1.d-12) error stop 'Element moment imbalance'
    call beam%internal_loads(position, frame, load, energy)
    do i = 1, n
        if (maxval(abs(load(i,1:3)-matmul(rotation,expected(i,1:3)))) > 1.d-10) error stop 'Nonobjective force'
        if (maxval(abs(load(i,4:6)-matmul(rotation,expected(i,4:6)))) > 1.d-10) error stop 'Nonobjective moment'
    enddo

    ! Let a small tip force on the damped cantilever settle to PL^3/(3 EI).
    position = reference
    frame = frame0
    velocity = 0.d0
    external = 0.d0
    tip_load = 1.d-4
    external(n,2) = tip_load
    tip_exact = tip_load*length**3/(3.d0*young*beam%second_moment)
    do i = 1, 800
        call beam%advance(0.2d0,0.45d0,external,inertia,position,frame,velocity,acceleration)
    enddo
    if (maxval(abs(position(1,:)-reference(1,:))) > 1.d-14 .or. &
        maxval(abs(frame(:,:,1)-frame0(:,:,1))) > 1.d-14) error stop 'Cantilever clamp moved'
    if (abs(position(n,2)/tip_exact-1.d0) > 0.005d0) error stop 'Incorrect cantilever tip deflection'
    write(*,'(A,F8.5,A)') 'VFIFE test passed, tip deflection error ',100.d0*abs(position(n,2)/tip_exact-1.d0),'%'
end program test_vfife_beam
