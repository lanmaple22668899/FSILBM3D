program test_cylinder_ibm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ConstParams, only: Pi, BCSymmetric, BCstationary_Wall
    use SolidBody, only: VBodies, read_solid_files, allocate_solid_memory, set_solidbody_parameters, &
        initialise_solid_bodies, FSInteraction_force, Solver, SyncSubstepImpedanceForce
    use VFIFEBeam, only: cross_product
    implicit none
    integer, parameter :: nx=25, ny=25, nz=49, cap=256, side=161*256
    integer, parameter :: boundaries(6) = [BCSymmetric,BCSymmetric,BCSymmetric,BCSymmetric,BCstationary_Wall,BCSymmetric]
    real(8), parameter :: dh=0.25d0, rho=1.d0, uref=0.02d0, alpha=0.03d0
    real(8) :: area, chord, span, ar, u(nz,ny,nx,3), spread(nz,ny,nx,3), offset(3)
    real(8) :: marker_force(3), angular_force(3), marker_power, nodal_power, fluid_force(3)
    real(8) :: net_force(3), net_moment(3), reference(161,3), frames(3,3,161), rotated(3,3)
    real(8) :: old_markers(3,side+cap), marker_velocity(3,side+cap), angle, h
    real(8) :: pre_sync_ext(161,6), pre_solver_pos(161,3)
    integer :: i, node, component, sign

    call read_solid_files('inFlow.dat')
    call allocate_solid_memory(area,chord,span,ar,1,10.d0)
    call set_solidbody_parameters(rho,[uref,0.d0,0.d0],boundaries,1.d0,1.d0,1.d0,10.d0,1.d0,500.d0,uref,1,1.d-3)
    call initialise_solid_bodies(0.d0,[0.d0,0.d0,0.d0])
    associate (cylinder => VBodies(1))
        if (cylinder%v_nelmts /= side+cap) error stop 'Incorrect side/cap marker count'
        if (abs(sum(cylinder%v_Ea(:side))/(-2.d0*alpha*rho)-10.d0*Pi) > 1.d-10) error stop 'Incorrect side quadrature area'
        if (abs(sum(cylinder%v_Ea(side+1:))/(-2.d0*alpha*rho)-0.25d0*Pi) > 1.d-12) error stop 'Incorrect cap quadrature area'
        if (maxval(abs(cylinder%v_Exyz(1,:side)**2+cylinder%v_Exyz(2,:side)**2-0.25d0)) > 1.d-12) &
            error stop 'Incorrect ring radius'
        cylinder%rbm%velful(2:,1) = 0.001d0
        cylinder%rbm%velful(2:,6) = 0.04d0
        cylinder%rbm%xyzful(:,1) = 0.005d0*cylinder%rbm%xyzful(:,3)**2
        call cylinder%CylinderUpdatePosVelArea()
        reference = cylinder%rbm%xyzful(:,1:3)
        frames = cylinder%rbm%triad_nn
        marker_velocity = cylinder%v_Evel
        do i=1,cylinder%v_nelmts
            node = cylinder%marker_node(i)
            offset = cylinder%v_Exyz(:,i)-cylinder%rbm%xyzful(node,1:3)
            if (abs(dot_product(offset,cylinder%ring_normal(:,node))) > 1.d-12) error stop 'Ring tilts off centreline tangent'
        enddo
        h = 1.d-4
        do sign=-1,1,2
            angle = dble(sign)*h*0.04d0
            rotated = reshape([cos(angle),sin(angle),0.d0,-sin(angle),cos(angle),0.d0,0.d0,0.d0,1.d0],[3,3])
            cylinder%rbm%xyzful(:,1:3) = reference + dble(sign)*h*cylinder%rbm%velful(:,1:3)
            do node=2,161
                cylinder%rbm%triad_nn(:,:,node) = matmul(rotated,frames(:,:,node))
            enddo
            call cylinder%CylinderUpdatePosVelArea()
            if (sign < 0) old_markers = cylinder%v_Exyz
        enddo
        if (maxval(abs((cylinder%v_Exyz-old_markers)/(2.d0*h)-marker_velocity)) > 1.d-10) &
            error stop 'Marker velocity disagrees with geometry derivative'
        cylinder%rbm%xyzful(:,1:3) = reference
        cylinder%rbm%triad_nn = frames
        u = 0.d0
        u(:,:,:,1) = uref
        spread = 0.d0
        call FSInteraction_force([1,1],dh,dh,-3.d0,-3.d0,0.d0,nx,ny,nz,boundaries,u,spread)
        marker_force = sum(cylinder%v_Eforce,dim=2)
        angular_force = 0.d0
        marker_power = sum(cylinder%v_Eforce*cylinder%v_Evel)
        nodal_power = sum(cylinder%rbm%extful*cylinder%rbm%velful)
        do component=1,3
            fluid_force(component) = dh**3*sum(spread(:,:,:,component))
        enddo
        do i=1,cylinder%v_nelmts
            angular_force = angular_force + cross_product(cylinder%v_Exyz(:,i),cylinder%v_Eforce(:,i))
        enddo
        net_force = sum(cylinder%rbm%extful(:,1:3),dim=1)
        net_moment = sum(cylinder%rbm%extful(:,4:6),dim=1)
        do node=1,cylinder%rbm%nND
            net_moment = net_moment + cross_product(cylinder%rbm%xyzful(node,1:3),cylinder%rbm%extful(node,1:3))
        enddo
        if (abs(net_moment(3)) < 1.d-3) error stop 'Missing axial hydrodynamic torque'
        if (maxval(abs(net_force-marker_force)) > 1.d-12) error stop 'Incorrect nodal force'
        if (maxval(abs(net_moment-angular_force)) > 1.d-12) error stop 'Incorrect nodal moment'
        if (maxval(abs(fluid_force+marker_force)) > 1.d-7) error stop 'Fluid and structure forces do not balance'
        if (abs(nodal_power-marker_power) > 1.d-12) error stop 'IBM transfer does not preserve work'
        pre_sync_ext = cylinder%rbm%extful
        pre_solver_pos = cylinder%rbm%xyzful(:,1:3)
        call Solver([1,1], dh, 1, dh, dh)
        call SyncSubstepImpedanceForce([1,1], dh, dh, nx, ny, nz, u, spread)
        if (cylinder%rbm%substep_imp%active) error stop 'Substep impedance remained active after sync'
        if (.not. all(ieee_is_finite(u))) error stop 'Nonfinite fluid velocity after impedance sync'
        if (.not. all(ieee_is_finite(cylinder%rbm%velful))) error stop 'Nonfinite structure velocity after impedance sync'
        if (maxval(abs(cylinder%rbm%extful - pre_sync_ext)) <= 1.d-9) error stop 'Substep impedance sync produced no load update'
        marker_force = sum(cylinder%v_Eforce, dim=2)
        net_force = sum(cylinder%rbm%extful(:,1:3), dim=1)
        do component = 1, 3
            fluid_force(component) = dh**3*sum(spread(:,:,:,component))
        enddo
        angular_force = 0.d0
        do i = 1, cylinder%v_nelmts
            angular_force = angular_force + cross_product(cylinder%v_Exyz(:,i), cylinder%v_Eforce(:,i))
        enddo
        net_moment = sum(cylinder%rbm%extful(:,4:6), dim=1)
        do node = 1, cylinder%rbm%nND
            net_moment = net_moment + cross_product(pre_solver_pos(node,:), cylinder%rbm%extful(node,1:3))
        enddo
        if (maxval(abs(net_force - marker_force)) > 1.d-11) error stop 'Post-sync nodal/marker force mismatch'
        if (maxval(abs(fluid_force + net_force)) > 1.d-7) error stop 'Post-sync fluid/structure force imbalance'
        if (maxval(abs(net_moment - angular_force)) > 1.d-10) error stop 'Post-sync moment imbalance'
        write(*,'(A,ES12.4,A,ES12.4)') 'Cylinder test passed, force imbalance ',maxval(abs(fluid_force+net_force)), &
            ', work mismatch ',abs(nodal_power-marker_power)
    end associate
end program test_cylinder_ibm
