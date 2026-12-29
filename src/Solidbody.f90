module SolidBody
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ConstParams
    use SolidSolver
    use VFIFEBeam, only: cross_product, vector_length, concentric_ring_weights, magnetic_field_at, &
                         clear_mutual_magnetic
    use TileNComponents, only: MagTile, magnetTypeHard, magnetTypeSoftConstPerm
    use MagTenseCoupler, only: MagTenseConfig, build_rod_magtense_tiles, solve_magtense_system, &
                               evaluate_magtense_sensor_from_tiles, evaluate_rod_magtense_sensor, &
                               evaluate_inter_cilia_loads
    use ParallelDomain, only: is_root, rank_id, rank_count, slab_bounds, parallel_barrier, parallel_abort, &
                              sum_matrix, max_values
    implicit none
    private
    character(len=16), parameter :: MagTenseExtSignature = 'MAGTENSE-EXT-V1 '
    ! Immersed boundary method parameters
    public :: m_nFish,m_nGroup
    integer:: m_nFish,m_nGroup,m_ntolLBM
    real(8):: m_dtolLBM,m_IBPenaltyAlpha,m_denIn,m_uvwIn(3),m_Aref,m_Eref,m_Fref,m_Lref,m_Pref,m_Tref,m_Uref
    integer:: m_boundaryConditions(1:6)
    integer, parameter :: BodyTypeCylinder = 2, DefaultRingPoints = 256, DefaultCapBands = 8
    integer, parameter :: DefaultSensorRings = 8, DefaultSensorAzimuth = 256
    integer, parameter :: DefaultSensorTiles = 0, DefaultSensorTileType = 1
    integer, allocatable :: m_numX(:),m_numY(:),m_numZ(:),m_fishNum(:)
    real(8), allocatable :: m_XYZo(:,:)
    ! Passive 3-axis magnetic sensor readout (zero feedback to fluid/structure)
    logical :: m_magSensorActive = .false.
    integer :: m_magSensorMode = 2, m_magSensorRings = DefaultSensorRings, m_magSensorAzimuth = DefaultSensorAzimuth
    integer :: m_magSensorTiles = DefaultSensorTiles, m_magSensorTileType = DefaultSensorTileType
    integer :: m_nMagSensors = 0
    real(8) :: m_magSensorScale = 1.d0, m_magSensorDir(3) = [1.d0, 0.d0, 0.d0]
    real(8), allocatable :: m_magSensorPos(:,:), m_magSensorAxes(:,:,:), m_magSensorBase(:,:)
    ! Optional MagTense finite-tile magnetostatics & selectable inter-cilia interaction
    type(MagTenseConfig) :: m_magTense
    integer :: m_magTenseStepCount = 0, m_magTenseNumRods = 0, m_magTenseNumTiles = 0
    logical :: m_magTenseNeedsUpdate = .true., m_magTenseTilesValid = .false.
    type(MagTile), allocatable :: m_magTenseTiles(:)
    integer, allocatable :: m_magTenseRodIds(:), m_magTenseStart(:), m_magTenseEnd(:)
    ! Compact per-section-ring magnetic dipole spatial snapshot output (DatMag/)
    logical :: m_magOutActive = .false.
    integer :: m_magOutMode = 2, m_magOutRings = DefaultSensorRings, m_magOutAzimuth = DefaultSensorAzimuth
    integer :: m_magOutStride = 1
    real(8) :: m_magOutScale = 1.d0, m_magOutDir(3) = [1.d0, 0.d0, 0.d0]
    ! nFish     number of bodies
    ! ntolLBM maximum number of iterations for IB force calculation
    ! dtolIBM   tolerance for IB force calculation
    ! Pbeta     coefficient in penalty force calculation
    public :: VBodies,read_solid_files,allocate_solid_memory,Initialise_solid_bodies,Write_solid_v_bodies,FSInteraction_force, &
              SyncSubstepImpedanceForce,Calculate_Solid_params,Solver,Write_solid_cont,Read_solid_cont,write_solid_field, &
              Write_magtense_cont_ext,Read_magtense_cont_ext, &
              Write_solid_Check, write_solid_Information,calculate_reference_params,set_solidbody_parameters, &
              write_magnetic_sensor_titles, write_magnetic_sensors, write_magnetic_dipoles
    type :: VirtualBody
        type(BeamSolver):: rbm
        ! vitural body in which fluid ID
        integer :: v_carrierFluidId
        !!!virtual infomation
        !!!virtual body surface
        integer :: v_nelmts
        integer :: v_type
        ! v_type
        ! -1 body given by surface mesh
        ! 1 plate given by line mesh
        ! 0 rod with line markers
        ! 2 circular surface surrounding a centreline
        integer :: ring_points = DefaultRingPoints, cap_bands = DefaultCapBands
        integer :: ix_min = 1, ix_max = huge(1)
        real(8) :: radius
        integer :: v_move = 0 ! 0 stationary 1 moving
        integer :: count_Interp = 0
        real(8), allocatable :: v_Exyz0(:, :) ! initial element center (x, y, z), required for type 3
        real(8), allocatable :: v_Exyz(:, :) ! element center (x, y, z)
        real(8), allocatable :: v_Ea(:) ! element area
        !area center with equal weight on both sides
        real(8), allocatable :: v_Evel(:, :)
        real(8), allocatable :: v_Eforce(:, :) ! element center (x, y, z)
        integer(2), allocatable :: v_Ei(:, :) ! element stencial integer index [ix-1,ix,ix1,ix2, iy-1,iy,iy1,iy2, iz-1,iz,iz1,iz2]
        real(4), allocatable :: v_Ew(:, :) ! element stential weight [wx-1, wx, wx1, wx2, wy-1, wy, wy1, wy2, wz-1, wz, wz1, wz2]
        !calculated using central linear and angular velocities
        integer,allocatable :: vtor(:)! of size fake_npts
        integer,allocatable :: rtov(:)! of size real_npts+1
        integer, allocatable :: marker_node(:)
        real(8), allocatable :: marker_radial(:,:), marker_area(:)
        real(8), allocatable :: ring_normal(:,:), inverse_tangent_span(:)
        real(8) :: last_imp_coeff = 0.d0
        real(8), allocatable :: step_width(:)
        
    contains
        procedure :: Initialise => Initialise_
        procedure :: PlateBuild => PlateBuild_
        procedure :: RodBuild => RodBuild_
        procedure :: CylinderBuild => CylinderBuild_
        procedure :: SurfaceBuild => SurfaceBuild_
        procedure :: UpdatePosVelArea => UpdatePosVelArea_
        procedure :: PlateUpdatePosVelArea => PlateUpdatePosVelArea_
        procedure :: RodUpdatePosVelArea => RodUpdatePosVelArea_
        procedure :: CylinderUpdatePosVelArea => CylinderUpdatePosVelArea_
        procedure :: SurfaceBuildPosVelArea => SurfaceBuildPosVelArea_
        procedure :: SurfaceUpdatePosVel => SurfaceUpdatePosVel_
        procedure :: Write_body => Write_body_
        procedure :: PlateWrite_body => PlateWrite_body_
        procedure :: RodWrite_body => RodWrite_body_
        procedure :: CylinderWrite_body => CylinderWrite_body_
        procedure :: SurfaceWrite_body => SurfaceWrite_body_
        procedure :: UpdateElmtInterp => UpdateElmtInterp_
        procedure :: PenaltyForce => PenaltyForce_
        procedure :: FluidVolumeForce => FluidVolumeForce_
        procedure :: PrepareSubstepImpedance => PrepareSubstepImpedance_
        procedure :: ApplySubstepImpedanceSync => ApplySubstepImpedanceSync_
        procedure :: vtor_f => vtor_
    end type VirtualBody
    type(VirtualBody), allocatable :: VBodies(:)

    type :: MagTenseRodWork
        type(MagTile), allocatable :: tiles(:)
        integer, allocatable :: elem_map(:)
        real(8), allocatable :: centers(:,:), radii(:)
    end type MagTenseRodWork

    contains

    SUBROUTINE read_solid_files(filename)
        ! read global body parameters
        implicit none
        character(LEN=*),intent(in):: filename
        character(LEN=256):: buffer
        real(8):: dampK,dampM,magR,mag_dir(3),mag_b0(3),mag_bc(3),mag_bs(3),mag_freq,mag_phase_deg,phase_grad_deg(3)
        real(8):: s_scale, s_dir(3), s_pos(3), s_axes(3,3), col_len
        real(8):: o_scale, o_dir(3)
        integer:: isKB, s_idx, col_idx, o_mode, o_rings, o_azimuth, o_stride, ch_idx, ch_code
        logical:: has_mag, has_sensor, has_mag_out, has_magtense
        integer:: mt_interact, mt_grad, mt_ntiles, mt_ttype, mt_stride, mt_mtype, mt_maxit
        real(8):: mt_selfR, mt_dir(3), mt_mure, mt_muro, mt_maxerr, mt_len
        character(len=256):: tok_lower
        integer:: iFish,ifishGroup,t_ring_points,t_cap_bands,ios,comment,ntok
        character(LEN=40) :: t_FEmeshName,keywordstr
        integer:: t_iBodyModel,t_iBodyType,t_isMotionGiven(6)
        real(8):: t_denR,t_psR,t_EmR,t_tcR,t_St
        real(8):: t_freq,firstXYZ(1:3),deltaXYZ(1:3)
        real(8):: t_initXYZVel(3),t_XYZAmpl(3),t_XYZPhi(3),t_AoAo(3),t_AoAAmpl(3),t_AoAPhi(3)
        integer:: order1=0,order2=0,order3=0,lineX,lineY,lineZ
        character(LEN=40),allocatable:: FEmeshName(:)
        integer,allocatable:: iBodyModel(:),iBodyType(:),isMotionGiven(:,:),ring_points(:),cap_bands(:)
        real(8),allocatable:: denR(:),psR(:),EmR(:),tcR(:)
        real(8),allocatable:: initXYZVel(:,:),XYZAmpl(:,:),XYZPhi(:,:),freq(:),St(:)
        real(8),allocatable:: AoAo(:,:),AoAAmpl(:,:),AoAPhi(:,:)
        ! read body parameters from inflow file
        open(unit=111, file=filename, status='old', action='read')
        keywordstr = 'SolidBody'
        call found_keyword(111,keywordstr)
        ! Header line 1: IBPenaltyAlpha [dampK [dampM]]
        call readNextData(111, buffer)
        comment = index(buffer,'!')
        if (comment > 0) buffer(comment:) = ' '
        if (len_trim(buffer) == 0) error stop 'Empty SolidBody header line'
        dampK = 0.d0
        dampM = 0.d0
        read(buffer,*,iostat=ios) m_IBPenaltyAlpha, dampK, dampM
        if (ios > 0) error stop 'Invalid SolidBody header line: expected alpha [dampK [dampM]]'
        if(m_IBPenaltyAlpha.le.1.d-6) then
            write(*,*) 'ERROR: IBPenaltyalpha should be positive (default 1)', m_IBPenaltyAlpha
            stop
        endif
        if (dampK < 0.d0 .or. dampM < 0.d0) error stop 'Solid damping parameters dampK and dampM must be nonnegative'
        ! Header line 2: nFish nGroup [0]
        call readNextData(111, buffer)
        comment = index(buffer,'!')
        if (comment > 0) buffer(comment:) = ' '
        if (len_trim(buffer) == 0) error stop 'Empty SolidBody count line'
        m_nFish = -1
        m_nGroup = -1
        isKB = 0
        read(buffer,*,iostat=ios) m_nFish, m_nGroup, isKB
        if (ios > 0 .or. m_nFish < 0 .or. m_nGroup < 0 .or. (m_nFish > 0 .and. m_nGroup == 0)) &
            error stop 'Invalid SolidBody count line: expected nFish nGroup [0]'
        if (isKB /= 0) error stop 'Legacy isKB/=0 mode has been removed; use direct material ratios (0 or omit)'
        ! set solid solver global parameters
        call Set_SolidSolver_Params(dampK,dampM)
        allocate(FEmeshName(m_nFish),m_fishNum(m_nGroup+1),iBodyModel(m_nFish),iBodyType(m_nFish),isMotionGiven(6,m_nFish), &
                ring_points(m_nFish),cap_bands(m_nFish), &
                denR(m_nFish),psR(m_nFish),EmR(m_nFish),tcR(m_nFish),initXYZVel(3,m_nFish), &
                m_XYZo(3,m_nFish),m_numX(m_nGroup),m_numY(m_nGroup),m_numZ(m_nGroup),XYZAmpl(3,m_nFish),XYZPhi(3,m_nFish), &
                freq(m_nFish),St(m_nFish),AoAo(3,m_nFish),AoAAmpl(3,m_nFish),AoAPhi(3,m_nFish))
        EmR = 0.d0
        tcR = 0.d0
        ! read fish parameters for each type
        m_fishNum(1)=1
        do ifishGroup = 1,m_nGroup
            call readNextData(111, buffer)
            read(buffer,*)    m_fishNum(ifishGroup+1),m_numX(ifishGroup),m_numY(ifishGroup),m_numZ(ifishGroup)
            if (m_numX(ifishGroup) < 1 .or. m_numY(ifishGroup) < 1 .or. m_numZ(ifishGroup) < 1) &
                error stop 'SolidBody array dimensions numX, numY, numZ must all be >= 1'
            call readNextData(111, buffer)
            read(buffer,*)    t_FEmeshName
            call readNextData(111, buffer)
            read(buffer,*)    t_iBodyModel,t_iBodyType
            t_ring_points = DefaultRingPoints
            t_cap_bands = DefaultCapBands
            if (t_iBodyType == BodyTypeCylinder) then
                comment = index(buffer,'!')
                if (comment > 0) buffer(comment:) = ' '
                read(buffer,*,iostat=ios) t_iBodyModel,t_iBodyType,t_ring_points,t_cap_bands
                if (ios > 0 .or. t_ring_points < 3 .or. t_cap_bands < 0) &
                    error stop 'Invalid circular rod marker counts'
            endif
            if (t_iBodyModel == 2) &
                error stop 'Legacy FEM model (2) has been removed; use VFIFE (3) or rigid body (1)'
            call readNextData(111, buffer)
            read(buffer,*)    t_isMotionGiven(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_isMotionGiven(4:6)
            call readNextData(111, buffer)
            read(buffer,*)    t_denR,t_psR
            call readNextData(111, buffer)
            read(buffer,*)    t_EmR,t_tcR
            call readNextData(111, buffer)
            read(buffer,*)    t_freq,t_St
            call readNextData(111, buffer)
            read(buffer,*)    firstXYZ(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    deltaXYZ(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_initXYZVel(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_XYZAmpl(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_XYZPhi(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAo(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAAmpl(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAPhi(1:3)
            if(ifishGroup .lt. m_nGroup) call readequal(111)
            order1 = order1 + m_fishNum(ifishGroup  );
            order2 = order2 + m_fishNum(ifishGroup+1);
            ! read parameters for each fish
            do iFish=order1,order2
                FEmeshName(iFish) = t_FEmeshName
                iBodyModel(iFish) = t_iBodyModel
                iBodyType (iFish) = t_iBodyType
                ring_points(iFish) = t_ring_points
                cap_bands(iFish) = t_cap_bands
                isMotionGiven(1:6,iFish)=t_isMotionGiven(1:6)
                denR(iFish)= t_denR
                psR(iFish) = t_psR
                EmR(iFish) = t_EmR
                tcR(iFish) = t_tcR
                freq(iFish) = t_freq
                St(iFish) = t_St
                initXYZVel(1:3,iFish)= t_initXYZVel(1:3)
                XYZAmpl(1:3,iFish) = t_XYZAmpl(1:3)
                XYZPhi(1:3,iFish)  = t_XYZPhi(1:3)
                AoAo(1:3,iFish)    = t_AoAo(1:3)
                AoAAmpl(1:3,iFish) = t_AoAAmpl(1:3)
                AoAPhi(1:3,iFish)  = t_AoAPhi(1:3)
                ! calculate the initial location for each fish
                order3 = iFish - order1
                lineX  = mod(order3, m_numX(ifishGroup))
                lineY  = mod(order3 / m_numX(ifishGroup), m_numY(ifishGroup))
                lineZ  = order3 / (m_numX(ifishGroup) * m_numY(ifishGroup))
                m_XYZo(1,iFish) = firstXYZ(1) + deltaXYZ(1) * lineX
                m_XYZo(2,iFish) = firstXYZ(2) + deltaXYZ(2) * lineY
                m_XYZo(3,iFish) = firstXYZ(3) + deltaXYZ(3) * lineZ
            enddo
        enddo
        close(111)
        ! allocate bodies memory
        allocate(VBodies(m_nFish))
        do iFish = 1,m_nFish
            VBodies(iFish)%v_type = iBodyType(iFish)
            if (iBodyModel(iFish) == BodyModelVFIFE .and. iBodyType(iFish) /= BodyTypeCylinder) &
                error stop 'VFIFE requires the circular rod body type (2)'
            if (iBodyType(iFish) == BodyTypeCylinder) then
                if (iBodyModel(iFish) /= BodyModelVFIFE .and. iBodyModel(iFish) /= 1) &
                    error stop 'Circular rod supports the VFIFE (3) and fixed rigid (1) models'
                if (any(initXYZVel(:,iFish) /= 0.d0) .or. any(XYZAmpl(:,iFish) /= 0.d0) .or. &
                    any(AoAAmpl(:,iFish) /= 0.d0)) error stop 'Circular rod requires a stationary root'
                VBodies(iFish)%rbm%circular_section = .true.
                VBodies(iFish)%ring_points = ring_points(iFish)
                VBodies(iFish)%cap_bands = cap_bands(iFish)
            endif
            if (iBodyType(iFish).eq.-1) then
                call SurfacetoBeam_write(FEmeshName(iFish))
            endif
            call VBodies(iFish)%rbm%SetSolver(FEmeshName(iFish),&
                iBodyModel(iFish),isMotionGiven(1:6,iFish), &
                denR(iFish),EmR(iFish),psR(iFish),tcR(iFish),St(iFish), &
                freq(iFish),initXYZVel(1:3,iFish),m_XYZo(1:3,iFish),XYZAmpl(1:3,iFish),XYZPhi(1:3,iFish), &
                AoAo(1:3,iFish),AoAAmpl(1:3,iFish),AoAPhi(1:3,iFish))
        enddo
        ! Optional MagneticDipole section (uniformly magnetized hard-magnetic VFIFE cilia)
        mag_dir = [1.d0, 0.d0, 0.d0]
        open(unit=111, file=filename, status='old', action='read')
        call found_optional_keyword(111, 'MagneticDipole', has_mag)
        if (has_mag) then
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (len_trim(buffer) == 0) error stop 'Empty MagneticDipole strength line'
            mag_dir = [1.d0, 0.d0, 0.d0]
            ntok = count_tokens(buffer)
            if (ntok == 1) then
                read(buffer, *, iostat=ios) magR
            elseif (ntok == 4) then
                read(buffer, *, iostat=ios) magR, mag_dir(1:3)
            else
                error stop 'Invalid MagneticDipole line 1: expected 1 value (magR) or 4 values (magR mx my mz)'
            endif
            if (ios /= 0 .or. (.not. ieee_is_finite(magR)) .or. magR < 0.d0 .or. &
                (.not. all(ieee_is_finite(mag_dir)))) &
                error stop 'Invalid MagneticDipole line 1: expected finite nonnegative magR and optional direction'

            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (count_tokens(buffer) /= 3) &
                error stop 'Invalid MagneticDipole line 2: expected 3 values b_const(1:3)'
            read(buffer, *, iostat=ios) mag_b0(1:3)
            if (ios /= 0 .or. (.not. all(ieee_is_finite(mag_b0)))) &
                error stop 'Invalid MagneticDipole line 2: expected 3 finite values b_const(1:3)'

            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (count_tokens(buffer) /= 3) &
                error stop 'Invalid MagneticDipole line 3: expected 3 values b_cos(1:3)'
            read(buffer, *, iostat=ios) mag_bc(1:3)
            if (ios /= 0 .or. (.not. all(ieee_is_finite(mag_bc)))) &
                error stop 'Invalid MagneticDipole line 3: expected 3 finite values b_cos(1:3)'

            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (count_tokens(buffer) /= 3) &
                error stop 'Invalid MagneticDipole line 4: expected 3 values b_sin(1:3)'
            read(buffer, *, iostat=ios) mag_bs(1:3)
            if (ios /= 0 .or. (.not. all(ieee_is_finite(mag_bs)))) &
                error stop 'Invalid MagneticDipole line 4: expected 3 finite values b_sin(1:3)'

            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (len_trim(buffer) == 0) error stop 'Empty MagneticDipole frequency/phase line'
            mag_phase_deg = 0.d0
            phase_grad_deg = 0.d0
            ntok = count_tokens(buffer)
            if (ntok == 2) then
                read(buffer, *, iostat=ios) mag_freq, mag_phase_deg
            elseif (ntok == 5) then
                read(buffer, *, iostat=ios) mag_freq, mag_phase_deg, phase_grad_deg(1:3)
            else
                error stop 'Invalid MagneticDipole line 5: expected 2 values (freq phase_deg) or 5 values (freq phase_deg gx gy gz)'
            endif
            if (ios /= 0 .or. (.not. ieee_is_finite(mag_freq)) .or. mag_freq < 0.d0 .or. &
                (.not. ieee_is_finite(mag_phase_deg)) .or. (.not. all(ieee_is_finite(phase_grad_deg)))) &
                error stop 'Invalid MagneticDipole line 5: expected finite nonnegative freq and finite phase values'

            if (m_nFish > 0) then
                do iFish = 1, m_nFish
                    if (iBodyModel(iFish) == BodyModelVFIFE) then
                        call VBodies(iFish)%rbm%SetMagnetic(magR, mag_dir, mag_b0, mag_bc, mag_bs, mag_freq, &
                            mag_phase_deg + dot_product(phase_grad_deg, m_XYZo(1:3,iFish) - m_XYZo(1:3,1)))
                    endif
                enddo
            endif
        endif
        ! Optional MagneticSensor section (mode 1 = point, 2 = section rings, 3 = MagTense 3D tiles)
        m_magSensorActive = .false.
        m_nMagSensors = 0
        m_magSensorMode = 2
        m_magSensorRings = DefaultSensorRings
        m_magSensorAzimuth = DefaultSensorAzimuth
        m_magSensorTiles = DefaultSensorTiles
        m_magSensorTileType = DefaultSensorTileType
        m_magSensorScale = 1.d0
        m_magSensorDir = [1.d0, 0.d0, 0.d0]
        if (allocated(m_magSensorPos)) deallocate(m_magSensorPos, m_magSensorAxes, m_magSensorBase)
        call found_optional_keyword(111, 'MagneticSensor', has_sensor)
        if (has_sensor) then
            if (m_nFish <= 0 .or. .not. any(VBodies(:)%rbm%circular_section)) &
                error stop 'MagneticSensor requires at least one circular VFIFE/cylinder body'
            ! Line 1: sensor_mode [param1 [param2]]
            !   mode 1: point dipole
            !   mode 2: section rings [n_rings n_azimuth]
            !   mode 3: MagTense finite tiles [n_tiles [tile_type]] (tile_type: 1=cylinder, 2=prism)
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            m_magSensorRings = DefaultSensorRings
            m_magSensorAzimuth = DefaultSensorAzimuth
            m_magSensorTiles = DefaultSensorTiles
            m_magSensorTileType = DefaultSensorTileType
            if (ntok == 1) then
                read(buffer, *, iostat=ios) m_magSensorMode
            elseif (ntok == 2) then
                read(buffer, *, iostat=ios) m_magSensorMode, m_magSensorTiles
                if (m_magSensorMode /= 3) &
                    error stop 'Invalid MagneticSensor line 1: 2-integer form is only valid for mode 3 (3 n_tiles)'
            elseif (ntok == 3) then
                read(buffer, *, iostat=ios) m_magSensorMode, s_idx, col_idx
                if (m_magSensorMode == 2) then
                    m_magSensorRings = s_idx
                    m_magSensorAzimuth = col_idx
                elseif (m_magSensorMode == 3) then
                    m_magSensorTiles = s_idx
                    m_magSensorTileType = col_idx
                else
                    error stop 'Invalid MagneticSensor line 1: 3-integer form is only valid for mode 2 or 3'
                endif
            else
                error stop 'Invalid MagneticSensor line 1: expected 1..3 integers'
            endif
            if (ios /= 0 .or. (m_magSensorMode /= 1 .and. m_magSensorMode /= 2 .and. m_magSensorMode /= 3)) &
                error stop 'Invalid MagneticSensor mode: expected 1 (point), 2 (section rings), or 3 (MagTense)'
            if (m_magSensorMode == 2 .and. (m_magSensorRings < 1 .or. m_magSensorAzimuth < 3)) &
                error stop 'Invalid MagneticSensor discretization: require n_rings >= 1 and n_azimuth >= 3'
            if (m_magSensorMode == 3) then
                if (m_magSensorTiles < 0) &
                    error stop 'Invalid MagneticSensor MagTense tile count: require n_tiles >= 0 (0=nEL)'
                if (m_magSensorTileType /= 1 .and. m_magSensorTileType /= 2) &
                    error stop 'Invalid MagneticSensor MagTense tile_type: expected 1 (cylinder) or 2 (prism)'
            endif

            ! Line 2: b_scale [mx my mz] (1.0 -> B/(mu0*Mr); Br in Tesla -> physical B in Tesla)
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            s_dir = mag_dir
            if (ntok == 1) then
                read(buffer, *, iostat=ios) s_scale
            elseif (ntok == 4) then
                read(buffer, *, iostat=ios) s_scale, s_dir(1:3)
            else
                error stop 'Invalid MagneticSensor line 2: expected 1 value (b_scale) or 4 values (b_scale mx my mz)'
            endif
            if (ios /= 0 .or. (.not. ieee_is_finite(s_scale)) .or. s_scale <= 0.d0 .or. &
                (.not. all(ieee_is_finite(s_dir)))) &
                error stop 'Invalid MagneticSensor line 2: require finite b_scale > 0 and finite direction'
            col_len = vector_length(s_dir)
            if (col_len <= 1.d-12) error stop 'MagneticSensor requires a nonzero magnetization direction'
            m_magSensorScale = s_scale
            m_magSensorDir = s_dir / col_len

            ! Line 3: n_sensors
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            if (count_tokens(buffer) /= 1) error stop 'Invalid MagneticSensor line 3: expected 1 integer (n_sensors)'
            read(buffer, *, iostat=ios) m_nMagSensors
            if (ios /= 0 .or. m_nMagSensors < 1) error stop 'Invalid MagneticSensor count: require n_sensors >= 1'

            allocate(m_magSensorPos(3, m_nMagSensors), m_magSensorAxes(3, 3, m_nMagSensors), m_magSensorBase(3, m_nMagSensors))
            m_magSensorBase = 0.d0
            do s_idx = 1, m_nMagSensors
                call readNextData(111, buffer)
                comment = index(buffer, '!')
                if (comment > 0) buffer(comment:) = ' '
                ntok = count_tokens(buffer)
                s_axes = reshape([1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
                if (ntok == 3) then
                    read(buffer, *, iostat=ios) s_pos(1:3)
                elseif (ntok == 12) then
                    read(buffer, *, iostat=ios) s_pos(1:3), s_axes(1:3,1), s_axes(1:3,2), s_axes(1:3,3)
                else
                    error stop 'Invalid MagneticSensor entry: expected 3 values (x y z) or 12 values (pos + 3 axis vectors)'
                endif
                if (ios /= 0 .or. (.not. all(ieee_is_finite(s_pos))) .or. &
                    (.not. all(ieee_is_finite(s_axes)))) &
                    error stop 'Failed to parse finite MagneticSensor position/orientation line'
                do col_idx = 1, 3
                    col_len = vector_length(s_axes(:,col_idx))
                    if (col_len <= 1.d-12) error stop 'MagneticSensor axis vector must be nonzero'
                    s_axes(:,col_idx) = s_axes(:,col_idx) / col_len
                enddo
                if (abs(dot_product(s_axes(:,1), s_axes(:,2))) > 1.d-6 .or. &
                    abs(dot_product(s_axes(:,1), s_axes(:,3))) > 1.d-6 .or. &
                    abs(dot_product(s_axes(:,2), s_axes(:,3))) > 1.d-6) &
                    error stop 'MagneticSensor orientation axes must be mutually orthogonal'
                m_magSensorPos(:, s_idx) = s_pos
                m_magSensorAxes(:,:, s_idx) = s_axes
            enddo
            m_magSensorActive = .true.
        endif
        ! Optional MagneticOutput section (compact per-section-ring dipole snapshot output to ./DatMag/)
        m_magOutActive = .false.
        m_magOutMode = 2
        m_magOutRings = DefaultSensorRings
        m_magOutAzimuth = DefaultSensorAzimuth
        m_magOutStride = 1
        m_magOutScale = 1.d0
        m_magOutDir = [1.d0, 0.d0, 0.d0]
        call found_optional_keyword(111, 'MagneticOutput', has_mag_out)
        if (has_mag_out) then
            if (m_nFish <= 0 .or. .not. any(VBodies(:)%rbm%circular_section)) &
                error stop 'MagneticOutput requires at least one circular VFIFE/cylinder body'
            ! Line 1: mode [n_rings n_azimuth] (0 inherits from MagneticSensor)
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            o_rings = DefaultSensorRings
            o_azimuth = DefaultSensorAzimuth
            if (ntok == 1) then
                read(buffer, *, iostat=ios) o_mode
                if (ios /= 0 .or. (o_mode /= 0 .and. o_mode /= 1 .and. o_mode /= 2)) &
                    error stop 'Invalid MagneticOutput line 1: expected mode 0, 1, or 2'
            elseif (ntok == 3) then
                read(buffer, *, iostat=ios) o_mode, o_rings, o_azimuth
                if (ios /= 0 .or. (o_mode /= 1 .and. o_mode /= 2)) &
                    error stop 'Invalid MagneticOutput line 1: 3-value form requires mode 1 or 2'
                if (o_rings < 1 .or. o_azimuth < 3) &
                    error stop 'Invalid MagneticOutput discretization: require n_rings >= 1 and n_azimuth >= 3'
            else
                error stop 'Invalid MagneticOutput line 1: expected 1 integer (mode) or 3 integers (mode n_rings n_azimuth)'
            endif
            if (o_mode == 0) then
                if (.not. m_magSensorActive) &
                    error stop 'MagneticOutput mode 0 requires an active MagneticSensor section'
                if (m_magSensorMode == 3) then
                    m_magOutMode = 2
                    m_magOutRings = DefaultSensorRings
                    m_magOutAzimuth = DefaultSensorAzimuth
                else
                    m_magOutMode = m_magSensorMode
                    m_magOutRings = m_magSensorRings
                    m_magOutAzimuth = m_magSensorAzimuth
                endif
            else
                m_magOutMode = o_mode
                m_magOutRings = o_rings
                m_magOutAzimuth = o_azimuth
            endif

            ! Line 2: m_scale [mx my mz] (0 inherits MagneticSensor scale, or 1.0 if inactive)
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            if (m_magSensorActive) then
                o_dir = m_magSensorDir
            else
                o_dir = mag_dir
            endif
            if (ntok == 1) then
                read(buffer, *, iostat=ios) o_scale
            elseif (ntok == 4) then
                read(buffer, *, iostat=ios) o_scale, o_dir(1:3)
            else
                error stop 'Invalid MagneticOutput line 2: expected 1 value (m_scale) or 4 values (m_scale mx my mz)'
            endif
            if (ios /= 0 .or. (.not. ieee_is_finite(o_scale)) .or. o_scale < 0.d0 .or. &
                (.not. all(ieee_is_finite(o_dir)))) &
                error stop 'Invalid MagneticOutput line 2: require finite m_scale >= 0 and finite direction'
            if (o_scale == 0.d0) then
                if (m_magSensorActive) then
                    m_magOutScale = m_magSensorScale
                else
                    m_magOutScale = 1.d0
                endif
            else
                m_magOutScale = o_scale
            endif
            col_len = vector_length(o_dir)
            if (col_len <= 1.d-12) error stop 'MagneticOutput requires a nonzero magnetization direction'
            m_magOutDir = o_dir / col_len

            ! Line 3 (optional): stride >= 1 (or ENDMagneticOutput terminator)
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            tok_lower = adjustl(buffer)
            do ch_idx = 1, len_trim(tok_lower)
                ch_code = iachar(tok_lower(ch_idx:ch_idx))
                if (ch_code >= iachar('A') .and. ch_code <= iachar('Z')) tok_lower(ch_idx:ch_idx) = achar(ch_code + 32)
            enddo
            if (trim(tok_lower) == 'endmagneticoutput') then
                m_magOutStride = 1
            else
                if (count_tokens(buffer) /= 1) &
                    error stop 'Invalid MagneticOutput line 3: expected 1 positive integer (stride)'
                read(buffer, *, iostat=ios) o_stride
                if (ios /= 0 .or. o_stride < 1) &
                    error stop 'Invalid MagneticOutput stride: require stride >= 1'
                m_magOutStride = o_stride
            endif
            m_magOutActive = .true.
        endif
        ! Optional MagTense section (finite-tile self-consistent magnetostatics & selectable inter-cilia coupling)
        m_magTense = MagTenseConfig()
        m_magTenseStepCount = 0
        m_magTenseNeedsUpdate = .true.
        m_magTenseTilesValid = .false.
        if (allocated(m_magTenseTiles)) deallocate(m_magTenseTiles)
        if (allocated(m_magTenseRodIds)) deallocate(m_magTenseRodIds, m_magTenseStart, m_magTenseEnd)
        call found_optional_keyword(111, 'MagTense', has_magtense)
        if (has_magtense) then
            if (m_nFish <= 0 .or. .not. any(VBodies(:)%rbm%circular_section)) &
                error stop 'MagTense requires at least one circular VFIFE/cylinder body'
            ! Line 1: interact_mode [enable_grad_force]
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            mt_grad = 1
            if (ntok == 1) then
                read(buffer, *, iostat=ios) mt_interact
            elseif (ntok == 2) then
                read(buffer, *, iostat=ios) mt_interact, mt_grad
            else
                error stop 'Invalid MagTense line 1: expected interact_mode [enable_grad_force]'
            endif
            if (ios /= 0 .or. (mt_interact /= 0 .and. mt_interact /= 1) .or. &
                (mt_grad /= 0 .and. mt_grad /= 1)) &
                error stop 'Invalid MagTense line 1: interact_mode and enable_grad_force must be 0 or 1'

            ! Line 2: n_tiles [tile_type [update_stride]]
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            mt_ttype = 1
            mt_stride = 1
            if (ntok == 1) then
                read(buffer, *, iostat=ios) mt_ntiles
            elseif (ntok == 2) then
                read(buffer, *, iostat=ios) mt_ntiles, mt_ttype
            elseif (ntok == 3) then
                read(buffer, *, iostat=ios) mt_ntiles, mt_ttype, mt_stride
            else
                error stop 'Invalid MagTense line 2: expected n_tiles [tile_type [update_stride]]'
            endif
            if (ios /= 0 .or. mt_ntiles < 0 .or. (mt_ttype /= 1 .and. mt_ttype /= 2) .or. mt_stride < 1) &
                error stop 'Invalid MagTense line 2: require n_tiles>=0, tile_type in {1,2}, update_stride>=1'

            ! Line 3: mag_self_R [mx my mz]
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            ntok = count_tokens(buffer)
            if (m_magSensorActive) then
                mt_dir = m_magSensorDir
            else
                mt_dir = mag_dir
            endif
            if (ntok == 1) then
                read(buffer, *, iostat=ios) mt_selfR
            elseif (ntok == 4) then
                read(buffer, *, iostat=ios) mt_selfR, mt_dir(1:3)
            else
                error stop 'Invalid MagTense line 3: expected mag_self_R [mx my mz]'
            endif
            if (ios /= 0 .or. (.not. ieee_is_finite(mt_selfR)) .or. mt_selfR < 0.d0 .or. &
                (.not. all(ieee_is_finite(mt_dir)))) &
                error stop 'Invalid MagTense line 3: require finite mag_self_R >= 0 and finite direction'
            mt_len = vector_length(mt_dir)
            if (mt_len <= 1.d-12) error stop 'MagTense requires a nonzero magnetization direction'
            mt_dir = mt_dir / mt_len

            ! Line 4 (optional before ENDMagTense): magnet_type mu_r_ea [mu_r_oa [max_err max_it]]
            mt_mtype = magnetTypeHard
            mt_mure = 1.d0
            mt_muro = 1.d0
            mt_maxerr = 1.d-6
            mt_maxit = 100
            call readNextData(111, buffer)
            comment = index(buffer, '!')
            if (comment > 0) buffer(comment:) = ' '
            tok_lower = adjustl(buffer)
            do ch_idx = 1, len_trim(tok_lower)
                ch_code = iachar(tok_lower(ch_idx:ch_idx))
                if (ch_code >= iachar('A') .and. ch_code <= iachar('Z')) tok_lower(ch_idx:ch_idx) = achar(ch_code + 32)
            enddo
            if (trim(tok_lower) /= 'endmagtense') then
                ntok = count_tokens(buffer)
                if (ntok == 2) then
                    read(buffer, *, iostat=ios) mt_mtype, mt_mure
                    mt_muro = mt_mure
                elseif (ntok == 3) then
                    read(buffer, *, iostat=ios) mt_mtype, mt_mure, mt_muro
                elseif (ntok == 5) then
                    read(buffer, *, iostat=ios) mt_mtype, mt_mure, mt_muro, mt_maxerr, mt_maxit
                else
                    error stop 'Invalid MagTense line 4: expected magnet_type mu_r_ea [mu_r_oa [max_err max_it]]'
                endif
                if (ios /= 0 .or. (mt_mtype /= magnetTypeHard .and. mt_mtype /= magnetTypeSoftConstPerm) .or. &
                    (.not. ieee_is_finite(mt_mure)) .or. (.not. ieee_is_finite(mt_muro)) .or. &
                    mt_mure < 1.d0 .or. mt_muro < 1.d0 .or. &
                    (.not. ieee_is_finite(mt_maxerr)) .or. mt_maxerr <= 0.d0 .or. mt_maxit < 1) &
                    error stop 'Invalid MagTense line 4: require magnet_type in {1,3}, mu_r>=1, max_err>0, max_it>=1'
            endif

            m_magTense%active = .true.
            m_magTense%interact_mode = mt_interact
            m_magTense%enable_grad_force = (mt_grad == 1)
            m_magTense%n_tiles = mt_ntiles
            m_magTense%tile_type = mt_ttype
            m_magTense%update_stride = mt_stride
            m_magTense%mag_self_R = mt_selfR
            m_magTense%mag_dir = mt_dir
            m_magTense%magnet_type = mt_mtype
            m_magTense%mu_r_ea = mt_mure
            m_magTense%mu_r_oa = mt_muro
            m_magTense%max_err = mt_maxerr
            m_magTense%max_it = mt_maxit
        endif
        close(111)
    end subroutine read_solid_files


    SUBROUTINE calculate_reference_params(flow)
        USE ConstParams
        USE FlowCondition, only: FlowCondType
        implicit none
        type(FlowCondType),intent(inout):: flow
        integer:: iFish
        real(8):: nUref(1:m_nFish)
        ! reference length
        if(flow%LrefType==0) then
            if(m_nFish.eq.0) then
                flow%Lref = 1.d0
                if (is_root) write(*,*) 'LrefType and nFish is 0, Lref is adjusted to 1'
            else
                flow%Lref = flow%Lchod
            endif
        else
            if (is_root) write(*,*) 'Use input reference length'
        endif
        ! reference velocity
        if(flow%UrefType==0) then
            flow%Uref = dabs(flow%uvwIn(1))
        elseif(flow%UrefType==1) then
            flow%Uref = dabs(flow%uvwIn(2))
        elseif(flow%UrefType==2) then
            flow%Uref = dabs(flow%uvwIn(3))
        elseif(flow%UrefType==3) then
            flow%Uref = dsqrt(flow%uvwIn(1)**2 + flow%uvwIn(2)**2 + flow%uvwIn(3)**2)
        elseif(flow%UrefType==4) then
            if (flow%velocityKind .eq. 2) then
                flow%Uref = dabs(flow%shearRateIn(1))  ! flow%shearRateIn(1) is Velocity Amplitude
            else
                write(*,*) 'oscillatory flow must set velocityKind to 2'
                stop
            endif
        elseif(flow%UrefType==5) then
            flow%Uref = flow%Lref * max(MAXVAL(VBodies(:)%rbm%Freq), MAXVAL(VBodies(:)%rbm%mag_freq))
            if (flow%Uref <= 0.d0) error stop 'UrefType=5 requires positive body or magnetic field frequency'
        elseif(flow%UrefType==6) then
            do iFish=1,m_nFish
            nUref(iFish)=2.d0*pi*VBodies(iFish)%rbm%Freq*MAXVAL(dabs(VBodies(iFish)%rbm%xyzAmpl(1:3)))
            enddo
            flow%Uref = MAXVAL(nUref(:))
        elseif(flow%UrefType==7) then
            do iFish=1,m_nFish
            nUref(iFish)=2.d0*pi*VBodies(iFish)%rbm%Freq*MAXVAL(dabs(VBodies(iFish)%rbm%xyzAmpl(1:3)))*2.D0 !Park 2017 pof
            enddo
            flow%Uref = MAXVAL(nUref(1:m_nFish))
        else
            if (is_root) write(*,*) 'Use input reference velocity'
        endif
        ! reference time
        if(flow%TrefType==0) then
            flow%Tref = flow%Lref / flow%Uref
        elseif(flow%TrefType==1) then
            if (max(maxval(VBodies(:)%rbm%Freq), maxval(VBodies(:)%rbm%mag_freq)) <= 0.d0) &
                error stop 'TrefType=1 requires positive body or magnetic field frequency'
            flow%Tref = 1.d0 / max(maxval(VBodies(:)%rbm%Freq), maxval(VBodies(:)%rbm%mag_freq))
        else
            if (is_root) write(*,*) 'Use input reference time'
        endif
        ! reference acceleration, force, energy, power
        flow%Aref = flow%Uref/flow%Tref
        flow%Fref = 0.5*flow%denIn*flow%Uref**2*flow%Asfac
        flow%Eref = 0.5*flow%denIn*flow%Uref**2*flow%Asfac*flow%Lref
        flow%Pref = 0.5*flow%denIn*flow%Uref**2*flow%Asfac*flow%Uref
        ! fluid viscosity
        flow%nu =  flow%Uref*flow%Lref/flow%Re
        flow%Mu =  flow%nu*flow%denIn
    END SUBROUTINE

    subroutine allocate_solid_memory(Asfac,Lchod,Lspan,AR,LrefType,Lref)
        real(8),intent(out):: Asfac,Lchod,Lspan,AR
        integer,intent(in) :: LrefType
        real(8),intent(in) :: Lref
        real(8) :: nAsfac(m_nFish),nLchod(m_nFish)
        integer :: iFish,maxN
        if (is_root) write(*,'(A)') '========================================================='
        do iFish = 1,m_nFish
            if (sum(abs(VBodies(iFish)%rbm%initXYZVel(1:3))) .gt. 1e-5 .or. &
                sum(abs(VBodies(iFish)%rbm%XYZAmpl(1:3)))    .gt. 1e-5 .or. &
                sum(abs(VBodies(iFish)%rbm%AoAAmpl(1:3)))    .gt. 1e-5 .or. &
                sum(VBodies(iFish)%rbm%isMotionGiven(1:6))   .lt. 6 ) then
                VBodies(iFish)%v_move = 1
            endif
            call VBodies(iFish)%rbm%Allocate_solid(nAsfac(iFish),nLchod(iFish))
            if (VBodies(iFish)%v_type == BodyTypeCylinder) then
                if (LrefType == 0 .or. Lref <= 0.d0 .or. VBodies(iFish)%rbm%tcR <= 0.d0) &
                    error stop 'Circular rod requires a prescribed Lref and a positive D/Lref'
                VBodies(iFish)%radius = 0.5d0*VBodies(iFish)%rbm%tcR*Lref
                nAsfac(iFish) = 2.d0*VBodies(iFish)%radius*nLchod(iFish)
            endif
            if (is_root) write(*,*)'read FEMeshFile ',iFish,'end,',' isMoving: ',VBodies(iFish)%v_move
        enddo
        if (is_root) write(*,'(A)') '========================================================='
        if (m_nFish .gt. 0) then
            !Use the object with the largest area as the reference object
            maxN  = maxloc(nAsfac, dim=1)
            Asfac = nAsfac(maxN)
            Lchod = nLchod(maxN)
            if (VBodies(maxN)%v_type .eq. 1) then
                Lspan = sum(VBodies(maxN)%rbm%r_Lspan(:)+VBodies(maxN)%rbm%r_Rspan(:))/dble(VBodies(maxN)%rbm%nND)
            else
                Lspan = maxval(VBodies(maxN)%rbm%xyzful00(:,3))-minval(VBodies(maxN)%rbm%xyzful00(:,3))
            endif
            if((Lchod-1.0d0)<=1.0d-2)Lchod=1.0d0
            if((Lspan-1.0d0)<=1.0d-2)Lspan=1.0d0
            if (VBodies(maxN)%v_type .eq. 1) then
                AR    = Lspan**2/Asfac
            else
                AR    = 1.d0
            endif
        else
            Asfac = 0.d0
            Lchod = 0.d0
            Lspan = 0.d0
            AR = 0.d0
        endif
    end subroutine allocate_solid_memory

    subroutine set_solidbody_parameters(denIn,uvwIn,BndConds,&
        Aref,Eref,Fref,Lref,Pref,Tref,Uref,ntolLBM,dtolLBM)
        implicit none
        real(8),intent(in):: denIn,uvwIn(1:3),Aref,Eref,Fref,Lref,Pref,Tref,Uref,dtolLBM
        integer,intent(in):: BndConds(1:6),ntolLBM
        real(8):: Lthck,uMax
        ! set gobal parameters
        m_denIn = denIn
        m_uvwIn = uvwIn
        m_boundaryConditions(1:6) = BndConds(1:6)
        m_Aref = Aref
        m_Eref = Eref
        m_Fref = Fref
        m_Lref = Lref
        m_Pref = Pref
        m_Tref = Tref
        m_Uref = Uref
        m_ntolLBM = ntolLBM
        m_dtolLBM = dtolLBM
        call Calculate_Solid_params(uMax,Lthck)
    end subroutine set_solidbody_parameters

    subroutine Initialise_solid_bodies(time,g)
        implicit none
        real(8),intent(in):: time,g(3)
        integer :: iFish, s
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%Initialise(time,g)
            call VBodies(iFish)%Initialise()
        enddo
        if (m_magTense%active) then
            m_magTenseStepCount = 0
            call update_magtense_bodies(time)
        endif
        if (m_magSensorActive) then
            do s = 1, m_nMagSensors
                call evaluate_all_rods_sensor(s, m_magSensorBase(:,s))
            enddo
        endif
    end subroutine Initialise_solid_bodies

    subroutine Initialise_(this)
        ! read beam central line file and allocate memory
        implicit none
        class(VirtualBody), intent(inout) :: this
        if (this%v_type .eq. 1) then
            call this%PlateBuild()
        elseif (this%v_type .eq. 0) then
            call this%RodBuild()
        elseif (this%v_type == BodyTypeCylinder) then
            call this%CylinderBuild()
        elseif (this%v_type .eq. -1) then
            call this%SurfaceBuild()
        else
            write(*,*) 'not implemented body type', this%v_type
            stop
        endif
    end subroutine Initialise_

    subroutine Calculate_Solid_params(uMax,Lthck)
        implicit none
        real(8),intent(out):: Lthck,uMax
        integer:: iFish
        real(8):: nLthck(m_nFish)
        uMax = 0.d0
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%calculate_angle_material(m_Lref, m_Uref, m_denIn, uMax, m_uvwIn, nLthck(iFish))
        enddo
        Lthck = maxval(nLthck)
    end subroutine Calculate_Solid_params

    SUBROUTINE Solver(bodies,time,isubstep,deltat,subdeltat)
        implicit none
        integer,intent(in):: bodies(0:m_nFish)
        integer,intent(in):: isubstep
        real(8),intent(in):: time,deltat,subdeltat
        integer:: iFish, i
        if (m_magTense%active .and. bodies(0) > 0 .and. isubstep == 1) then
            m_magTenseStepCount = m_magTenseStepCount + 1
            if (m_magTenseNeedsUpdate .or. mod(m_magTenseStepCount - 1, m_magTense%update_stride) == 0) then
                call update_magtense_bodies(time - deltat + 0.5d0 * deltat)
            endif
        endif
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(iFish)
        do i = 1,bodies(0)
            iFish = bodies(i)
            call VBodies(iFish)%rbm%structure(iFish,time,isubstep,deltat,subdeltat)
        enddo !do iFish=1,nFish
        !$OMP END PARALLEL DO
    END SUBROUTINE

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write structure field, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_v_bodies(time)
        implicit none
        real(8),intent(in):: time
        integer :: i,iFish
        integer,parameter::nameLen=10,idfile=100
        character (LEN=nameLen):: fileName
        !write time titles
        write(fileName,'(I10)') nint(time/m_Tref*1d5)
        fileName = adjustr(fileName)
        do  i=1,nameLen
            if(fileName(i:i)==' ')fileName(i:i)='0'
        enddo
        open(idfile, FILE='./DatBodySpan/BodiesVirtual_'//trim(filename)//'.dat')
        write(idfile, '(A)') 'VARIABLES = "x" "y" "z"'
        !write fake solids
        do iFish = 1,m_nFish
            call VBodies(iFish)%Write_body(iFish,time,idfile)
        enddo
        close(idfile)
    end subroutine Write_solid_v_bodies

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write check point file for restarting simulation
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_cont(fid)
        implicit none
        integer,intent(in):: fid
        integer:: iFish
        do iFish = 1,m_nFish
            if (VBodies(iFish)%v_type /= BodyTypeCylinder) cycle
            write(fid) iFish, VBodies(iFish)%ring_points, VBodies(iFish)%cap_bands
            call VBodies(iFish)%rbm%write_solid_temp(fid)
        enddo
    end subroutine

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    read check point file for restarting simulation
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Read_solid_cont(fid)
        implicit none
        integer,intent(in):: fid
        integer:: iFish, saved_body, rings, bands, ios
        do iFish = 1,m_nFish
            if (VBodies(iFish)%v_type /= BodyTypeCylinder) cycle
            read(fid,iostat=ios) saved_body, rings, bands
            if (ios /= 0) error stop 'Circular rod restart requires a checkpoint containing its solid state'
            if (saved_body /= iFish .or. rings /= VBodies(iFish)%ring_points .or. bands /= VBodies(iFish)%cap_bands) &
                error stop 'Circular rod checkpoint requires the same body order and marker discretisation'
            call VBodies(iFish)%rbm%read_solid_temp(fid)
            call VBodies(iFish)%CylinderUpdatePosVelArea()
        enddo
        if (m_magTense%active) then
            m_magTenseStepCount = 0
            m_magTenseNeedsUpdate = .true.
            m_magTenseTilesValid = .false.
        endif
    end subroutine

    subroutine Write_magtense_cont_ext(fid)
        implicit none
        integer, intent(in) :: fid
        integer :: iFish, n_rods, n_tiles_saved, t, nnd
        integer :: i_needs, i_valid, i_act, i_has_mom, i_has_mut, i_has_grad

        if (.not. m_magTense%active) return
        n_rods = 0
        do iFish = 1, m_nFish
            if (VBodies(iFish)%rbm%circular_section) n_rods = n_rods + 1
        enddo
        if (m_magTenseTilesValid .and. allocated(m_magTenseTiles)) then
            n_tiles_saved = m_magTenseNumTiles
        else
            n_tiles_saved = 0
        endif
        i_needs = merge(1, 0, m_magTenseNeedsUpdate)
        i_valid = merge(1, 0, n_tiles_saved > 0)
        write(fid) MagTenseExtSignature, m_magTenseStepCount, i_needs, i_valid, n_rods, n_tiles_saved
        if (n_tiles_saved > 0) then
            do t = 1, n_tiles_saved
                write(fid) m_magTenseTiles(t)%M(1:3)
            enddo
        endif
        do iFish = 1, m_nFish
            if (.not. VBodies(iFish)%rbm%circular_section) cycle
            nnd = VBodies(iFish)%rbm%nND
            i_act = merge(1, 0, VBodies(iFish)%rbm%mag%active)
            i_has_mom = merge(1, 0, allocated(VBodies(iFish)%rbm%mag%moment_local))
            i_has_mut = merge(1, 0, VBodies(iFish)%rbm%mag%has_mutual .and. &
                                    allocated(VBodies(iFish)%rbm%mag%mutual_moment_local) .and. &
                                    allocated(VBodies(iFish)%rbm%mag%b_mutual))
            i_has_grad = merge(1, 0, i_has_mut == 1 .and. VBodies(iFish)%rbm%mag%has_mutual_grad .and. &
                                     allocated(VBodies(iFish)%rbm%mag%grad_b_mutual))
            write(fid) iFish, nnd, i_act, i_has_mom, i_has_mut, i_has_grad
            if (i_has_mom == 1) write(fid) VBodies(iFish)%rbm%mag%moment_local(1:nnd, 1:3)
            if (i_has_mut == 1) then
                write(fid) VBodies(iFish)%rbm%mag%mutual_moment_local(1:nnd, 1:3)
                write(fid) VBodies(iFish)%rbm%mag%b_mutual(1:nnd, 1:3)
                if (i_has_grad == 1) write(fid) VBodies(iFish)%rbm%mag%grad_b_mutual(1:3, 1:3, 1:nnd)
            endif
        enddo
    end subroutine Write_magtense_cont_ext

    subroutine Read_magtense_cont_ext(fid, pos_start, file_size)
        implicit none
        integer, intent(in) :: fid
        integer(8), intent(in) :: pos_start, file_size
        character(len=16) :: sig
        integer :: hdr_len, rod_hdr_len, status, step_cnt, i_needs, i_valid, n_rods_s, n_tiles_s
        integer :: t, r, iFish, nnd, saved_rod, nnd_s, i_act, i_has_mom, i_has_mut, i_has_grad
        integer :: n_rods, n_total, n_seg, storage
        integer(8) :: cur_pos, arr_bytes
        real(8) :: m_rem
        real(8), allocatable :: saved_m(:,:)
        type(MagTile), allocatable :: tmp_tiles(:)
        integer, allocatable :: tmp_emap(:)

        if (.not. m_magTense%active) return
        inquire(iolength=hdr_len) MagTenseExtSignature, step_cnt, i_needs, i_valid, n_rods_s, n_tiles_s
        if (pos_start <= 0_8 .or. pos_start - 1_8 + int(hdr_len, 8) > file_size) return
        read(fid, pos=pos_start, iostat=status) sig, step_cnt, i_needs, i_valid, n_rods_s, n_tiles_s
        if (status /= 0 .or. sig /= MagTenseExtSignature) return

        inquire(iolength=storage) 0.0d0
        inquire(unit=fid, pos=cur_pos)
        m_magTenseStepCount = step_cnt
        m_magTenseNeedsUpdate = (i_needs == 1)

        if (i_valid == 1 .and. n_tiles_s > 0) then
            arr_bytes = 3_8 * int(n_tiles_s, 8) * int(storage, 8)
            if (cur_pos - 1_8 + arr_bytes > file_size) call parallel_abort('Incomplete MAGTENSE-EXT-V1 tile magnetizations')
            allocate(saved_m(3, n_tiles_s))
            do t = 1, n_tiles_s
                read(fid, iostat=status) saved_m(1:3, t)
                if (status /= 0) call parallel_abort('Cannot read MAGTENSE-EXT-V1 tile magnetization')
            enddo
            inquire(unit=fid, pos=cur_pos)
        endif

        ! Rebuild tile geometry from restored rod state and restore saved M(1:3)
        n_rods = 0
        do iFish = 1, m_nFish
            if (VBodies(iFish)%rbm%circular_section) n_rods = n_rods + 1
        enddo
        if (n_rods /= n_rods_s) call parallel_abort('MAGTENSE-EXT-V1 circular rod count mismatch')

        if (i_valid == 1 .and. n_tiles_s > 0 .and. n_rods > 0) then
            if (allocated(m_magTenseRodIds)) deallocate(m_magTenseRodIds, m_magTenseStart, m_magTenseEnd)
            if (allocated(m_magTenseTiles)) deallocate(m_magTenseTiles)
            allocate(m_magTenseRodIds(n_rods), m_magTenseStart(n_rods), m_magTenseEnd(n_rods))
            allocate(m_magTenseTiles(n_tiles_s))
            m_rem = merge(1.d0, 0.d0, m_magTense%magnet_type == magnetTypeHard)
            n_total = 0
            r = 0
            do iFish = 1, m_nFish
                if (.not. VBodies(iFish)%rbm%circular_section) cycle
                r = r + 1
                m_magTenseRodIds(r) = iFish
                call build_rod_magtense_tiles(VBodies(iFish)%rbm%vfife, VBodies(iFish)%rbm%xyzful, &
                    VBodies(iFish)%rbm%triad_nn, m_Lref, m_magTense%n_tiles, m_magTense%tile_type, &
                    m_magTense%magnet_type, m_magTense%mu_r_ea, m_magTense%mu_r_oa, m_rem, &
                    m_magTense%mag_dir, tmp_tiles, tmp_emap)
                n_seg = size(tmp_tiles)
                if (n_total + n_seg > n_tiles_s) then
                    call parallel_abort('MAGTENSE-EXT-V1 tile count mismatch during restart')
                endif
                m_magTenseStart(r) = n_total + 1
                m_magTenseEnd(r) = n_total + n_seg
                m_magTenseTiles(n_total + 1 : n_total + n_seg) = tmp_tiles
                n_total = n_total + n_seg
                deallocate(tmp_tiles, tmp_emap)
            enddo
            if (n_total /= n_tiles_s) call parallel_abort('MAGTENSE-EXT-V1 total tile count mismatch')
            do t = 1, n_tiles_s
                m_magTenseTiles(t)%M(1:3) = saved_m(1:3, t)
            enddo
            m_magTenseNumRods = n_rods
            m_magTenseNumTiles = n_tiles_s
            m_magTenseTilesValid = .true.
            deallocate(saved_m)
        else
            m_magTenseTilesValid = .false.
        endif

        inquire(iolength=rod_hdr_len) saved_rod, nnd_s, i_act, i_has_mom, i_has_mut, i_has_grad
        do iFish = 1, m_nFish
            if (.not. VBodies(iFish)%rbm%circular_section) cycle
            nnd = VBodies(iFish)%rbm%nND
            if (cur_pos - 1_8 + int(rod_hdr_len, 8) > file_size) call parallel_abort('Incomplete MAGTENSE-EXT-V1 rod header')
            read(fid, pos=cur_pos, iostat=status) saved_rod, nnd_s, i_act, i_has_mom, i_has_mut, i_has_grad
            if (status /= 0 .or. saved_rod /= iFish .or. nnd_s /= nnd) then
                call parallel_abort('MAGTENSE-EXT-V1 rod header mismatch')
            endif
            inquire(unit=fid, pos=cur_pos)
            VBodies(iFish)%rbm%mag%active = (i_act == 1)
            if (i_has_mom == 1) then
                arr_bytes = 3_8 * int(nnd, 8) * int(storage, 8)
                if (cur_pos - 1_8 + arr_bytes > file_size) call parallel_abort('Incomplete MAGTENSE-EXT-V1 moment_local')
                if (allocated(VBodies(iFish)%rbm%mag%moment_local)) then
                    if (size(VBodies(iFish)%rbm%mag%moment_local, 1) /= nnd) deallocate(VBodies(iFish)%rbm%mag%moment_local)
                endif
                if (.not. allocated(VBodies(iFish)%rbm%mag%moment_local)) allocate(VBodies(iFish)%rbm%mag%moment_local(nnd, 3))
                read(fid, pos=cur_pos, iostat=status) VBodies(iFish)%rbm%mag%moment_local(1:nnd, 1:3)
                if (status /= 0) call parallel_abort('Cannot read MAGTENSE-EXT-V1 moment_local')
                inquire(unit=fid, pos=cur_pos)
            endif
            if (i_has_mut == 1) then
                arr_bytes = 6_8 * int(nnd, 8) * int(storage, 8)
                if (cur_pos - 1_8 + arr_bytes > file_size) call parallel_abort('Incomplete MAGTENSE-EXT-V1 mutual fields')
                if (allocated(VBodies(iFish)%rbm%mag%mutual_moment_local)) then
                    if (size(VBodies(iFish)%rbm%mag%mutual_moment_local, 1) /= nnd) &
                        deallocate(VBodies(iFish)%rbm%mag%mutual_moment_local)
                endif
                if (allocated(VBodies(iFish)%rbm%mag%b_mutual)) then
                    if (size(VBodies(iFish)%rbm%mag%b_mutual, 1) /= nnd) deallocate(VBodies(iFish)%rbm%mag%b_mutual)
                endif
                if (.not. allocated(VBodies(iFish)%rbm%mag%mutual_moment_local)) &
                    allocate(VBodies(iFish)%rbm%mag%mutual_moment_local(nnd, 3))
                if (.not. allocated(VBodies(iFish)%rbm%mag%b_mutual)) allocate(VBodies(iFish)%rbm%mag%b_mutual(nnd, 3))
                read(fid, pos=cur_pos, iostat=status) VBodies(iFish)%rbm%mag%mutual_moment_local(1:nnd, 1:3)
                if (status /= 0) call parallel_abort('Cannot read MAGTENSE-EXT-V1 mutual_moment_local')
                read(fid, iostat=status) VBodies(iFish)%rbm%mag%b_mutual(1:nnd, 1:3)
                if (status /= 0) call parallel_abort('Cannot read MAGTENSE-EXT-V1 b_mutual')
                inquire(unit=fid, pos=cur_pos)
                VBodies(iFish)%rbm%mag%has_mutual = .true.
                if (i_has_grad == 1) then
                    arr_bytes = 9_8 * int(nnd, 8) * int(storage, 8)
                    if (cur_pos - 1_8 + arr_bytes > file_size) call parallel_abort('Incomplete MAGTENSE-EXT-V1 grad_b_mutual')
                    if (allocated(VBodies(iFish)%rbm%mag%grad_b_mutual)) then
                        if (size(VBodies(iFish)%rbm%mag%grad_b_mutual, 3) /= nnd) deallocate(VBodies(iFish)%rbm%mag%grad_b_mutual)
                    endif
                    if (.not. allocated(VBodies(iFish)%rbm%mag%grad_b_mutual)) &
                        allocate(VBodies(iFish)%rbm%mag%grad_b_mutual(3, 3, nnd))
                    read(fid, pos=cur_pos, iostat=status) VBodies(iFish)%rbm%mag%grad_b_mutual(1:3, 1:3, 1:nnd)
                    if (status /= 0) call parallel_abort('Cannot read MAGTENSE-EXT-V1 grad_b_mutual')
                    inquire(unit=fid, pos=cur_pos)
                    VBodies(iFish)%rbm%mag%has_mutual_grad = .true.
                else
                    VBodies(iFish)%rbm%mag%has_mutual_grad = .false.
                    if (allocated(VBodies(iFish)%rbm%mag%grad_b_mutual)) VBodies(iFish)%rbm%mag%grad_b_mutual = 0.d0
                endif
            else
                call clear_mutual_magnetic(VBodies(iFish)%rbm%mag)
            endif
        enddo
    end subroutine Read_magtense_cont_ext

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write structure field, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine write_solid_field(time)
        implicit none
        real(8),intent(in):: time
        integer:: i,iFish
        integer,parameter::nameLen=10,idfile=100
        character (LEN=nameLen):: fileName
        ! write time titles
        write(fileName,'(I10)') nint(time/m_Tref*1d5)
        fileName = adjustr(fileName)
        DO  i=1,nameLen
            if(fileName(i:i)==' ')fileName(i:i)='0'
        END DO
        open(idfile,FILE='./DatBody/Bodies_'//trim(fileName)//'.dat')
        write(idfile, '(A)') 'TITLE = "ASCII File."'
        write(idfile, '(A)') 'VARIABLES = "x" "y" "z" "u" "v" "w" "ax" "ay" "az" "fxi" "fyi" "fzi" "fxr" "fyr" "fzr"'
        do iFish=1,m_nFish
            call VBodies(iFish)%rbm%write_solid(m_Lref,m_Uref,m_Aref,m_Fref,iFish,idfile)
        enddo
        close(idfile)
    end subroutine

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write solid parameters for checking, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_Check(filename)
        implicit none
        character(len=40):: filename
        character(len=4):: IDstr
        integer:: iFish, iND, k
        real(8):: mag_m_free(3), mag_m_all(3), mag_m_node(3)
        real(8), allocatable:: out_weights(:)
        open(111,file=filename,position='append')
        do iFish=1,m_nFish
            write(IDstr,'(I4.4)')iFish
            write(111,'(A,A,A  )')'============================= nFish = ',IDstr,' =============================='
            write(IDstr,'(I4.4)')VBodies(iFish)%v_carrierFluidId
            write(111,'(A,A    )') 'inWhichBlock : ', IDstr
            write(111,'(A,A    )')'---------------------------------------------------------------------------'
            call VBodies(iFish)%rbm%write_solid_params(111)
            call VBodies(iFish)%rbm%write_solid_materials(111)
            if (VBodies(iFish)%v_type == BodyTypeCylinder) then
                write(111,'(A,3(I0,1X))') 'Cylinder markers (side, cap, total) = ', &
                    VBodies(iFish)%rbm%nND*VBodies(iFish)%ring_points, 4*VBodies(iFish)%cap_bands**2, VBodies(iFish)%v_nelmts
                write(111,'(A,ES18.10)') 'Cylinder diameter = ', 2.d0*VBodies(iFish)%radius
                if (VBodies(iFish)%rbm%iBodyModel == BodyModelVFIFE) &
                    write(111,'(A,ES18.10)') 'VFIFE maximum structural substep = ', VBodies(iFish)%rbm%vfife%max_step
                if (VBodies(iFish)%rbm%mag%active) then
                    mag_m_free = 0.d0
                    mag_m_all = 0.d0
                    do iND = 1, VBodies(iFish)%rbm%nND
                        mag_m_node = matmul(VBodies(iFish)%rbm%triad_nn(:,:,iND), VBodies(iFish)%rbm%mag%moment_local(iND,:))
                        mag_m_all = mag_m_all + mag_m_node
                        if (iND >= 2) mag_m_free = mag_m_free + mag_m_node
                    enddo
                    write(111,'(A,ES18.10)') 'Magnetic dipole magR   = ', VBodies(iFish)%rbm%magR
                    write(111,'(A,3ES16.8)') 'Magnetic local dir     = ', VBodies(iFish)%rbm%mag_dir
                    write(111,'(A,3ES16.8)') 'Magnetic init global m*Bref (free) = ', mag_m_free
                    write(111,'(A,3ES16.8)') 'Magnetic init global m*Bref (all)  = ', mag_m_all
                    write(111,'(A,3ES16.8)') 'Magnetic B_const       = ', VBodies(iFish)%rbm%mag%b_const
                    write(111,'(A,3ES16.8)') 'Magnetic B_cos         = ', VBodies(iFish)%rbm%mag%b_cos
                    write(111,'(A,3ES16.8)') 'Magnetic B_sin         = ', VBodies(iFish)%rbm%mag%b_sin
                    write(111,'(A,2ES16.8)') 'Magnetic freq, phase_d = ', VBodies(iFish)%rbm%mag_freq, VBodies(iFish)%rbm%mag_phase_deg
                endif
            endif
        enddo
        if (m_magSensorActive) then
            write(111,'(A)') '----------------------------- MagneticSensor -------------------------------'
            if (m_magSensorMode == 1) then
                write(111,'(A)') 'Sensor dipole mode       = 1 (point: lumped at centerline nodes)'
            elseif (m_magSensorMode == 2) then
                write(111,'(A,I0,A,I0,A)') 'Sensor dipole mode       = 2 (section rings: ', &
                    m_magSensorRings, ' rings x ', m_magSensorAzimuth, ' pts/ring)'
            else
                write(111,'(A,I0,A,I0,A)') 'Sensor dipole mode       = 3 (MagTense tiles: n_tiles=', &
                    m_magSensorTiles, ', tile_type=', m_magSensorTileType, ')'
            endif
            write(111,'(A,ES18.10)') 'Sensor B_scale           = ', m_magSensorScale
            write(111,'(A,3ES16.8)') 'Sensor local mag dir     = ', m_magSensorDir
            do iND = 1, m_nMagSensors
                write(111,'(A,I3.3,A,3ES14.6,A,3ES14.6)') 'Sensor ', iND, ' pos = ', m_magSensorPos(:,iND), &
                    ' | B_base = ', m_magSensorBase(:,iND)
            enddo
        endif
        if (m_magOutActive) then
            write(111,'(A)') '----------------------------- MagneticOutput -------------------------------'
            if (m_magOutMode == 1) then
                write(111,'(A)') 'Dipole output mode       = 1 (point: lumped at centerline nodes)'
            else
                write(111,'(A,I0,A,I0,A)') 'Dipole output mode       = 2 (compact rings: ', &
                    m_magOutRings, ' rings x ', m_magOutAzimuth, ' pts/ring)'
            endif
            write(111,'(A,ES18.10)') 'Dipole output m_scale    = ', m_magOutScale
            write(111,'(A,3ES16.8)') 'Dipole output local dir  = ', m_magOutDir
            write(111,'(A,I0)')      'Dipole output stride     = ', m_magOutStride
            if (m_magOutMode == 2) then
                allocate(out_weights(m_magOutRings))
                call concentric_ring_weights(m_magOutRings, out_weights)
                do k = 1, m_magOutRings
                    write(111,'(A,I3,A,ES14.6,A,ES14.6,A,I0,A,ES14.6)') &
                        '  Ring ', k, ': r/R = ', dble(k) / dble(m_magOutRings), &
                        ', w_k = ', out_weights(k), ', n_pts = ', m_magOutAzimuth, &
                        ', w_k/n_pts = ', out_weights(k) / dble(m_magOutAzimuth)
                enddo
                deallocate(out_weights)
            endif
        endif
        if (m_magTense%active) then
            write(111,'(A)') '-------------------------------- MagTense ----------------------------------'
            write(111,'(A,I0,A,L1)') 'MagTense interact_mode   = ', m_magTense%interact_mode, &
                ', enable_grad_force = ', m_magTense%enable_grad_force
            write(111,'(A,I0,A,I0,A,I0)') 'MagTense n_tiles         = ', m_magTense%n_tiles, &
                ', tile_type = ', m_magTense%tile_type, ', update_stride = ', m_magTense%update_stride
            write(111,'(A,ES18.10)') 'MagTense mag_self_R      = ', m_magTense%mag_self_R
            write(111,'(A,3ES16.8)') 'MagTense local mag dir   = ', m_magTense%mag_dir
            write(111,'(A,I0,A,2ES14.6)') 'MagTense magnet_type     = ', m_magTense%magnet_type, &
                ', mu_r_ea/oa = ', m_magTense%mu_r_ea, m_magTense%mu_r_oa
            write(111,'(A,ES14.6,A,I0)') 'MagTense max_err         = ', m_magTense%max_err, &
                ', max_it = ', m_magTense%max_it
        endif
        write(111,'(A      )')'===================================================================='
        close(111)
    end subroutine

!   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   write solid data
!   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine write_solid_Information(time,solidProbingNum,solidProbingNode)
        implicit none
        integer,intent(in):: solidProbingNum,solidProbingNode(solidProbingNum)
        real(8),intent(in):: time
        integer,parameter::nameLen1=10,nameLen2=3,idfile=100
        integer:: i,j,iFish,iGroup,order1,order2
        character (LEN=nameLen1):: timeName
        character (LEN=nameLen2):: groupNum,probeNum
        !write time titles
        write(timeName,'(I10)') nint(time/m_Tref*1d5)
        timeName = adjustr(timeName)
        do  i=1,nameLen1
            if(timeName(i:i)==' ')timeName(i:i)='0'
        enddo
        !write solid information in each group
        order1 = 0
        order2 = 0
        do iGroup=1,m_nGroup
            write(groupNum,'(I3)') iGroup
            groupNum = adjustr(groupNum)
            do  i=1,nameLen2
                    if(groupNum(i:i)==' ') groupNum(i:i)='0'
            enddo
            ! write zone titles
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_forces.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_firstNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_lastNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_centerNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_nodeAverage.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_power.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_energy.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            do  j=1,solidProbingNum
                write(probeNum,'(I3.3)') j
                open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_solidProbes_'//trim(probeNum)//'.dat',position='append')
                write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
                close(idfile)
            enddo
            !write solid data
            order1 = order1 + m_fishNum(iGroup  );
            order2 = order2 + m_fishNum(iGroup+1);
            do iFish=order1,order2
                call VBodies(iFish)%rbm%write_solid_info(groupNum,m_XYZo(1:3,iFish),m_Lref,m_Uref,m_Aref,m_Fref,m_Pref,m_Eref)
                call VBodies(iFish)%rbm%write_solid_probes(groupNum,m_XYZo(1:3,iFish),solidProbingNum,solidProbingNode(1:solidProbingNum),m_Lref,m_Uref,m_Aref)
            enddo
        enddo
        if (m_magSensorActive) call write_magnetic_sensors(time)
    end subroutine

    subroutine assemble_and_solve_magtense_tiles(t_eval, tiles_out, n_rods, n_total, rod_ids, t_starts, t_ends, rod_data, need_scf)
        implicit none
        real(8), intent(in) :: t_eval
        type(MagTile), allocatable, intent(out) :: tiles_out(:)
        integer, intent(out) :: n_rods, n_total
        integer, allocatable, intent(out) :: rod_ids(:), t_starts(:), t_ends(:)
        type(MagTenseRodWork), allocatable, intent(out) :: rod_data(:)
        logical, intent(out) :: need_scf

        real(8), allocatable :: h_app_all(:,:)
        real(8) :: b_ext(3), h_scale, m_rem
        integer :: r, iFish, n_seg, s, t1, t2

        n_rods = 0
        n_total = 0
        need_scf = .false.
        do iFish = 1, m_nFish
            if (VBodies(iFish)%rbm%circular_section) n_rods = n_rods + 1
        enddo
        if (n_rods == 0) return

        allocate(rod_ids(n_rods), t_starts(n_rods), t_ends(n_rods), rod_data(n_rods))
        m_rem = merge(1.d0, 0.d0, m_magTense%magnet_type == magnetTypeHard)
        r = 0
        do iFish = 1, m_nFish
            if (.not. VBodies(iFish)%rbm%circular_section) cycle
            r = r + 1
            rod_ids(r) = iFish
            call build_rod_magtense_tiles(VBodies(iFish)%rbm%vfife, VBodies(iFish)%rbm%xyzful, &
                VBodies(iFish)%rbm%triad_nn, m_Lref, m_magTense%n_tiles, m_magTense%tile_type, &
                m_magTense%magnet_type, m_magTense%mu_r_ea, m_magTense%mu_r_oa, m_rem, &
                m_magTense%mag_dir, rod_data(r)%tiles, rod_data(r)%elem_map, &
                rod_data(r)%centers, rod_data(r)%radii)
            n_seg = size(rod_data(r)%tiles)
            t_starts(r) = n_total + 1
            t_ends(r) = n_total + n_seg
            n_total = n_total + n_seg
        enddo

        allocate(tiles_out(n_total), h_app_all(n_total, 3))
        h_app_all = 0.d0
        do r = 1, n_rods
            iFish = rod_ids(r)
            t1 = t_starts(r)
            t2 = t_ends(r)
            tiles_out(t1:t2) = rod_data(r)%tiles
            n_seg = t2 - t1 + 1
            if (m_magTense%magnet_type == magnetTypeSoftConstPerm) then
                if (vector_length(VBodies(iFish)%rbm%mag%b_const) > 0.d0 .or. &
                    vector_length(VBodies(iFish)%rbm%mag%b_cos) > 0.d0 .or. &
                    vector_length(VBodies(iFish)%rbm%mag%b_sin) > 0.d0 .or. &
                    VBodies(iFish)%rbm%mag%has_gradient) then
                    do s = 1, n_seg
                        call magnetic_field_at(VBodies(iFish)%rbm%mag, t_eval, &
                            rod_data(r)%centers(s,:) * m_Lref, b_ext)
                        h_app_all(t1 + s - 1, :) = b_ext
                    enddo
                endif
            elseif (m_magTense%mag_self_R > 0.d0 .and. VBodies(iFish)%rbm%magR > 0.d0 .and. &
                    VBodies(iFish)%rbm%mag%active) then
                h_scale = VBodies(iFish)%rbm%magR / m_magTense%mag_self_R
                do s = 1, n_seg
                    call magnetic_field_at(VBodies(iFish)%rbm%mag, t_eval, &
                        rod_data(r)%centers(s,:) * m_Lref, b_ext)
                    h_app_all(t1 + s - 1, :) = h_scale * b_ext
                enddo
            endif
        enddo

        need_scf = (m_magTense%magnet_type == magnetTypeSoftConstPerm .or. &
                    abs(m_magTense%mu_r_ea - 1.d0) > 1.d-12 .or. &
                    abs(m_magTense%mu_r_oa - 1.d0) > 1.d-12)
        if (need_scf) then
            if (m_magTense%interact_mode == 1) then
                call solve_magtense_system(tiles_out, n_total, h_app_all, &
                    m_magTense%max_err, m_magTense%max_it)
            else
                do r = 1, n_rods
                    t1 = t_starts(r)
                    t2 = t_ends(r)
                    call solve_magtense_system(tiles_out(t1:t2), t2 - t1 + 1, h_app_all(t1:t2,:), &
                        m_magTense%max_err, m_magTense%max_it)
                enddo
            endif
        endif
        deallocate(h_app_all)
    end subroutine assemble_and_solve_magtense_tiles

    subroutine update_magtense_bodies(t_eval)
        implicit none
        real(8), intent(in) :: t_eval
        type(MagTenseRodWork), allocatable :: rod_data(:)
        real(8), allocatable :: tile_m_global(:,:), b_inter(:,:), grad_b_inter(:,:,:)
        real(8), allocatable :: packed_inter(:,:), b_loc(:,:), grad_loc(:,:,:)
        real(8) :: mag_self_stress, mag_ext_stress
        logical :: need_scf, do_inter
        integer :: r, iFish, n_rods, n_total, n_seg, s, t1, t2, j
        integer :: my_t1, my_t2, loc_t1, loc_t2, s1, s2, n_loc

        if (.not. m_magTense%active) return
        if (allocated(m_magTenseRodIds)) deallocate(m_magTenseRodIds, m_magTenseStart, m_magTenseEnd)
        if (allocated(m_magTenseTiles)) deallocate(m_magTenseTiles)

        call assemble_and_solve_magtense_tiles(t_eval, m_magTenseTiles, n_rods, n_total, &
            m_magTenseRodIds, m_magTenseStart, m_magTenseEnd, rod_data, need_scf)
        if (n_rods == 0) return
        m_magTenseNumRods = n_rods
        m_magTenseNumTiles = n_total

        mag_self_stress = m_magTense%mag_self_R * m_denIn * m_Uref**2
        do_inter = (m_magTense%interact_mode == 1 .and. n_rods > 1 .and. m_magTense%mag_self_R > 0.d0)

        if (do_inter .and. rank_count > 1) then
            call slab_bounds(n_total, rank_id, my_t1, my_t2)
            allocate(packed_inter(12, n_total))
            packed_inter = 0.d0
            do r = 1, n_rods
                iFish = m_magTenseRodIds(r)
                if (VBodies(iFish)%rbm%iBodyModel /= BodyModelVFIFE) cycle
                t1 = m_magTenseStart(r)
                t2 = m_magTenseEnd(r)
                loc_t1 = max(t1, my_t1)
                loc_t2 = min(t2, my_t2)
                if (loc_t1 <= loc_t2) then
                    s1 = loc_t1 - t1 + 1
                    s2 = loc_t2 - t1 + 1
                    n_loc = s2 - s1 + 1
                    allocate(b_loc(n_loc, 3), grad_loc(3, 3, n_loc))
                    call evaluate_inter_cilia_loads(m_magTenseTiles, n_total, t1, t2, &
                        rod_data(r)%centers(s1:s2,:), rod_data(r)%radii(s1:s2), m_Lref, &
                        m_magTense%enable_grad_force, b_loc, grad_loc)
                    do s = 1, n_loc
                        packed_inter(1:3, loc_t1 + s - 1) = b_loc(s, 1:3)
                        if (m_magTense%enable_grad_force) then
                            do j = 1, 3
                                packed_inter(4 + (j - 1) * 3 : 6 + (j - 1) * 3, loc_t1 + s - 1) = grad_loc(1:3, j, s)
                            enddo
                        endif
                    enddo
                    deallocate(b_loc, grad_loc)
                endif
            enddo
            call sum_matrix(packed_inter)
        endif

        do r = 1, n_rods
            iFish = m_magTenseRodIds(r)
            t1 = m_magTenseStart(r)
            t2 = m_magTenseEnd(r)
            n_seg = t2 - t1 + 1
            allocate(tile_m_global(n_seg, 3))
            do s = 1, n_seg
                tile_m_global(s,:) = m_magTenseTiles(t1 + s - 1)%M
            enddo

            if (need_scf) then
                if (m_magTense%magnet_type == magnetTypeSoftConstPerm) then
                    mag_ext_stress = mag_self_stress
                else
                    mag_ext_stress = VBodies(iFish)%rbm%magR * m_denIn * m_Uref**2
                endif
                call VBodies(iFish)%rbm%vfife%update_external_moment_from_tiles( &
                    VBodies(iFish)%rbm%mag, mag_ext_stress, VBodies(iFish)%rbm%triad_nn, &
                    tile_m_global, rod_data(r)%elem_map)
            endif

            if (do_inter .and. VBodies(iFish)%rbm%iBodyModel == BodyModelVFIFE) then
                allocate(b_inter(n_seg, 3), grad_b_inter(3, 3, n_seg))
                if (rank_count > 1) then
                    grad_b_inter = 0.d0
                    do s = 1, n_seg
                        b_inter(s, 1:3) = packed_inter(1:3, t1 + s - 1)
                        if (m_magTense%enable_grad_force) then
                            do j = 1, 3
                                grad_b_inter(1:3, j, s) = packed_inter(4 + (j - 1) * 3 : 6 + (j - 1) * 3, t1 + s - 1)
                            enddo
                        endif
                    enddo
                else
                    call evaluate_inter_cilia_loads(m_magTenseTiles, n_total, t1, t2, &
                        rod_data(r)%centers, rod_data(r)%radii, m_Lref, &
                        m_magTense%enable_grad_force, b_inter, grad_b_inter)
                endif
                call VBodies(iFish)%rbm%vfife%set_mutual_magnetic( &
                    VBodies(iFish)%rbm%mag, mag_self_stress, VBodies(iFish)%rbm%triad_nn, &
                    tile_m_global, rod_data(r)%elem_map, b_inter, grad_b_inter, &
                    m_magTense%enable_grad_force)
                deallocate(b_inter, grad_b_inter)
            else
                call clear_mutual_magnetic(VBodies(iFish)%rbm%mag)
            endif
            deallocate(tile_m_global)
        enddo

        if (allocated(packed_inter)) deallocate(packed_inter)
        deallocate(rod_data)
        m_magTenseTilesValid = .true.
        m_magTenseNeedsUpdate = .false.
    end subroutine update_magtense_bodies

    subroutine evaluate_all_rods_sensor(sensor_idx, b_total)
        implicit none
        integer, intent(in) :: sensor_idx
        real(8), intent(out) :: b_total(3)
        real(8) :: b_part(3)
        integer :: iFish

        b_total = 0.d0
        if (m_magSensorMode == 3) then
            if (m_magTense%active .and. m_magTenseTilesValid) then
                call evaluate_magtense_sensor_from_tiles(m_magTenseTiles, m_magTenseNumTiles, &
                    m_Lref, m_magSensorScale, m_magSensorPos(:,sensor_idx), &
                    m_magSensorAxes(:,:,sensor_idx), b_total)
            else
                do iFish = 1, m_nFish
                    if (.not. VBodies(iFish)%rbm%circular_section) cycle
                    call evaluate_rod_magtense_sensor(VBodies(iFish)%rbm%vfife, &
                        VBodies(iFish)%rbm%xyzful, VBodies(iFish)%rbm%triad_nn, &
                        m_Lref, m_magSensorScale, m_magSensorDir, &
                        m_magSensorTiles, m_magSensorTileType, &
                        m_magSensorPos(:,sensor_idx), m_magSensorAxes(:,:,sensor_idx), b_part)
                    b_total = b_total + b_part
                enddo
            endif
            return
        endif
        do iFish = 1, m_nFish
            if (.not. VBodies(iFish)%rbm%circular_section) cycle
            call VBodies(iFish)%rbm%vfife%evaluate_sensor_field( &
                VBodies(iFish)%rbm%xyzful, VBodies(iFish)%rbm%triad_nn, &
                m_magSensorScale, m_magSensorDir, &
                m_magSensorMode, m_magSensorRings, m_magSensorAzimuth, &
                m_magSensorPos(:,sensor_idx), m_magSensorAxes(:,:,sensor_idx), b_part)
            b_total = b_total + b_part
        enddo
    end subroutine evaluate_all_rods_sensor

    subroutine write_magnetic_sensor_titles(isConCmpt)
        implicit none
        integer, intent(in) :: isConCmpt
        integer :: s, idfile
        character(len=3) :: snum

        if (.not. m_magSensorActive .or. isConCmpt /= 0) return
        do s = 1, m_nMagSensors
            write(snum, '(I3.3)') s
            open(newunit=idfile, file='./DatInfo/MagneticSensor_'//trim(snum)//'.dat', status='replace', action='write')
            write(idfile, '(A)') 'VARIABLES = "t"  "Bx"  "By"  "Bz"  "dBx"  "dBy"  "dBz"'
            write(idfile, '(7ES22.12)') 0.d0, m_magSensorBase(1:3,s), 0.d0, 0.d0, 0.d0
            close(idfile)
        enddo
    end subroutine write_magnetic_sensor_titles

    subroutine write_magnetic_sensors(time)
        implicit none
        real(8), intent(in) :: time
        real(8) :: b_cur(3), b_diff(3)
        type(MagTile), allocatable :: sens_tiles(:)
        type(MagTenseRodWork), allocatable :: rod_data_s(:)
        integer, allocatable :: rod_ids_s(:), t_starts_s(:), t_ends_s(:)
        integer :: s, idfile, n_rods_s, n_tiles_s
        logical :: need_scf_s
        character(len=3) :: snum

        if (.not. m_magSensorActive) return
        ! Side-effect-free Mode-3 evaluation: never mutate VBodies(:)%rbm%mag or invoke MPI collectives
        ! here because main.f90 calls write_solid_Information only on rank 0.
        if (m_magTense%active .and. m_magSensorMode == 3) then
            call assemble_and_solve_magtense_tiles(time, sens_tiles, n_rods_s, n_tiles_s, &
                rod_ids_s, t_starts_s, t_ends_s, rod_data_s, need_scf_s)
            if (n_tiles_s > 0) then
                do s = 1, m_nMagSensors
                    call evaluate_magtense_sensor_from_tiles(sens_tiles, n_tiles_s, &
                        m_Lref, m_magSensorScale, m_magSensorPos(:,s), &
                        m_magSensorAxes(:,:,s), b_cur)
                    b_diff = b_cur - m_magSensorBase(:,s)
                    write(snum, '(I3.3)') s
                    open(newunit=idfile, file='./DatInfo/MagneticSensor_'//trim(snum)//'.dat', position='append', action='write')
                    write(idfile, '(7ES22.12)') time / m_Tref, b_cur(1:3), b_diff(1:3)
                    close(idfile)
                enddo
            endif
            if (allocated(sens_tiles)) deallocate(sens_tiles)
            if (allocated(rod_ids_s)) deallocate(rod_ids_s, t_starts_s, t_ends_s)
            if (allocated(rod_data_s)) deallocate(rod_data_s)
            return
        endif
        do s = 1, m_nMagSensors
            call evaluate_all_rods_sensor(s, b_cur)
            b_diff = b_cur - m_magSensorBase(:,s)
            write(snum, '(I3.3)') s
            open(newunit=idfile, file='./DatInfo/MagneticSensor_'//trim(snum)//'.dat', position='append', action='write')
            write(idfile, '(7ES22.12)') time / m_Tref, b_cur(1:3), b_diff(1:3)
            close(idfile)
        enddo
    end subroutine write_magnetic_sensors

    subroutine write_magnetic_dipoles(step, time, time_delta, force)
        implicit none
        integer, intent(in) :: step
        real(8), intent(in) :: time
        real(8), intent(in), optional :: time_delta
        logical, intent(in), optional :: force
        integer, parameter :: nameLen = 10
        character(len=nameLen) :: fileName
        character(len=3) :: idstr
        character(len=24) :: t_str, l_str, s_str
        integer :: iFish, idfile, istat
        integer(8) :: slot
        logical :: do_force

        if (.not. m_magOutActive) return
        if (step < 0) error stop 'write_magnetic_dipoles requires nonnegative global step'
        do_force = .false.
        if (present(force)) do_force = force
        if (.not. do_force .and. m_magOutStride > 1) then
            if (present(time_delta) .and. time_delta > 0.d0) then
                slot = nint((time / m_Tref) / time_delta, kind=8)
                if (mod(slot, int(m_magOutStride, kind=8)) /= 0_8) return
            else
                if (mod(int(step, kind=8), int(m_magOutStride, kind=8)) /= 0_8) return
            endif
        endif

        call execute_command_line('mkdir -p DatMag', exitstat=istat)
        if (istat /= 0) error stop 'Failed to create DatMag directory'

        write(fileName, '(I10.10)') step
        write(t_str, '(ES24.16)') time / m_Tref
        write(l_str, '(ES24.16)') m_Lref
        write(s_str, '(ES24.16)') m_magOutScale

        open(newunit=idfile, file='./DatMag/MagDipoles_'//trim(fileName)//'.dat', status='replace', action='write')
        if (m_magOutMode == 1) then
            write(idfile, '(A,I0,A,A,A,A,A,A,A)') &
                'TITLE = "MagneticDipoles mode=1 step=', step, &
                ' t_star=', trim(adjustl(t_str)), &
                ' Lref=', trim(adjustl(l_str)), &
                ' m_scale=', trim(adjustl(s_str)), &
                ' m_pt=m_scale*V_i/Lref^3"'
        else
            write(idfile, '(A,I0,A,I0,A,I0,A,A,A,A,A,A,A)') &
                'TITLE = "MagneticDipoles mode=2 q=', m_magOutRings, &
                ' P=', m_magOutAzimuth, ' step=', step, &
                ' t_star=', trim(adjustl(t_str)), &
                ' Lref=', trim(adjustl(l_str)), &
                ' m_scale=', trim(adjustl(s_str)), &
                ' m_pt=(w_k/P)*m_scale*V_i/Lref^3"'
        endif
        write(idfile, '(A)') 'VARIABLES = "node_id" "ring_id" "x" "y" "z" "mx_hat" "my_hat" "mz_hat" ' // &
            '"r_ring" "n_pts" "m_pt" "e2x" "e2y" "e2z" "e3x" "e3y" "e3z"'
        do iFish = 1, m_nFish
            if (.not. VBodies(iFish)%rbm%circular_section) cycle
            write(idstr, '(I3.3)') iFish
            call VBodies(iFish)%rbm%vfife%write_magnetic_dipoles( &
                idfile, 'dipoles_cylinder'//idstr, &
                VBodies(iFish)%rbm%xyzful, VBodies(iFish)%rbm%triad_nn, &
                m_Lref, m_magOutScale, m_magOutDir, &
                m_magOutMode, m_magOutRings, m_magOutAzimuth)
        enddo
        close(idfile)
    end subroutine write_magnetic_dipoles

    subroutine FSInteraction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,boundaryConditions,uuu,force,global_nx,first_x)
        implicit none
        integer,intent(in):: bodies(0:m_nFish)
        real(8),intent(in):: dt,dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim,boundaryConditions(6)
        integer,intent(in),optional:: global_nx,first_x
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
        integer :: i,iFish,gnx,fx
        gnx = xDim
        if (present(global_nx)) gnx = global_nx
        fx = 1
        if (present(first_x)) fx = first_x
        do i = 1,bodies(0)
            iFish = bodies(i)
            call VBodies(iFish)%UpdatePosVelArea()
        enddo
        call calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,boundaryConditions,uuu,force, &
                                         global_nx=gnx,first_x=fx)
    end subroutine

    subroutine PlateUpdatePosVelArea_(this)
        !   compute displacement, velocity, area at surface element center
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer :: i,s,cnt,i1,i2
        real(8) :: tmpxyz(3), tmpvel(3), tmpdx(3), dirc(3)
        real(8) :: dh, left, len, dl, ls, area, dirc_norm, IBPenaltyBeta
        IBPenaltyBeta = - m_IBPenaltyalpha* 2.0d0*m_denIn
        do i = 1,this%rbm%nEL
            i1 = this%rbm%ele(i,1)
            i2 = this%rbm%ele(i,2)
            tmpxyz = 0.5d0 * (this%rbm%xyzful(i1,1:3) + this%rbm%xyzful(i2,1:3))
            tmpvel = 0.5d0 * (this%rbm%velful(i1,1:3) + this%rbm%velful(i2,1:3))
            left = 0.5d0 * (this%rbm%r_Lspan(i1) + this%rbm%r_Lspan(i2))
            len = 0.5d0 * (this%rbm%r_Rspan(i1) + this%rbm%r_Rspan(i2)) + left
            dl = len / dble(this%rbm%r_Nspan(i))
            tmpdx = this%rbm%xyzful(i2,1:3) - this%rbm%xyzful(i1,1:3)
            dh = dsqrt(tmpdx(1)*tmpdx(1)+tmpdx(2)*tmpdx(2)+tmpdx(3)*tmpdx(3))
            area = dl * dh * IBPenaltyBeta
            dirc(1:3) = this%rbm%r_dirc(i1,1:3) + this%rbm%r_dirc(i2,1:3)
            dirc_norm = dsqrt(sum(dirc**2))
            if (dirc_norm .gt. 1e-10) then
                dirc = dirc / dirc_norm
            else
                write(*,*) this%rbm%r_dirc(i1,1:3), "and", this%rbm%r_dirc(i2,1:3), "are opposite directions; no unique bisector exists."
                stop
            endif
            cnt = this%rtov(i) - 1
            do s=1,this%rbm%r_Nspan(i)
                ls = dl * (0.5d0 + dble(s-1)) - left
                this%v_Exyz(1:3,cnt+s) = tmpxyz + dirc*ls
                this%v_Evel(1:3,cnt+s) = tmpvel
                this%v_Ea(cnt+s) = area
            enddo
        enddo
    endsubroutine PlateUpdatePosVelArea_

    subroutine RodUpdatePosVelArea_(this)
        !   compute displacement, velocity, area at surface element center
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer :: i,i1,i2
        real(8) :: tmpxyz(3), tmpvel(3), tmpdx(3)
        real(8) :: dh, area, IBPenaltyBeta
        IBPenaltyBeta = - m_IBPenaltyalpha* 2.0d0*m_denIn
        do i = 1,this%rbm%nEL
            i1 = this%rbm%ele(i,1)
            i2 = this%rbm%ele(i,2)
            tmpxyz = 0.5d0 * (this%rbm%xyzful(i1,1:3) + this%rbm%xyzful(i2,1:3))
            tmpvel = 0.5d0 * (this%rbm%velful(i1,1:3) + this%rbm%velful(i2,1:3))
            tmpdx = this%rbm%xyzful(i2,1:3) - this%rbm%xyzful(i1,1:3)
            dh = dsqrt(tmpdx(1)*tmpdx(1)+tmpdx(2)*tmpdx(2)+tmpdx(3)*tmpdx(3)) ! rod length
            area = dh * IBPenaltyBeta
            this%v_Exyz(1:3,i) = tmpxyz
            this%v_Evel(1:3,i) = tmpvel
            this%v_Ea(i) = area
        enddo
    endsubroutine RodUpdatePosVelArea_

    subroutine CylinderUpdatePosVelArea_(this)
        class(VirtualBody), intent(inout) :: this
        real(8) :: width(this%rbm%nND), normal_rate(3,this%rbm%nND), length, offset(3), penalty
        real(8) :: axis(3), normal(3), axis_rate(3), radial(3), radial_rate(3), omega(3), inv_scale, projection, rate
        integer :: i, node, side_points, left, right

        width = 0.d0
        do node = 1, this%rbm%nND-1
            length = vector_length(this%rbm%xyzful(node+1,1:3)-this%rbm%xyzful(node,1:3))
            width(node:node+1) = width(node:node+1) + 0.5d0*length
        enddo
        this%ring_normal(:,1) = this%rbm%triad_nn(:,1,1)
        this%inverse_tangent_span(1) = 0.d0
        normal_rate(:,1) = 0.d0
        do node = 2, this%rbm%nND
            left = node-1
            right = min(node+1,this%rbm%nND)
            offset = this%rbm%xyzful(right,1:3)-this%rbm%xyzful(left,1:3)
            length = vector_length(offset)
            if (length <= tiny(1.d0)) error stop 'Cannot define a collapsed cylinder centreline tangent'
            normal = offset/length
            this%ring_normal(:,node) = normal
            this%inverse_tangent_span(node) = 1.d0/length
            if (dot_product(this%rbm%triad_nn(:,1,node),normal) < -0.99d0) &
                error stop 'Circular rod centreline tangent is opposed to the beam director'
            offset = (this%rbm%velful(right,1:3)-this%rbm%velful(left,1:3))/length
            normal_rate(:,node) = offset-normal*dot_product(normal,offset)
        enddo
        side_points = this%rbm%nND*this%ring_points
        penalty = -2.d0*m_IBPenaltyAlpha*m_denIn
        !$OMP PARALLEL DO PRIVATE(node,offset,axis,normal,axis_rate,radial,radial_rate,omega,inv_scale,projection,rate) SCHEDULE(STATIC)
        do i = 1, this%v_nelmts
            node = this%marker_node(i)
            radial = matmul(this%rbm%triad_nn(:,2:3,node),this%marker_radial(:,i))
            omega = this%rbm%velful(node,4:6)
            radial_rate = cross_product(omega,radial)
            offset = radial
            if (node > 1) then
                ! Minimum rotation from the material director to the centreline tangent.
                ! Differentiate the same map for the no-slip velocity.
                axis = this%rbm%triad_nn(:,1,node)
                axis_rate = cross_product(omega,axis)
                normal = this%ring_normal(:,node)
                inv_scale = 1.d0/(1.d0+dot_product(axis,normal))
                projection = dot_product(radial,normal)*inv_scale
                offset = radial-projection*(axis+normal)
                rate = (dot_product(radial_rate-projection*axis_rate,normal) + &
                    dot_product(radial-projection*axis,normal_rate(:,node)))*inv_scale
                radial_rate = radial_rate-rate*(axis+normal)-projection*(axis_rate+normal_rate(:,node))
            endif
            this%v_Exyz(:,i) = this%rbm%xyzful(node,1:3) + offset
            this%v_Evel(:,i) = this%rbm%velful(node,1:3) + radial_rate
            this%v_Ea(i) = penalty*this%marker_area(i)
            if (i <= side_points) this%v_Ea(i) = this%v_Ea(i)*width(node)
        enddo
        !$OMP END PARALLEL DO
    end subroutine CylinderUpdatePosVelArea_

    subroutine DistributeCylinderLoad(this,marker,force)
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: marker
        real(8), intent(in) :: force(3)
        real(8) :: normal(3), axis(3), radial(3), projection, factor, radial_load(3), tangent_load(3), correction(3)
        integer :: node, left, right

        node = this%marker_node(marker)
        this%rbm%extful(node,1:3) = this%rbm%extful(node,1:3) + force
        radial = matmul(this%rbm%triad_nn(:,2:3,node),this%marker_radial(:,marker))
        if (node == 1) then
            this%rbm%extful(node,4:6) = this%rbm%extful(node,4:6) + cross_product(radial,force)
        else
            ! Transpose of the differentiated marker map, including its dependence on the neighbouring nodes.
            axis = this%rbm%triad_nn(:,1,node)
            normal = this%ring_normal(:,node)
            factor = 1.d0/(1.d0+dot_product(axis,normal))
            projection = dot_product(radial,normal)*factor
            factor = dot_product(force,axis+normal)*factor
            radial_load = force-factor*normal
            tangent_load = -projection*force-factor*(radial-projection*axis)
            this%rbm%extful(node,4:6) = this%rbm%extful(node,4:6) + cross_product(radial-projection*axis,radial_load)
            correction = (tangent_load-dot_product(tangent_load,normal)*normal)*this%inverse_tangent_span(node)
            left = node-1
            right = min(node+1,this%rbm%nND)
            this%rbm%extful(left,1:3) = this%rbm%extful(left,1:3) - correction
            this%rbm%extful(right,1:3) = this%rbm%extful(right,1:3) + correction
        endif
    end subroutine DistributeCylinderLoad

    subroutine SurfaceBuildPosVelArea_(this,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        !   compute displacement, velocity, area at surface element center
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8) :: Surfacetmpxyz(3,Surfacetmpnpts)
        integer :: Surfacetmpele(3,Surfacetmpnelmts)
        integer :: i,i1,i2,i3
        real(8) :: A(3),B(3),C(3),tmparea,IBPenaltyBeta
        IBPenaltyBeta = - m_IBPenaltyalpha* 2.0d0*m_denIn
        do i = 1,Surfacetmpnelmts
            i1 = Surfacetmpele(1,i)
            i2 = Surfacetmpele(2,i)
            i3 = Surfacetmpele(3,i)
            A = Surfacetmpxyz(1:3,i1)
            B = Surfacetmpxyz(1:3,i2)
            C = Surfacetmpxyz(1:3,i3)
            call cpt_incenter(this%v_Exyz0(1:3,i))
            call cpt_area(tmparea)
            this%v_Ea(i) = tmparea*IBPenaltyBeta
        enddo
        call this%SurfaceUpdatePosVel()
        contains
        subroutine cpt_incenter(Exyz)
            implicit none
            real(8), intent(out) :: Exyz(3)
            real(8) :: x1, x2, x3, y1, y2, y3, z1, z2, z3
            real(8) :: la, lb, lc, invC
                x1=A(1)
                x2=B(1)
                x3=C(1)
                y1=A(2)
                y2=B(2)
                y3=C(2)
                z1=A(3)
                z2=B(3)
                z3=C(3)
                la = sqrt((x2 - x3)**2 + (y2 - y3)**2 + (z2 - z3)**2)
                lb = sqrt((x3 - x1)**2 + (y3 - y1)**2 + (z3 - z1)**2)
                lc = sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
                invC = 1 / (la + lb + lc)
                Exyz(1) = (la*x1 + lb*x2 + lc*x3) * invC
                Exyz(2) = (la*y1 + lb*y2 + lc*y3) * invC
                Exyz(3) = (la*z1 + lb*z2 + lc*z3) * invC
        end subroutine cpt_incenter
        subroutine cpt_area(area)
            implicit none
            real(8), intent(out) :: area
            real(8) :: x1, x2, x3, y1, y2, y3, z1, z2, z3, ax, ay, az
                x1=A(1)
                x2=B(1)
                x3=C(1)
                y1=A(2)
                y2=B(2)
                y3=C(2)
                z1=A(3)
                z2=B(3)
                z3=C(3)
                ax =((z1-z2)*(y3-y2) + (y2-y1)*(z3-z2))
                ay =((x1-x2)*(z3-z2) + (z2-z1)*(x3-x2))
                az =((y1-y2)*(x3-x2) + (x2-x1)*(y3-y2))
                area=dsqrt( ax*ax + ay*ay + az*az)*0.5d0
        end subroutine cpt_area
    end subroutine SurfaceBuildPosVelArea_

    subroutine SurfaceUpdatePosVel_(this)
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer:: i
        do  i=1,this%v_nelmts
            this%v_Exyz(1:3,i)=matmul(this%rbm%TTTnxt(1:3,1:3),this%v_Exyz0(1:3,i))+this%rbm%XYZ(1:3)
            this%v_Evel(1:3,i)=[this%rbm%WWW3(2)*this%v_Exyz(3,i)-this%rbm%WWW3(3)*this%v_Exyz(2,i), &
                                this%rbm%WWW3(3)*this%v_Exyz(1,i)-this%rbm%WWW3(1)*this%v_Exyz(3,i), &
                                this%rbm%WWW3(1)*this%v_Exyz(2,i)-this%rbm%WWW3(2)*this%v_Exyz(1,i)] &
                                + this%rbm%UVW(1:3) + this%rbm%initXYZVel(1:3)
        enddo
    end subroutine SurfaceUpdatePosVel_

    subroutine UpdatePosVelArea_(this)
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        if (this%v_type .eq. 1 .and. (this%v_move .eq. 1 .or. this%rbm%iBodyModel .eq. 2)) then
            call this%PlateUpdatePosVelArea()
        elseif (this%v_type .eq. 0 .and. (this%v_move .eq. 1 .or. this%rbm%iBodyModel .eq. 2)) then
            call this%RodUpdatePosVelArea()
        elseif (this%v_type == BodyTypeCylinder .and. this%rbm%iBodyModel == BodyModelVFIFE) then
            call this%CylinderUpdatePosVelArea()
        elseif (this%v_type .eq. -1 .and. (this%v_move .eq. 1 .or. this%rbm%iBodyModel .eq. 2)) then
            call this%SurfaceUpdatePosVel()
        else
        endif
    end subroutine UpdatePosVelArea_

    FUNCTION vtor_(this,x)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: x
        integer :: vtor_
        vtor_ = 0
        if (this%v_type .eq. 1)then
            vtor_ = this%vtor(x)
        elseif (this%v_type .eq. 0)then
            vtor_ = this%vtor(x)
        elseif (this%v_type .eq. -1)then
            vtor_ = 1
        endif
    ENDFUNCTION vtor_
    FUNCTION rtov_(this,x)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: x
        integer :: rtov_
        rtov_ = this%rtov(x)
    ENDFUNCTION rtov_

    subroutine UpdateElmtInterp_(this,dh,xmin,ymin,zmin,xDim,yDim,zDim,boundaryConditions)
        use omp_lib
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        real(8),intent(in):: dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim,boundaryConditions(6)
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2)
        real(8)::x0,y0,z0,detx,dety,detz,invdh, lower(3), upper(3)
        integer::i0,j0,k0,iEL,x,y,z,i,j,k
        !==================================================================================================
        invdh = 1.D0/dh
        if (this%v_type == BodyTypeCylinder) then
            lower = [xmin,ymin,zmin]
            upper = lower + dh*dble([xDim-1,yDim-1,zDim-1])
            if (any(minval(this%v_Exyz,dim=2) < lower-1.d-8*dh) .or. &
                any(maxval(this%v_Exyz,dim=2) > upper+1.d-8*dh)) &
                error stop 'A circular rod marker has left its carrier block'
        endif
        i0 = floor((this%v_Exyz(1,1) - xmin) * invdh)
        x0 = xmin + dble(i0) * dh
        i0 = i0 + 1
        j0 = floor((this%v_Exyz(2,1) - ymin) * invdh)
        y0 = ymin + dble(j0) * dh
        j0 = j0 + 1
        k0 = floor((this%v_Exyz(3,1) - zmin) * invdh)
        z0 = zmin + dble(k0) * dh
        k0 = k0 + 1
        ! compute the velocity of IB nodes at element center
        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(iEL,i,j,k,x,y,z,rx,ry,rz,detx,dety,detz,ix,jy,kz)
        do  iEL=1,this%v_nelmts
            call minloc_fast(this%v_Exyz(1,iEL), x0, i0, invdh, i, detx)
            call minloc_fast(this%v_Exyz(2,iEL), y0, j0, invdh, j, dety)
            call minloc_fast(this%v_Exyz(3,iEL), z0, k0, invdh, k, detz)
            call trimedindex(i, xDim, ix, boundaryConditions(1:2))
            call trimedindex(j, yDim, jy, boundaryConditions(3:4))
            call trimedindex(k, zDim, kz, boundaryConditions(5:6))
            this%v_Ei(1:4,iEL) = ix
            this%v_Ei(5:8,iEL) = jy
            this%v_Ei(9:12,iEL) = kz
            do x=-1,2
                rx(x)=Phi(dble(x)-detx)
            enddo
            do y=-1,2
                ry(y)=Phi(dble(y)-dety)
            enddo
            do z=-1,2
                rz(z)=Phi(dble(z)-detz)
            enddo
            this%v_Ew(1:4,iEL) = rx
            this%v_Ew(5:8,iEL) = ry
            this%v_Ew(9:12,iEL) = rz
        enddo
        !$OMP END PARALLEL DO
        if (this%v_nelmts > 0) then
            this%ix_min = int(minval(this%v_Ei(1:4, 1:this%v_nelmts)))
            this%ix_max = int(maxval(this%v_Ei(1:4, 1:this%v_nelmts)))
        else
            this%ix_min = 1
            this%ix_max = 0
        endif

        contains
        ! return the array(index) <= x < array(index+1)
        ! assum uniform grid around x(x=i0) = x0
        SUBROUTINE minloc_fast(x_, x0_, i0_, invdh_, index_, offset_)
            implicit none
            integer, intent(in):: i0_
            real(8), intent(in):: x_, x0_, invdh_
            integer, intent(out):: index_
            real(8), intent(out):: offset_
            offset_ = (x_ - x0_)*invdh_
            index_ = floor(offset_)
            offset_ = offset_ - dble(index_)
            index_ = index_ + i0_
        END SUBROUTINE
        FUNCTION Phi(x_)
            IMPLICIT NONE
            real(8)::Phi,x_,r
            r=dabs(x_)
            if(r<1.0d0)then
                Phi=(3.d0-2.d0*r+dsqrt( 1.d0+4.d0*r*(1.d0-r)))*0.125d0
            elseif(r<2.0d0)then
                Phi=(5.d0-2.d0*r-dsqrt(-7.d0+4.d0*r*(3.d0-r)))*0.125d0
            else
                Phi=0.0d0
            endif
        ENDFUNCTION Phi
        SUBROUTINE trimedindex(i_, xDim_, ix_, boundaryConditions_)
            implicit none
            integer, intent(in):: boundaryConditions_(1:2)
            integer, intent(in):: i_, xDim_
            integer, intent(out):: ix_(-1:2)
            integer:: k_
            do k_=-1,2
                ix_(k_) = i_ + k_
                if (ix_(k_)<1) then
                    if(boundaryConditions_(1).eq.BCPeriodic) then
                        ix_(k_) = ix_(k_) + xDim_
                    else if((boundaryConditions_(1).eq.BCSymmetric .or. boundaryConditions_(1).eq.BCstationary_Wall) .and. ix_(k_).eq.0) then
                        ix_(k_) = 2
                    else if((boundaryConditions_(1).eq.BCstationary_Wall_halfway) .and. ix_(k_).eq.0) then
                        ix_(k_) = 1
                    else
                        write(*,*) 'index out of xmin bound', ix_(k_)
                        if (this%v_type == BodyTypeCylinder) error stop 'Cylinder IBM stencil crosses the carrier boundary'
                        stop
                    endif
                else if(ix_(k_)>xDim_) then
                    if(boundaryConditions_(2).eq.BCPeriodic) then
                        ix_(k_) = ix_(k_) - xDim_
                    else if((boundaryConditions_(2).eq.BCSymmetric .or. boundaryConditions_(2).eq.BCstationary_Wall) .and. ix_(k_).eq.xDim_+1) then
                        ix_(k_) = xDim_ - 1
                    else if((boundaryConditions_(2).eq.BCstationary_Wall_halfway) .and. ix_(k_).eq.xDim_+1) then
                        ix_(k_) = xDim_
                    else
                        write(*,*) 'index out of xmax bound', ix_(k_)
                        if (this%v_type == BodyTypeCylinder) error stop 'Cylinder IBM stencil crosses the carrier boundary'
                        stop
                    endif
                endif
            enddo
        END SUBROUTINE trimedindex
    end subroutine UpdateElmtInterp_

    subroutine interpolate_markers_velocity(this,xDim,yDim,zDim,first_x,uuu,interpolated)
        implicit none
        class(VirtualBody), intent(in) :: this
        integer, intent(in) :: xDim,yDim,zDim,first_x
        real(8), intent(in) :: uuu(zDim,yDim,xDim,1:3)
        real(8), intent(out) :: interpolated(3,this%v_nelmts)
        integer :: ix(-1:2),jy(-1:2),kz(-1:2),iEL,x,y,z
        real(8) :: rx(-1:2),ry(-1:2),rz(-1:2),vel(3)
        interpolated = 0.d0
        if (this%ix_max >= first_x .and. this%ix_min <= first_x + xDim - 1) then
            !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(iEL,x,y,z,rx,ry,rz,ix,jy,kz,vel)
            do iEL = 1, this%v_nelmts
                ix = this%v_Ei(1:4,iEL) - first_x + 1
                if (maxval(ix) < 1 .or. minval(ix) > xDim) cycle
                jy = this%v_Ei(5:8,iEL)
                kz = this%v_Ei(9:12,iEL)
                rx = this%v_Ew(1:4,iEL)
                ry = this%v_Ew(5:8,iEL)
                rz = this%v_Ew(9:12,iEL)
                vel = 0.d0
                do x = -1, 2
                    if (ix(x) < 1 .or. ix(x) > xDim) cycle
                    do y = -1, 2
                        do z = -1, 2
                            vel = vel + uuu(kz(z),jy(y),ix(x),1:3) * (rx(x)*ry(y)*rz(z))
                        enddo
                    enddo
                enddo
                interpolated(:,iEL) = vel
            enddo
            !$OMP END PARALLEL DO
        endif
        call sum_matrix(interpolated)
    end subroutine interpolate_markers_velocity

    SUBROUTINE calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,boundaryConditions,uuu,force,global_nx,first_x)
        ! calculate elements interaction force using IB method
        IMPLICIT NONE
        integer,intent(in):: bodies(0:m_nFish)
        real(8),intent(in):: dt,dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim,boundaryConditions(6)
        integer,intent(in),optional:: global_nx,first_x
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
        !================================
        integer:: iFish, i, marker, gnx, fx
        integer:: iterLBM
        real(8):: dmaxLBM,dsum
        real(8)::tol,ntol,initial_slip,final_slip,max_slip,slip,dmax_sync(1)
        real(8),allocatable:: u_interp(:,:)
        gnx = xDim
        if (present(global_nx)) gnx = global_nx
        fx = 1
        if (present(first_x)) fx = first_x
        ! update virtual body shape and velocity
        do i = 1, bodies(0)
            iFish = bodies(i)
            if (VBodies(iFish)%v_move == 1 .or. VBodies(iFish)%rbm%iBodyModel == BodyModelVFIFE .or. VBodies(iFish)%count_Interp == 0) then
                if (VBodies(iFish)%v_type == BodyTypeCylinder) then
                    call VBodies(iFish)%UpdateElmtInterp(dh,xmin,ymin,zmin,gnx,yDim,zDim,boundaryConditions)
                else
                    call VBodies(iFish)%UpdateElmtInterp(dh,xmin,ymin,zmin,gnx,yDim,zDim,m_boundaryConditions)
                endif
                VBodies(iFish)%count_Interp = 1
            endif
            VBodies(iFish)%v_Eforce = 0.0d0
        enddo
        if (bodies(0) .gt. 0) then
            ! calculate interaction force using immersed-boundary method
            iterLBM=0
            dmaxLBM=1d10
            initial_slip = 0.d0
            do  while( iterLBM<m_ntolLBM .and. dmaxLBM>m_dtolLBM)
                dmaxLBM = 0.d0
                dsum=0.0d0
                do i = 1, bodies(0)
                    iFish = bodies(i)
                    call VBodies(iFish)%PenaltyForce(dt,dh,xDim,yDim,zDim,fx,tol,ntol,uuu)
                    dmaxLBM = dmaxLBM + tol
                    dsum = dsum + ntol
                enddo
                dmaxLBM=dmaxLBM/(dsum * m_Uref)
                dmax_sync(1) = dmaxLBM
                call max_values(dmax_sync)
                dmaxLBM = dmax_sync(1)
                iterLBM=iterLBM+1
                if (iterLBM == 1) initial_slip = dmaxLBM
            enddo
        endif
        ! update body load and fluid force
        do i = 1, bodies(0)
            iFish = bodies(i)
            VBodies(iFish)%rbm%extful = 0.0d0
            ! to do, consider gravity
        enddo
        do i = 1, bodies(0)
            iFish = bodies(i)
            call VBodies(iFish)%FluidVolumeForce(dh,xDim,yDim,zDim,fx,force)
            if (VBodies(iFish)%v_type == BodyTypeCylinder) then
                allocate(u_interp(3, VBodies(iFish)%v_nelmts))
                call interpolate_markers_velocity(VBodies(iFish), xDim, yDim, zDim, fx, uuu, u_interp)
                final_slip = 0.d0
                max_slip = 0.d0
                !$OMP PARALLEL DO PRIVATE(slip) REDUCTION(+:final_slip) REDUCTION(MAX:max_slip)
                do marker = 1, VBodies(iFish)%v_nelmts
                    slip = sum(abs(VBodies(iFish)%v_Evel(:,marker) - u_interp(:,marker))) / m_Uref
                    final_slip = final_slip + slip
                    max_slip = max(max_slip,slip)
                enddo
                !$OMP END PARALLEL DO
                deallocate(u_interp)
                if (is_root) write(*,'(A,I0,A,I0,A,3(1X,ES12.4))') 'Cylinder IBM body ',iFish,', iterations ',iterLBM, &
                    ', block initial / body final mean / body final max slip:',initial_slip, &
                    final_slip/dble(VBodies(iFish)%v_nelmts),max_slip
                if (VBodies(iFish)%rbm%iBodyModel == BodyModelVFIFE) call VBodies(iFish)%PrepareSubstepImpedance(iterLBM)
            endif
        enddo
    END SUBROUTINE

    SUBROUTINE FluidVolumeForce_(this,dh,xDim,yDim,zDim,first_x,force)
        USE, INTRINSIC :: IEEE_ARITHMETIC
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        real(8),intent(in):: dh
        integer,intent(in):: xDim,yDim,zDim,first_x
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
        !==================================================================================================
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2),forcetemp(1:3)
        real(8):: forceElemTemp(3),invh3
        !==================================================================================================
        integer::x,y,z,iEL,i1,i2
        !==================================================================================================
        invh3 = (1.d0/dh)**3
        ! compute the velocity of IB nodes at element center
        do  iEL=1,this%v_nelmts
            ix = this%v_Ei(1:4,iEL) - first_x + 1
            jy = this%v_Ei(5:8,iEL)
            kz = this%v_Ei(9:12,iEL)
            rx = this%v_Ew(1:4,iEL)
            ry = this%v_Ew(5:8,iEL)
            rz = this%v_Ew(9:12,iEL)
            forceElemTemp = this%v_Eforce(1:3,iEL)
            if (this%v_type == BodyTypeCylinder) then
                call DistributeCylinderLoad(this,iEL,forceElemTemp)
            else
                i1=this%rbm%ele(this%vtor_f(iEL),1)
                i2=this%rbm%ele(this%vtor_f(iEL),2)
                this%rbm%extful(i1,1:3) = this%rbm%extful(i1,1:3) + 0.5d0 * forceElemTemp
                this%rbm%extful(i2,1:3) = this%rbm%extful(i2,1:3) + 0.5d0 * forceElemTemp
            endif
            forceElemTemp(1:3) = forceElemTemp(1:3) * invh3
            if (maxval(ix) < 1 .or. minval(ix) > xDim) cycle
            do x=-1,2
                if (ix(x) < 1 .or. ix(x) > xDim) cycle
                do y=-1,2
                    do z=-1,2
                        forceTemp(1:3) = -forceElemTemp(1:3)*rx(x)*ry(y)*rz(z)
                        ! add flow body force
                        force(kz(z),jy(y),ix(x),1:3) = force(kz(z),jy(y),ix(x),1:3) + forceTemp(1:3)
                    enddo
                enddo
            enddo
        enddo
    END SUBROUTINE FluidVolumeForce_

    pure function marker_slip(this,iEL,uuu) result(slip)
        class(VirtualBody), intent(in) :: this
        integer, intent(in) :: iEL
        real(8), intent(in) :: uuu(:,:,:,:)
        real(8) :: slip(3), rx(-1:2), ry(-1:2), rz(-1:2)
        integer :: ix(-1:2), jy(-1:2), kz(-1:2), x, y, z

        ix = this%v_Ei(1:4,iEL)
        jy = this%v_Ei(5:8,iEL)
        kz = this%v_Ei(9:12,iEL)
        rx = this%v_Ew(1:4,iEL)
        ry = this%v_Ew(5:8,iEL)
        rz = this%v_Ew(9:12,iEL)
        slip = 0.d0
        do x = -1, 2
            do y = -1, 2
                do z = -1, 2
                    slip = slip + uuu(kz(z),jy(y),ix(x),:)*rx(x)*ry(y)*rz(z)
                enddo
            enddo
        enddo
        slip = this%v_Evel(:,iEL)-slip
    end function marker_slip

    SUBROUTINE PenaltyForce_(this,dt,dh,xDim,yDim,zDim,first_x,tolerance,ntolsum,uuu)
        USE, INTRINSIC :: IEEE_ARITHMETIC
        IMPLICIT NONE
        real(8),intent(in):: dt,dh
        integer,intent(in):: xDim,yDim,zDim,first_x
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        class(VirtualBody), intent(inout) :: this
        real(8),intent(out)::tolerance, ntolsum
        !======================================================
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2),forcetemp(1:3)
        real(8):: velElemIB(3),forceElemTemp(this%v_nelmts,3),invh3
        real(8):: interpolated(3,this%v_nelmts),slip_l1(this%v_nelmts)
        !======================================================
        integer:: x,y,z,iEL
        !======================================================
        invh3 = 0.5d0*dt*(1.d0/dh)**3/m_denIn
        ntolsum = dble(this%v_nelmts)
        ! compute the velocity of IB nodes at element center
        call interpolate_markers_velocity(this,xDim,yDim,zDim,first_x,uuu,interpolated)
        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(velElemIB,forceTemp)
        do  iEL=1,this%v_nelmts
            velElemIB = this%v_Evel(1:3,iEL) - interpolated(1:3,iEL)
            forceTemp(1:3) = velElemIB(1:3)*this%v_Ea(iEL)
            slip_l1(iEL) = dabs(velElemIB(1)) + dabs(velElemIB(2)) + dabs(velElemIB(3))
            this%v_Eforce(1:3,iEL) = this%v_Eforce(1:3,iEL) + forceTemp
            forceElemTemp(iEL,1:3) = forceTemp * invh3
        enddo
        !$OMP END PARALLEL DO
        tolerance = sum(slip_l1)
        if (.not. IEEE_IS_FINITE(tolerance)) then
            call parallel_abort('NaN found in PenaltyForce')
        endif

        ! correct velocity
        if (this%ix_max >= first_x .and. this%ix_min <= first_x + xDim - 1) then
            do  iEL=1,this%v_nelmts
                ix = this%v_Ei(1:4,iEL) - first_x + 1
                if (maxval(ix) < 1 .or. minval(ix) > xDim) cycle
                jy = this%v_Ei(5:8,iEL)
                kz = this%v_Ei(9:12,iEL)
                rx = this%v_Ew(1:4,iEL)
                ry = this%v_Ew(5:8,iEL)
                rz = this%v_Ew(9:12,iEL)
                do x=-1,2
                    if (ix(x) < 1 .or. ix(x) > xDim) cycle
                    do y=-1,2
                        do z=-1,2
                            uuu(kz(z),jy(y),ix(x),1:3) = uuu(kz(z),jy(y),ix(x),1:3) - forceElemTemp(iEL,1:3)*rx(x)*ry(y)*rz(z)
                        enddo
                    enddo
                enddo
            enddo
        endif
    END SUBROUTINE PenaltyForce_

    subroutine PlateBuild_(this)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer:: i, j
        allocate(this%rtov(this%rbm%nEL+1))
        this%v_nelmts = 0
        do i=1,this%rbm%nEL
            this%rtov(i) = this%v_nelmts + 1
            this%v_nelmts = this%v_nelmts + this%rbm%r_Nspan(i)
        enddo
        this%rtov(this%rbm%nEL+1) = this%v_nelmts + 1
        allocate(this%vtor(this%v_nelmts))
        do i=1,this%rbm%nEL
            do j= this%rtov(i), this%rtov(i+1)-1
                this%vtor(j) = i
            enddo
        enddo
        allocate(this%v_Exyz(3,this%v_nelmts), this%v_Ea(this%v_nelmts), this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts), this%v_Ei(12,this%v_nelmts), this%v_Ew(12,this%v_nelmts))
        call this%PlateUpdatePosVelArea()
    end subroutine PlateBuild_

    subroutine RodBuild_(this)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer:: i
        this%v_nelmts = this%rbm%nEL
        allocate(this%vtor(this%v_nelmts))
        do i=1,this%v_nelmts
            this%vtor(i) = i
        enddo
        allocate(this%v_Exyz(3,this%v_nelmts), this%v_Ea(this%v_nelmts), this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts), this%v_Ei(12,this%v_nelmts), this%v_Ew(12,this%v_nelmts))
        call this%RodUpdatePosVelArea()
    end subroutine RodBuild_

    subroutine CylinderBuild_(this)
        class(VirtualBody), intent(inout) :: this
        integer :: node, j, marker, band, ring_count
        integer(8) :: marker_count
        real(8) :: angle, r, radius_fraction, area

        if (2.d0*dble(this%cap_bands) > sqrt(dble(huge(this%v_nelmts)))) error stop 'Too many cylinder cap markers'
        marker_count = int(this%rbm%nND,8)*this%ring_points + 4_8*int(this%cap_bands,8)**2
        if (marker_count > int(huge(this%v_nelmts),8)) error stop 'Too many cylinder markers'
        this%v_nelmts = int(marker_count)
        allocate(this%marker_node(this%v_nelmts),this%marker_radial(2,this%v_nelmts),this%marker_area(this%v_nelmts))
        allocate(this%ring_normal(3,this%rbm%nND),this%inverse_tangent_span(this%rbm%nND),this%step_width(this%rbm%nND))
        allocate(this%v_Exyz(3,this%v_nelmts),this%v_Ea(this%v_nelmts),this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts),this%v_Ei(12,this%v_nelmts),this%v_Ew(12,this%v_nelmts))
        marker = 0
        do node = 1, this%rbm%nND
            do j = 0, this%ring_points-1
                marker = marker + 1
                angle = 2.d0*pi*dble(j)/dble(this%ring_points)
                this%marker_node(marker) = node
                this%marker_radial(:,marker) = this%radius*[cos(angle),sin(angle)]
                this%marker_area(marker) = 2.d0*pi*this%radius/dble(this%ring_points)
            enddo
        enddo
        ! Closed free end: equal-area sectors in concentric annuli. No cap at the wall-mounted root.
        if (this%cap_bands > 0) then
            area = pi*this%radius**2/dble(4*this%cap_bands**2)
            do band = 1, this%cap_bands
                radius_fraction = sqrt(0.5d0*(dble(band-1)**2+dble(band)**2))/dble(this%cap_bands)
                r = this%radius*radius_fraction
                ring_count = 4*(2*band-1)
                do j = 0, ring_count-1
                    marker = marker + 1
                    angle = 2.d0*pi*(dble(j)+0.5d0)/dble(ring_count)
                    this%marker_node(marker) = this%rbm%nND
                    this%marker_radial(:,marker) = r*[cos(angle),sin(angle)]
                    this%marker_area(marker) = area
                enddo
            enddo
        endif
        this%v_Eforce = 0.d0
        call this%CylinderUpdatePosVelArea()
    end subroutine CylinderBuild_

    subroutine PrepareSubstepImpedance_(this,iterLBM)
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: iterLBM
        real(8), parameter :: g0 = 0.375d0
        real(8) :: c_imp, coeff, area_cap, rf2, length
        real(8) :: a0(this%rbm%nND), s2(this%rbm%nND)
        integer :: n, node, band

        if (this%rbm%iBodyModel /= BodyModelVFIFE .or. iterLBM <= 0 .or. m_IBPenaltyAlpha <= 0.d0) then
            this%rbm%substep_imp%active = .false.
            this%last_imp_coeff = 0.d0
            return
        endif
        c_imp = (1.d0 - (1.d0 - min(m_IBPenaltyAlpha*g0, 1.d0))**iterLBM) / g0
        coeff = 2.d0 * c_imp * m_denIn
        n = this%rbm%nND
        this%step_width = 0.d0
        do node = 1, n - 1
            length = vector_length(this%rbm%xyzful(node+1,1:3) - this%rbm%xyzful(node,1:3))
            this%step_width(node:node+1) = this%step_width(node:node+1) + 0.5d0*length
        enddo
        if (.not. allocated(this%rbm%substep_imp%c_a0)) then
            allocate(this%rbm%substep_imp%c_a0(n), this%rbm%substep_imp%c_s2(n), &
                this%rbm%substep_imp%ring_normal(3,n), this%rbm%substep_imp%inv_span(n), &
                this%rbm%substep_imp%frame0(3,3,n), this%rbm%substep_imp%vel0(n,6), &
                this%rbm%substep_imp%vel_accum(n,6), this%rbm%substep_imp%load_accum(n,6))
        endif
        do node = 1, n
            a0(node) = 2.d0*pi*this%radius*this%step_width(node)
            s2(node) = 0.5d0*(this%radius**2)*a0(node)
        enddo
        if (this%cap_bands > 0) then
            a0(n) = a0(n) + pi*this%radius**2
            area_cap = pi*this%radius**2 / dble(4*this%cap_bands**2)
            do band = 1, this%cap_bands
                rf2 = 0.5d0*(dble(band-1)**2 + dble(band)**2) / dble(this%cap_bands**2)
                s2(n) = s2(n) + 0.5d0*(this%radius**2)*rf2 * dble(4*(2*band-1)) * area_cap
            enddo
        endif
        this%rbm%substep_imp%c_a0 = coeff * a0
        this%rbm%substep_imp%c_s2 = coeff * s2
        this%rbm%substep_imp%ring_normal = this%ring_normal
        this%rbm%substep_imp%inv_span = this%inverse_tangent_span
        this%rbm%substep_imp%frame0 = this%rbm%triad_nn
        this%rbm%substep_imp%vel0 = this%rbm%velful
        this%rbm%substep_imp%vel_accum = 0.d0
        this%rbm%substep_imp%load_accum = 0.d0
        this%rbm%substep_imp%time_accum = 0.d0
        this%rbm%substep_imp%active = .true.
        this%last_imp_coeff = coeff
    end subroutine PrepareSubstepImpedance_

    subroutine SyncSubstepImpedanceForce(bodies,dt,dh,xDim,yDim,zDim,uuu,force,first_x)
        implicit none
        integer,intent(in):: bodies(0:m_nFish),xDim,yDim,zDim
        integer,intent(in),optional:: first_x
        real(8),intent(in):: dt,dh
        real(8),intent(inout):: uuu(zDim,yDim,xDim,1:3), force(zDim,yDim,xDim,1:3)
        integer:: i,iFish,fx
        fx = 1
        if (present(first_x)) fx = first_x
        do i = 1, bodies(0)
            iFish = bodies(i)
            if (VBodies(iFish)%v_type == BodyTypeCylinder .and. VBodies(iFish)%rbm%iBodyModel == BodyModelVFIFE) then
                call VBodies(iFish)%ApplySubstepImpedanceSync(dt,dh,xDim,yDim,zDim,fx,uuu,force)
            endif
        enddo
    end subroutine SyncSubstepImpedanceForce

    subroutine ApplySubstepImpedanceSync_(this,dt,dh,xDim,yDim,zDim,first_x,uuu,force)
        implicit none
        class(VirtualBody), intent(inout) :: this
        real(8),intent(in):: dt,dh
        integer,intent(in):: xDim,yDim,zDim,first_x
        real(8),intent(inout):: uuu(zDim,yDim,xDim,1:3), force(zDim,yDim,xDim,1:3)
        real(8) :: vel_mean(this%rbm%nND,6), load_mean(this%rbm%nND,6), dv(this%rbm%nND,6)
        real(8) :: dnr(3,this%rbm%nND), df_marker(3,this%v_nelmts)
        real(8) :: voff(3), nrm(3), axis(3), radial(3), omega(3), axis_rate(3), radial_rate(3), dv_m(3)
        real(8) :: inv_scale, projection, rate, dA, invh3_u, invh3_f, w
        real(8) :: rx(-1:2), ry(-1:2), rz(-1:2)
        integer :: ix(-1:2), jy(-1:2), kz(-1:2)
        integer :: n, node, left, right, side_points, iEL, x, y, z

        if ((.not. this%rbm%substep_imp%active) .or. this%rbm%substep_imp%time_accum <= 0.d0) then
            this%rbm%substep_imp%active = .false.
            return
        endif
        n = this%rbm%nND
        vel_mean = this%rbm%substep_imp%vel_accum / this%rbm%substep_imp%time_accum
        load_mean = this%rbm%substep_imp%load_accum / this%rbm%substep_imp%time_accum
        this%rbm%extful = this%rbm%extful + load_mean
        dv = vel_mean - this%rbm%substep_imp%vel0
        dv(1,:) = 0.d0
        dnr = 0.d0
        do node = 2, n
            left = node - 1
            right = min(node + 1, n)
            nrm = this%rbm%substep_imp%ring_normal(:,node)
            voff = (dv(right,1:3) - dv(left,1:3)) * this%rbm%substep_imp%inv_span(node)
            dnr(:,node) = voff - nrm * dot_product(nrm, voff)
        enddo
        side_points = n * this%ring_points
        !$OMP PARALLEL DO PRIVATE(node,radial,omega,radial_rate,axis,axis_rate,nrm,inv_scale,projection,rate,dv_m,dA) SCHEDULE(STATIC)
        do iEL = 1, this%v_nelmts
            node = this%marker_node(iEL)
            if (node == 1) then
                df_marker(:,iEL) = 0.d0
                cycle
            endif
            radial = matmul(this%rbm%substep_imp%frame0(:,2:3,node), this%marker_radial(:,iEL))
            omega = dv(node,4:6)
            radial_rate = cross_product(omega, radial)
            axis = this%rbm%substep_imp%frame0(:,1,node)
            axis_rate = cross_product(omega, axis)
            nrm = this%rbm%substep_imp%ring_normal(:,node)
            inv_scale = 1.d0 / (1.d0 + dot_product(axis, nrm))
            projection = dot_product(radial, nrm) * inv_scale
            rate = (dot_product(radial_rate - projection*axis_rate, nrm) + &
                dot_product(radial - projection*axis, dnr(:,node))) * inv_scale
            radial_rate = radial_rate - rate*(axis + nrm) - projection*(axis_rate + dnr(:,node))
            dv_m = dv(node,1:3) + radial_rate
            dA = this%marker_area(iEL)
            if (iEL <= side_points) dA = dA * this%step_width(node)
            df_marker(:,iEL) = -this%last_imp_coeff * dA * dv_m
            this%v_Eforce(:,iEL) = this%v_Eforce(:,iEL) + df_marker(:,iEL)
        enddo
        !$OMP END PARALLEL DO
        invh3_u = 0.5d0 * dt * (1.d0/dh)**3 / m_denIn
        invh3_f = (1.d0/dh)**3
        if (this%ix_max >= first_x .and. this%ix_min <= first_x + xDim - 1) then
            do iEL = 1, this%v_nelmts
                if (this%marker_node(iEL) == 1) cycle
                ix = this%v_Ei(1:4,iEL) - first_x + 1
                if (maxval(ix) < 1 .or. minval(ix) > xDim) cycle
                jy = this%v_Ei(5:8,iEL)
                kz = this%v_Ei(9:12,iEL)
                rx = this%v_Ew(1:4,iEL)
                ry = this%v_Ew(5:8,iEL)
                rz = this%v_Ew(9:12,iEL)
                do x = -1, 2
                    if (ix(x) < 1 .or. ix(x) > xDim) cycle
                    do y = -1, 2
                        do z = -1, 2
                            w = rx(x)*ry(y)*rz(z)
                            uuu(kz(z),jy(y),ix(x),1:3) = uuu(kz(z),jy(y),ix(x),1:3) - (df_marker(1:3,iEL)*invh3_u)*w
                            force(kz(z),jy(y),ix(x),1:3) = force(kz(z),jy(y),ix(x),1:3) - (df_marker(1:3,iEL)*invh3_f)*w
                        enddo
                    enddo
                enddo
            enddo
        endif
        this%rbm%substep_imp%active = .false.
        this%rbm%substep_imp%time_accum = 0.d0
    end subroutine ApplySubstepImpedanceSync_

    subroutine SurfaceBuild_(this)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        call Read_gmsh(this%rbm%FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        this%v_nelmts = Surfacetmpnelmts
        allocate(this%v_Exyz0(3,this%v_nelmts))
        allocate(this%v_Exyz(3,this%v_nelmts), this%v_Ea(this%v_nelmts), this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts), this%v_Ei(12,this%v_nelmts), this%v_Ew(12,this%v_nelmts))
        call this%SurfaceBuildPosVelArea(Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        deallocate(Surfacetmpxyz,Surfacetmpele)
    end subroutine SurfaceBuild_

    subroutine Read_gmsh(FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        implicit none
        character (LEN=40),intent(in):: FEmeshName
        character (LEN=40):: gmshName
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        integer :: fileiD = 111, num, i, temp_prop(4)
        i = index(FEmeshName, '.')
        gmshName = FEmeshName(:i) // 'msh'
        open(unit=fileiD, file = trim(adjustl(gmshName)) )! read *.msh file
            ! read nodes
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*) num
            Surfacetmpnpts = num
            allocate(Surfacetmpxyz(3,Surfacetmpnpts))
            do i = 1,Surfacetmpnpts
                read(fileiD,*)num,Surfacetmpxyz(1,i),Surfacetmpxyz(2,i),Surfacetmpxyz(3,i)
            enddo
            ! read element
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*) num
            Surfacetmpnelmts = num
            do i = 1,Surfacetmpnelmts
                read(fileiD,*)num,temp_prop(1:4)
                if((temp_prop(1)==2) .and. (temp_prop(2)==2) .and. (temp_prop(3)==0)) then
                    Surfacetmpnelmts = Surfacetmpnelmts-num+1
                    exit
                endif
            enddo
            backspace(fileiD)
            allocate(Surfacetmpele(3,Surfacetmpnelmts))
            do i = 1,Surfacetmpnelmts
                read(fileiD,*)num,temp_prop(1:4),Surfacetmpele(1,i),Surfacetmpele(2,i),Surfacetmpele(3,i)
            enddo
        close(fileiD)
    endsubroutine Read_gmsh

    subroutine SurfacetoBeam_write(FEmeshName)
        implicit none
        character (LEN=40),intent(inout):: FEmeshName
        integer :: fileiD = 111, i, num
        real(8) :: Surfacetmpxyz(3,3)
        i = index(FEmeshName, '.')
        FEmeshName = FEmeshName(:i) // 'msh'
        open(unit=fileiD, file = trim(adjustl(FEmeshName)) )
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            do i = 1,3
                read(fileiD,*)num,Surfacetmpxyz(1,i),Surfacetmpxyz(2,i),Surfacetmpxyz(3,i)
            enddo
        close(fileiD)
        i = index(FEmeshName, '.')
        FEmeshName = FEmeshName(:i) // 'dat'
        open(unit=fileiD, file = trim(adjustl(FEmeshName)))! write *.dat file
            write(fileiD,*) "Frame3D(This is a .dat file converted from .msh file)"
        close(fileiD)
        open(unit=fileiD, file = trim(adjustl(FEmeshName)),position='append')! write *.dat file
            write(fileiD,*) "     3     1     1"
            write(fileiD,*) "END"
            write(fileiD,*) "     3"
            do i = 1,3
                write(fileiD,*) i,Surfacetmpxyz(1,i),Surfacetmpxyz(2,i),Surfacetmpxyz(3,i),"   0.0   0.0   0. 0. 1."
            enddo
            write(fileiD,*) "END"
            write(fileiD,*) "     1     I     J     K  TYPE   MAT   LEN"
            write(fileiD,*) "     1     1     2     3     3     1     0"
            write(fileiD,*) "END"
            write(fileiD,*) "     1  XTRA  YTRA  ZTRA  XROT  YROT  ZROT"
            write(fileiD,*) "     1     1     0     0     0     0     0"
            write(fileiD,*) "END"
            write(fileiD,*) "     1   E           G           A           RHO         GAMMA       IP          IA          IB"
            write(fileiD,*) "     1   0.100D+01   0.100D+01   0.100D+01   0.100D+01   0.000D+00   0.100D+01   0.150D+01   0.500D+00"
            write(fileiD,*) "END"
        close(fileiD)
    endsubroutine SurfacetoBeam_write

    subroutine Write_body_(this,iFish,time,idfile)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        real(8),intent(in) :: time
        if (this%v_type .eq. 1) then
            call this%PlateWrite_body(iFish,idfile)
        elseif (this%v_type .eq. 0) then
            call this%RodWrite_body(iFish,idfile)
        elseif (this%v_type == BodyTypeCylinder) then
            call this%CylinderWrite_body(iFish,idfile)
        elseif (this%v_type .eq. -1) then
            call this%SurfaceWrite_body(iFish,time,idfile)
        else
            write(*, *) "body type not implemented", this%v_type
        endif
    endsubroutine Write_body_

    subroutine PlateWrite_body_(this,iFish,idfile)
        ! to do: generate a temporary mesh
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        real(8):: tmpxyz(3)
        integer:: i, i1, i2
        integer,parameter::nameLen=10
        character (LEN=nameLen):: idstr
        !write zone title
        write(idstr,  '(I3.3)') iFish ! assume iFish < 1000
        write(idfile, '(A,A,A,I7,A,I7,A)') 'ZONE    T = "fish',trim(idstr), '" N = ',2*this%rbm%nND,', E = ',this%rbm%nEL,', DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL'
        !write data
        do i = 1,this%rbm%nND
            tmpxyz = this%rbm%xyzful(i,1:3)
            write(idfile, *) (tmpxyz - this%rbm%r_Lspan(i) * this%rbm%r_dirc(i,1:3))/m_Lref
            write(idfile, *) (tmpxyz + this%rbm%r_Rspan(i) * this%rbm%r_dirc(i,1:3))/m_Lref
        enddo
        do  i=1,this%rbm%nEL
            i1 = this%rbm%ele(i,1)
            i2 = this%rbm%ele(i,2)
            write(idfile, *) 2*i1 -1, 2*i1,2*i2,2*i2-1
        enddo
    end subroutine PlateWrite_body_

    subroutine RodWrite_body_(this,iFish,idfile)
        ! to do: generate a temporary mesh
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        integer:: i, i1, i2
        integer,parameter::nameLen=10
        character (LEN=nameLen):: idstr
        !write zone title
        write(idstr,  '(I3.3)') iFish ! assume iFish < 1000
        write(idfile, '(A,A,A,I7,A,I7,A)') 'ZONE    T = "fish',trim(idstr), '" N = ',this%rbm%nND,', E = ',this%rbm%nEL,', DATAPACKING=POINT, ZONETYPE=FELINESEG'
        !write data
        do i = 1,this%rbm%nND
            write(idfile, *) this%rbm%xyzful(i,1:3)/m_Lref
        enddo
        do  i=1,this%rbm%nEL
            i1 = this%rbm%ele(i,1)
            i2 = this%rbm%ele(i,2)
            write(idfile, *) i1,i2
        enddo
    end subroutine RodWrite_body_

    subroutine CylinderWrite_body_(this,iFish,idfile)
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: iFish, idfile
        integer :: ring, j, i, next, start, n, side_points
        character(len=3) :: id

        call this%CylinderUpdatePosVelArea()
        write(id,'(I3.3)') iFish
        n = this%ring_points
        side_points = this%rbm%nND*n
        write(idfile,'(A,I0,A,I0,A)') 'ZONE T="cylinder'//id//'_side", N=',side_points, &
            ', E=',this%rbm%nEL*n, ', DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL'
        do i = 1, side_points
            write(idfile,'(3ES24.15)') this%v_Exyz(:,i)/m_Lref
        enddo
        do ring = 1, this%rbm%nEL
            start = (ring-1)*n
            do j = 1, n
                i = start+j
                next = start+mod(j,n)+1
                write(idfile,'(4(I0,1X))') i,next,next+n,i+n
            enddo
        enddo
        if (this%cap_bands > 0) then
            write(idfile,'(A,I0,A)') 'ZONE T="cylinder'//id//'_cap_markers", I=',this%v_nelmts-side_points,', DATAPACKING=POINT'
            do i = side_points+1, this%v_nelmts
                write(idfile,'(3ES24.15)') this%v_Exyz(:,i)/m_Lref
            enddo
        endif
    end subroutine CylinderWrite_body_

    subroutine SurfaceWrite_body_(this,iFish,time,idfile)
        ! to do: generate a temporary mesh
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        real(8):: time,tmpxyz(3)
        integer:: i, i1, i2, i3
        integer,parameter::nameLen=10
        character (LEN=nameLen):: idstr
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        write(idstr, '(I3.3)') iFish ! assume iFish < 1000
        if (time .lt. 1e-5) then
            call Read_gmsh(this%rbm%FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
            do  i=1,Surfacetmpnpts
                Surfacetmpxyz(1:3,i)=matmul(this%rbm%TTTnxt(1:3,1:3),Surfacetmpxyz(1:3,i))+this%rbm%XYZ(1:3)
            enddo
            write(idfile, '(A,A,A,I7,A,I7,A)') 'ZONE    T = "',trim(idstr), '" N=',Surfacetmpnpts,', E=',Surfacetmpnelmts,', DATAPACKING=POINT, ZONETYPE=FETRIANGLE'
            do i = 1,Surfacetmpnpts
                tmpxyz = Surfacetmpxyz(1:3,i)
                write(idfile, *) tmpxyz/m_Lref
            enddo
            do  i=1,Surfacetmpnelmts
                i1 = Surfacetmpele(1,i)
                i2 = Surfacetmpele(2,i)
                i3 = Surfacetmpele(3,i)
                write(idfile, *) i1, i2, i3
            enddo
            deallocate(Surfacetmpxyz,Surfacetmpele)
        else
            !write(idfile, '(A)') 'variables = "X" "Y" "Z" "TTTnxt(RotMat)"'
            write(idfile, '(10E20.10)') this%rbm%XYZ(1),this%rbm%XYZ(2),this%rbm%XYZ(3)
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(1,1),this%rbm%TTTnxt(1,2),this%rbm%TTTnxt(1,3)
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(2,1),this%rbm%TTTnxt(2,2),this%rbm%TTTnxt(2,3)
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(3,1),this%rbm%TTTnxt(3,2),this%rbm%TTTnxt(3,3)
        endif
    end subroutine SurfaceWrite_body_

    pure integer function count_tokens(line)
        implicit none
        character(len=*), intent(in) :: line
        integer :: i, n
        logical :: in_token
        character(len=1) :: ch

        count_tokens = 0
        in_token = .false.
        n = len_trim(line)
        do i = 1, n
            ch = line(i:i)
            if (ch == ' ' .or. ch == achar(9) .or. ch == achar(13) .or. ch == ',') then
                in_token = .false.
            else if (.not. in_token) then
                count_tokens = count_tokens + 1
                in_token = .true.
            endif
        enddo
    end function count_tokens

end module SolidBody
