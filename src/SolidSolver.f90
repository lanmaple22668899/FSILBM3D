module SolidSolver
    use VFIFEBeam, only: CircularBeam, SubstepImpedance, MagneticDipole, vector_length, rotation_vector, orthonormalise_frame
    implicit none
    private
    integer, parameter :: m_idat = 12
    real(8), parameter :: m_pi = 3.141592653589793d0
    real(8) :: m_dampK = 0.d0, m_dampM = 0.d0
    real(8) :: m_g(3) = 0.d0
    public :: BeamSolver, Set_SolidSolver_Params
    integer, parameter, public :: BodyModelVFIFE = 3
    type :: BeamSolver
        character(len=40) :: FEmeshName
        integer :: iBodyModel
        logical :: circular_section = .false.
        type(CircularBeam) :: vfife
        type(SubstepImpedance) :: substep_imp
        type(MagneticDipole) :: mag
        real(8) :: magR = 0.d0, mag_stress = 0.d0, mag_freq = 0.d0, mag_phase_deg = 0.d0, mag_phase_rad = 0.d0
        real(8) :: mag_dir(3) = [1.d0, 0.d0, 0.d0]
        real(8) :: mag_b0(3) = 0.d0, mag_bc(3) = 0.d0, mag_bs(3) = 0.d0
        real(8), allocatable :: r_Lspan(:)
        real(8), allocatable :: r_Rspan(:)
        integer, allocatable :: r_Nspan(:)
        real(8), allocatable :: r_dirc(:,:)
        real(8) :: Freq, denR, EmR, psR, tcR, St
        real(8) :: elmax, elmin
        real(8) :: XYZ(3), XYZo(3), initXYZVel(3), XYZAmpl(3), XYZPhi(3), XYZd(3), UVW(3)
        real(8) :: AoA(3), AoAo(3), AoAAmpl(3), AoAPhi(3), AoAd(3), WWW1(3), WWW2(3), WWW3(3)
        real(8) :: TTT00(3,3), TTT0(3,3), TTTnxt(3,3)
        integer :: nND, nEL, nEQ, nMT
        integer :: isMotionGiven(6)
        integer, allocatable :: ele(:,:), jBC(:,:)
        real(8), allocatable :: xyzful00(:,:), mssful(:,:), prop(:,:), areaElem00(:), areaElem(:)
        real(8), allocatable :: lodful(:,:), repful(:,:), extful(:,:), grav(:,:), magful(:,:)
        real(8), allocatable :: xyzful0(:,:), xyzfulnxt(:,:), dspful(:,:), accful(:,:)
        real(8), allocatable :: xyzful(:,:), velful(:,:)
        real(8), allocatable :: triad_nn(:,:,:)
    contains
        procedure :: SetSolver => SetSolver_
        procedure :: SetMagnetic => SetMagnetic_
        procedure :: Allocate_solid => Allocate_solid_
        procedure :: Initialise => Initialise_
        procedure :: calculate_angle_material => calculate_angle_material_
        procedure :: write_solid => write_solid_
        procedure :: write_solid_temp => write_solid_temp_
        procedure :: read_solid_temp => read_solid_temp_
        procedure :: write_solid_params => write_solid_params_
        procedure :: write_solid_materials => write_solid_materials_
        procedure :: write_solid_info => write_solid_info_
        procedure :: write_solid_probes => write_solid_probes_
        procedure :: structure => structure_
    end type BeamSolver

contains

    subroutine SetSolver_(this, FEmeshName_, iBodyModel_, isMotionGiven_, denR_, EmR_, psR_, tcR_, St_, &
                          Freq_, initXYZVel_, XYZo_, XYZAmpl_, XYZPhi_, AoAo_, AoAAmpl_, AoAPhi_)
        implicit none
        class(BeamSolver), intent(inout) :: this
        character(len=40), intent(in) :: FEmeshName_
        integer, intent(in) :: iBodyModel_, isMotionGiven_(6)
        real(8), intent(in) :: denR_, EmR_, psR_, tcR_, St_
        real(8), intent(in) :: Freq_
        real(8), intent(in) :: initXYZVel_(3), XYZo_(3), XYZAmpl_(3), XYZPhi_(3)
        real(8), intent(in) :: AoAo_(3), AoAAmpl_(3), AoAPhi_(3)

        this%FEmeshName = FEmeshName_
        this%iBodyModel = iBodyModel_
        this%isMotionGiven(1:6) = isMotionGiven_(1:6)
        this%denR = denR_
        this%psR = psR_
        this%EmR = EmR_
        this%tcR = tcR_
        this%Freq = Freq_
        this%St = St_
        this%XYZo(1:3) = XYZo_(1:3)
        this%initXYZVel(1:3) = initXYZVel_(1:3)
        this%XYZAmpl(1:3) = XYZAmpl_(1:3)
        this%XYZPhi(1:3) = XYZPhi_(1:3)
        this%AoAo(1:3) = AoAo_(1:3)
        this%AoAAmpl(1:3) = AoAAmpl_(1:3)
        this%AoAPhi(1:3) = AoAPhi_(1:3)
    end subroutine SetSolver_

    subroutine SetMagnetic_(this, magR_, mag_dir_, b0_, bc_, bs_, freq_, phase_deg_)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8), intent(in) :: magR_, mag_dir_(3), b0_(3), bc_(3), bs_(3), freq_, phase_deg_
        this%magR = magR_
        this%mag_dir = mag_dir_
        this%mag_b0 = b0_
        this%mag_bc = bc_
        this%mag_bs = bs_
        this%mag_freq = freq_
        this%mag_phase_deg = phase_deg_
    end subroutine SetMagnetic_

    subroutine Set_SolidSolver_Params(dampK, dampM)
        implicit none
        real(8), intent(in), optional :: dampK, dampM
        m_dampK = 0.d0
        m_dampM = 0.d0
        if (present(dampK)) m_dampK = dampK
        if (present(dampM)) m_dampM = dampM
    end subroutine Set_SolidSolver_Params

    subroutine Allocate_solid_(this, nAsfac, nLchod)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8), intent(out) :: nAsfac, nLchod
        integer :: iND, i
        real(8) :: lentemp

        open(unit=m_idat, file=trim(adjustl(this%FEmeshName)))
        rewind(m_idat)
        read(m_idat,*)
        read(m_idat,*) this%nND, this%nEL, this%nMT
        read(m_idat,*)

        this%nEQ = this%nND * 6

        allocate(this%ele(this%nEL,5), this%xyzful00(this%nND,6), this%xyzful0(this%nND,6), &
                 this%mssful(this%nND,6), this%lodful(this%nND,6), this%extful(this%nND,6), &
                 this%repful(this%nND,6), this%magful(this%nND,6), this%jBC(this%nND,6))
        allocate(this%grav(this%nND,6), this%prop(this%nEL,10), this%areaElem00(this%nEL), this%areaElem(this%nEL))
        allocate(this%xyzful(this%nND,6), this%xyzfulnxt(this%nND,6), this%dspful(this%nND,6), &
                 this%velful(this%nND,6), this%accful(this%nND,6))
        allocate(this%triad_nn(3,3,this%nND))

        this%repful(:,:) = 0.d0
        this%extful(:,:) = 0.d0
        this%lodful(:,:) = 0.d0
        this%magful(:,:) = 0.d0

        allocate(this%r_Lspan(this%nND), this%r_Rspan(this%nND), this%r_Nspan(this%nEL), this%r_dirc(this%nND,3))

        call read_structural_datafile(this%r_Lspan(1:this%nND), this%r_Rspan(1:this%nND), &
                                      this%r_Nspan(1:this%nEL), this%r_dirc(1:this%nND,1:3), &
                                      this%jBC(1:this%nND,1:6), this%ele(1:this%nEL,1:5), &
                                      this%xyzful00(1:this%nND,1:6), this%prop(1:this%nEL,1:10), &
                                      this%nND, this%nEL, this%nEQ, this%nMT, m_idat)
        close(m_idat)

        call cptArea(this%areaElem00(1:this%nEL), this%nND, this%nEL, this%ele(1:this%nEL,1:5), this%xyzful00(1:this%nND,1:6))
        nAsfac = sum(this%areaElem00(1:this%nEL))
        this%elmax = maxval(this%areaElem00(1:this%nEL))
        this%elmin = minval(this%areaElem00(1:this%nEL))
        nLchod = maxval(this%xyzful00(:,1)) - minval(this%xyzful00(:,1))
        lentemp = maxval(this%xyzful00(:,2)) - minval(this%xyzful00(:,2))
        if (lentemp > nLchod) nLchod = lentemp

        do iND = 1, this%nND
            if (this%jBC(iND,1) == 1) this%jBC(iND,1:6) = this%isMotionGiven(1:6)
        enddo
        if (this%circular_section) then
            if (this%nND < 2 .or. this%nEL /= this%nND-1 .or. any(this%ele(:,4) /= 2)) &
                error stop 'Circular rod requires a Frame3D chain'
            do i = 1, this%nEL
                if (any(this%ele(i,1:2) /= [i,i+1])) error stop 'Number circular rod elements from the root to the tip'
            enddo
            if (any(this%jBC(1,:) /= 1) .or. any(this%jBC(2:,:) /= 0)) &
                error stop 'Circular rod requires six fixed root DOFs and free remaining nodes'
            nLchod = vector_length(this%xyzful00(this%nND,1:3) - this%xyzful00(1,1:3))
        endif
    end subroutine Allocate_solid_

    subroutine Initialise_(this, time, g)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8), intent(in) :: time, g(3)
        integer :: iND

        m_g = g
        this%TTT00(:,:) = 0.0d0
        this%TTT00(1,1) = 1.0d0
        this%TTT00(2,2) = 1.0d0
        this%TTT00(3,3) = 1.0d0

        this%XYZ(1:3) = this%XYZo(1:3) + this%XYZAmpl(1:3) * dcos(2.0d0 * m_pi * this%Freq * time + this%XYZPhi(1:3))
        this%AoA(1:3) = this%AoAo(1:3) + this%AoAAmpl(1:3) * dcos(2.0d0 * m_pi * this%Freq * time + this%AoAPhi(1:3))

        call AoAtoTTT(this%AoA(1:3), this%TTT0(1:3,1:3))
        call AoAtoTTT(this%AoA(1:3), this%TTTnxt(1:3,1:3))
        call get_angle_triad(this%TTT0(1:3,1:3), this%TTTnxt(1:3,1:3), this%AoAd(1), this%AoAd(2), this%AoAd(3))

        do iND = 1, this%nND
            this%xyzful0(iND,1:3) = matmul(this%TTT0(1:3,1:3), this%xyzful00(iND,1:3)) + this%XYZ(1:3)
            this%xyzful0(iND,4:6) = this%AoAd(1:3)
        enddo

        this%xyzful(1:this%nND,1:6) = this%xyzful0(1:this%nND,1:6)
        this%velful(1:this%nND,1:6) = 0.0d0

        this%UVW(1:3) = -2.0d0 * m_pi * this%Freq * this%XYZAmpl(1:3) * dsin(2.0d0 * m_pi * this%Freq * time + this%XYZPhi(1:3)) &
                        + this%initXYZVel(1:3)
        this%WWW1(1:3) = -2.0d0 * m_pi * this%Freq * this%AoAAmpl(1:3) * dsin(2.0d0 * m_pi * this%Freq * time + this%AoAPhi(1:3))
        this%WWW2(1:3) = [this%WWW1(1) * dcos(this%AoA(2)) + this%WWW1(3), &
                          this%WWW1(1) * dsin(this%AoA(2)) * dsin(this%AoA(3)) + this%WWW1(2) * dcos(this%AoA(3)), &
                          this%WWW1(1) * dsin(this%AoA(2)) * dcos(this%AoA(3)) - this%WWW1(2) * dsin(this%AoA(3))]
        this%WWW3(1:3) = matmul(this%TTT0(1:3,1:3), this%WWW2(1:3))

        do iND = 1, this%nND
            this%velful(iND,1:3) = [this%WWW3(2) * this%xyzful(iND,3) - this%WWW3(3) * this%xyzful(iND,2), &
                                    this%WWW3(3) * this%xyzful(iND,1) - this%WWW3(1) * this%xyzful(iND,3), &
                                    this%WWW3(1) * this%xyzful(iND,2) - this%WWW3(2) * this%xyzful(iND,1)] + this%UVW(1:3)
            this%velful(iND,4:6) = this%WWW3(1:3)
        enddo

        this%dspful(1:this%nND,1:6) = 0.0d0
        this%accful(1:this%nND,1:6) = 0.0d0

        if (this%circular_section) then
            call this%vfife%initialise(this%xyzful0, matmul(this%TTT0, this%r_dirc(1,:)), &
                2.d0 * sqrt(this%prop(1,3) / m_pi), this%prop(1,1), this%prop(1,2), this%prop(1,4), &
                this%triad_nn, this%mssful)
            this%extful = 0.d0
            this%magful = 0.d0
            call this%vfife%initialise_magnetic(this%mag, this%mag_stress, this%mag_dir, &
                this%mag_b0, this%mag_bc, this%mag_bs, this%mag_freq, this%mag_phase_rad)
            do iND = 1, this%nND
                this%grav(iND,:) = this%mssful(iND,:) * [g, 0.d0, 0.d0, 0.d0]
            enddo
        else
            this%triad_nn = 0.d0
            do iND = 1, this%nND
                this%mssful(iND,1:6) = 1.0d0 ! accCentM/velCentM/xyzCentM require nonzero mass
                this%grav(iND,1:6) = this%mssful(iND,1:6) * [m_g(1), m_g(2), m_g(3), 0.0d0, 0.0d0, 0.0d0]
            enddo
        endif
    end subroutine Initialise_

    subroutine calculate_angle_material_(this, Lref, Uref, denIn, uMax, uuuIn, nLthck)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8), intent(in) :: Lref, Uref, denIn, uuuIn(3)
        real(8), intent(inout) :: uMax
        real(8), intent(out) :: nLthck
        integer :: i, i1, j1, nt
        real(8) :: len, area, inertia

        this%St = Lref * this%Freq / Uref
        this%AoAo(1:3) = this%AoAo(1:3) / 180.0d0 * m_pi
        this%AoAAmpl(1:3) = this%AoAAmpl(1:3) / 180.0d0 * m_pi
        this%AoAPhi(1:3) = this%AoAPhi(1:3) / 180.0d0 * m_pi
        this%XYZPhi(1:3) = this%XYZPhi(1:3) / 180.0d0 * m_pi
        uMax = maxval([uMax, maxval(dabs(uuuIn(1:3))), 2.0d0 * m_pi * maxval(dabs(this%xyzAmpl(1:3))) * this%Freq, &
                2.0d0 * m_pi * maxval(dabs(this%AoAAmpl(1:3)) * [maxval(dabs(this%xyzful00(:,2))), &
                maxval(dabs(this%xyzful00(:,1))), maxval(dabs(this%xyzful00(:,3)))]) * this%Freq])

        if (this%circular_section) then
            if (min(this%denR, this%EmR, this%tcR, denIn, Uref, Lref) <= 0.d0 .or. &
                this%psR <= -1.d0 .or. this%psR >= 0.5d0 .or. m_dampM < 0.d0 .or. m_dampK < 0.d0 .or. &
                this%magR < 0.d0 .or. this%mag_freq < 0.d0) &
                error stop 'Circular rod requires positive material/reference scales, -1<nu<0.5, dampM/dampK/magR/mag_freq>=0'
            nLthck = this%tcR * Lref
            area = m_pi * nLthck**2 / 4.d0
            inertia = m_pi * nLthck**4 / 64.d0
            this%prop(:,1) = this%EmR * denIn * Uref**2
            this%prop(:,2) = this%prop(:,1) / (2.d0 * (1.d0 + this%psR))
            this%prop(:,3) = area
            this%prop(:,4) = this%denR * denIn
            this%prop(:,5) = 0.d0
            this%prop(:,6) = 2.d0 * inertia
            this%prop(:,7:8) = inertia
            this%mag_stress = this%magR * denIn * Uref**2
            this%mag_phase_rad = this%mag_phase_deg / 180.0d0 * m_pi
            return
        endif

        ! Rigid non-circular bodies: populate direct material ratios for reporting
        nLthck = 0.d0
        do i = 1, this%nEL
            i1 = this%ele(i,1)
            j1 = this%ele(i,2)
            nt = this%ele(i,4)
            len = 0.5d0 * (this%r_Rspan(i1) + this%r_Rspan(j1) + this%r_Lspan(i1) + this%r_Lspan(j1))
            this%prop(i,1) = (this%EmR * len) * denIn * Uref**2
            this%prop(i,2) = this%prop(i,1) / (2.0d0 * (1.0d0 + this%psR))
            nLthck = (this%tcR * len) * Lref
            this%prop(i,3) = nLthck
            this%prop(i,4) = (this%denR * len) * Lref * denIn / this%prop(i,3)
            if (nt == 2) then
                this%prop(i,7) = this%prop(i,3)**3 / 12.0d0
                this%prop(i,8) = this%prop(i,3)**3 / 12.0d0
            elseif (nt == 3) then
                this%prop(i,6) = this%prop(i,3)**3 / 12.0d0
            endif
        enddo
    end subroutine calculate_angle_material_

    subroutine write_solid_(this, Lref, Uref, Aref, Fref, iFish, idfile)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8) :: Lref, Uref, Aref, Fref
        integer :: i, iFish, ElmType, idfile
        integer, parameter :: nameLen = 10, numVar = 15
        character(len=nameLen) :: idstr

        write(idstr, '(I3.3)') iFish
        write(idfile, '(A,A,A)') ' ZONE T = "fish', trim(idstr), '"'
        write(idfile, '(A)') ' STRANDID=0, SOLUTIONTIME=0'
        write(idfile, '(A,I8,A,I8,A)', advance='no') ' Nodes=', this%nND, ', Elements=', this%nEL, ', ZONETYPE='
        ElmType = this%ele(1,4)
        if (ElmType == 2) then
            write(idfile, '(A)') 'FELINESEG'
        elseif (ElmType == 3) then
            write(idfile, '(A)') 'FETRIANGLE'
        endif
        write(idfile, '(A)') ' DATAPACKING=POINT'
        write(idfile, '(A)', advance='no') ' DT=('
        do i = 1, numVar - 1
            write(idfile, '(A)', advance='no') 'SINGLE '
        enddo
        write(idfile, '(A)') 'SINGLE )'
        do i = 1, this%nND
            write(idfile, '(10E28.18 )') real(this%xyzful(i,1:3) / Lref), real(this%velful(i,1:3) / Uref), &
                real(this%accful(i,1:3) / Aref), real(this%extful(i,1:3) / Fref), real(this%repful(i,1:3) / Fref)
        enddo
        if (ElmType == 2) then
            do i = 1, this%nEL
                write(idfile, *) this%ele(i,1), this%ele(i,2)
            enddo
        elseif (ElmType == 3) then
            do i = 1, this%nEL
                write(idfile, *) this%ele(i,1), this%ele(i,2), this%ele(i,3)
            enddo
        endif
    end subroutine write_solid_

    subroutine write_solid_temp_(this, fid)
        implicit none
        class(BeamSolver), intent(inout) :: this
        integer, intent(in) :: fid
        if (this%circular_section) write(fid) 'CIRCULAR-VFIFE-1', this%iBodyModel, this%nND
        write(fid) this%xyzful0, this%xyzful, this%dspful, this%velful, this%accful, this%extful, this%mssful, this%grav
        write(fid) this%triad_nn
    end subroutine write_solid_temp_

    subroutine read_solid_temp_(this, fid)
        implicit none
        class(BeamSolver), intent(inout) :: this
        integer, intent(in) :: fid
        character(len=16) :: signature
        integer :: model, nodes, ios, i
        if (this%circular_section) then
            read(fid, iostat=ios) signature, model, nodes
            if (ios /= 0) error stop 'Cannot read the circular rod checkpoint header'
            if (signature /= 'CIRCULAR-VFIFE-1' .or. model /= this%iBodyModel .or. nodes /= this%nND) &
                error stop 'Circular rod checkpoint requires the same model and node count'
        endif
        read(fid) this%xyzful0, this%xyzful, this%dspful, this%velful, this%accful, this%extful, this%mssful, this%grav
        read(fid) this%triad_nn
        if (this%circular_section) then
            do i = 1, this%nND
                call orthonormalise_frame(this%triad_nn(:,:,i))
            enddo
        endif
    end subroutine read_solid_temp_

    subroutine write_solid_params_(this, fid)
        implicit none
        class(BeamSolver), intent(inout) :: this
        integer, intent(in) :: fid
        write(fid, '(A,2F20.10)') 'EmR, tcR    =', this%EmR, this%tcR
        write(fid, '(3(A,1x,I8,2x))') 'nND =', this%nND, 'nEL =', this%nEL, 'nEQ  =', this%nEQ
        write(fid, '(A,1x,I8)') 'nMT =', this%nMT
    end subroutine write_solid_params_

    subroutine write_solid_materials_(this, fid)
        implicit none
        class(BeamSolver), intent(inout) :: this
        character(len=4) :: IDstr
        integer, intent(in) :: fid
        integer :: iMT
        do iMT = 1, this%nMT
            write(IDstr, '(I4.4)') iMT
            write(fid, '(A,A,A)') '------------------------------- iMT = ', IDstr, ' ------------------------------'
            write(fid, '(A,E20.10)') 'E    =', this%prop(iMT,1)
            write(fid, '(A,E20.10)') 'G    =', this%prop(iMT,2)
            if (this%circular_section) then
                write(fid, '(A,E20.10)') 'A    =', this%prop(iMT,3)
            else
                write(fid, '(A,E20.10)') 'h    =', this%prop(iMT,3)
            endif
            write(fid, '(A,E20.10)') 'rho  =', this%prop(iMT,4)
            write(fid, '(A,E20.10)') 'gamma=', this%prop(iMT,5)
            write(fid, '(A,E20.10)') 'Ip   =', this%prop(iMT,6)
            write(fid, '(A,E20.10)') 'alpha=', this%prop(iMT,7)
            write(fid, '(A,E20.10)') 'beta =', this%prop(iMT,8)
        enddo
    end subroutine write_solid_materials_

    subroutine write_solid_info_(this, groupNum, XYZo, Lref, Uref, Aref, Fref, Pref, Eref)
        implicit none
        class(BeamSolver), intent(inout) :: this
        real(8), intent(in) :: XYZo(3), Lref, Uref, Aref, Fref, Pref, Eref
        character(len=3), intent(in) :: groupNum
        integer :: idfile = 100
        real(8) :: Ptot, Pax, Pay, Paz
        real(8) :: Etot, Ev, Ep, Es, Eb, internal(this%nND,6), vfife_energy(2), omega_local(3)
        integer :: i

        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_firstNode.dat', position='append')
        write(idfile, '(12E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, &
            (this%xyzful(1,1:3) - XYZo(1:3))/Lref, this%velful(1,1:3)/Uref, this%accful(1,1:3)/Aref
        close(idfile)
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_lastNode.dat', position='append')
        write(idfile, '(12E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, &
            (this%xyzful(this%nND,1:3) - XYZo(1:3))/Lref, this%velful(this%nND,1:3)/Uref, this%accful(this%nND,1:3)/Aref
        close(idfile)
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_centerNode.dat', position='append')
        write(idfile, '(12E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, &
            (this%xyzful((this%nND+1)/2,1:3) - XYZo(1:3))/Lref, this%velful((this%nND+1)/2,1:3)/Uref, &
            this%accful((this%nND+1)/2,1:3)/Aref
        close(idfile)
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_nodeAverage.dat', position='append')
        write(idfile, '(12E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, &
            (sum(this%xyzful(1:this%nND,1:3) * this%mssful(1:this%nND,1:3), 1) / sum(this%mssful(1:this%nND,1:3), 1) - XYZo(1:3))/Lref, &
            sum(this%velful(1:this%nND,1:3) * this%mssful(1:this%nND,1:3), 1) / sum(this%mssful(1:this%nND,1:3), 1)/Uref, &
            sum(this%accful(1:this%nND,1:3) * this%mssful(1:this%nND,1:3), 1) / sum(this%mssful(1:this%nND,1:3), 1)/Aref
        close(idfile)
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_forces.dat', position='append')
        write(idfile, '(6E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, sum(this%extful(1:this%nND,1:3), 1)/Fref
        close(idfile)

        Pax = sum(this%extful(1:this%nND,1) * this%velful(1:this%nND,1)) / Pref
        Pay = sum(this%extful(1:this%nND,2) * this%velful(1:this%nND,2)) / Pref
        Paz = sum(this%extful(1:this%nND,3) * this%velful(1:this%nND,3)) / Pref
        if (this%circular_section) then
            Pax = Pax + sum(this%extful(:,4) * this%velful(:,4)) / Pref
            Pay = Pay + sum(this%extful(:,5) * this%velful(:,5)) / Pref
            Paz = Paz + sum(this%extful(:,6) * this%velful(:,6)) / Pref
        endif
        Ptot = Pax + Pay + Paz
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_power.dat', position='append')
        write(idfile, '(7E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, Ptot, Pax, Pay, Paz
        close(idfile)

        if (this%circular_section) then
            call this%vfife%internal_loads(this%xyzful, this%triad_nn, internal, vfife_energy)
            Es = vfife_energy(1) / Eref
            Eb = vfife_energy(2) / Eref
            Ev = 0.5d0 * sum(this%mssful(:,1:3) * this%velful(:,1:3)**2)
            do i = 1, this%nND
                omega_local = matmul(transpose(this%triad_nn(:,:,i)), this%velful(i,4:6))
                Ev = Ev + 0.5d0 * sum(this%mssful(i,4:6) * omega_local**2)
            enddo
            Ev = Ev / Eref
        else
            Es = 0.d0
            Eb = 0.d0
            Ev = 0.5d0 * sum(this%mssful(1:this%nND,1:6) * this%velful(1:this%nND,1:6)**2) / Eref
        endif
        Ep = Es + Eb
        Etot = Ev + Ep
        open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_energy.dat', position='append')
        write(idfile, '(8E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, Etot, Ev, Ep, Es, Eb
        close(idfile)
    end subroutine write_solid_info_

    subroutine write_solid_probes_(this, groupNum, XYZo, solidProbingNum, solidProbingNode, Lref, Uref, Aref)
        implicit none
        class(BeamSolver), intent(inout) :: this
        integer, intent(in) :: solidProbingNum, solidProbingNode(solidProbingNum)
        real(8), intent(in) :: XYZo(3), Lref, Uref, Aref
        character(len=3), intent(in) :: groupNum
        character(len=3) :: probeNum
        integer :: i, idfile = 100
        do i = 1, solidProbingNum
            write(probeNum, '(I3.3)') i
            open(idfile, file='./DatInfo/Group'//trim(groupNum)//'_solidProbes_'//trim(probeNum)//'.dat', position='append')
            write(idfile, '(12E20.10)') XYZo(1)/Lref, XYZo(2)/Lref, XYZo(3)/Lref, &
                (this%xyzful(solidProbingNode(i),1:3) - XYZo(1:3))/Lref, &
                this%velful(solidProbingNode(i),1:3)/Uref, &
                this%accful(solidProbingNode(i),1:3)/Aref
            close(idfile)
        enddo
    end subroutine write_solid_probes_

    subroutine structure_(this, iFish, time, isubstep, deltat, subdeltat)
        implicit none
        class(BeamSolver), intent(inout) :: this
        integer :: iFish, iND, isubstep
        real(8) :: deltat, subdeltat, time, t_start

        if (this%circular_section) then
            if (this%iBodyModel == BodyModelVFIFE) then
                t_start = time - deltat + dble(isubstep - 1) * subdeltat
                this%lodful = this%extful + this%grav + this%repful
                call this%vfife%advance(subdeltat, m_dampM, this%lodful, this%mssful, &
                    this%xyzful, this%triad_nn, this%velful, this%accful, m_dampK, this%substep_imp, &
                    this%mag, t_start, this%magful)
                do iND = 2, this%nND
                    this%xyzful(iND,4:6) = rotation_vector(matmul(this%triad_nn(:,:,iND), transpose(this%triad_nn(:,:,1))))
                enddo
                this%dspful = this%xyzful - this%xyzful0
            endif
            return
        endif

        if (this%iBodyModel == 1) then ! rigid body prescribed motion
            this%XYZ(1:3) = this%XYZo(1:3) + this%XYZAmpl(1:3) * dcos(2.0d0 * m_pi * this%Freq * &
                (time - deltat + isubstep * subdeltat) + this%XYZPhi(1:3)) + &
                this%initXYZVel(1:3) * (time - deltat + isubstep * subdeltat)
            this%AoA(1:3) = this%AoAo(1:3) + this%AoAAmpl(1:3) * dcos(2.0d0 * m_pi * this%Freq * &
                (time - deltat + isubstep * subdeltat) + this%AoAPhi(1:3))
            call AoAtoTTT(this%AoA(1:3), this%TTTnxt(1:3,1:3))
            call get_angle_triad(this%TTT0(1:3,1:3), this%TTTnxt(1:3,1:3), this%AoAd(1), this%AoAd(2), this%AoAd(3))
            do iND = 1, this%nND
                this%xyzfulnxt(iND,1:3) = matmul(this%TTTnxt(1:3,1:3), this%xyzful00(iND,1:3)) + this%XYZ(1:3)
                this%xyzfulnxt(iND,4:6) = this%AoAd(1:3)
            enddo
            this%xyzful(1:this%nND,1:6) = this%xyzfulnxt(1:this%nND,1:6)
            this%UVW(1:3) = -2.0d0 * m_pi * this%Freq * this%XYZAmpl(1:3) * dsin(2.0d0 * m_pi * this%Freq * &
                (time - deltat + isubstep * subdeltat) + this%XYZPhi(1:3)) + this%initXYZVel(1:3)
            this%WWW1(1:3) = -2.0d0 * m_pi * this%Freq * this%AoAAmpl(1:3) * dsin(2.0d0 * m_pi * this%Freq * &
                (time - deltat + isubstep * subdeltat) + this%AoAPhi(1:3))
            this%WWW2(1:3) = [this%WWW1(1) * dcos(this%AoA(2)) + this%WWW1(3), &
                              this%WWW1(1) * dsin(this%AoA(2)) * dsin(this%AoA(3)) + this%WWW1(2) * dcos(this%AoA(3)), &
                              this%WWW1(1) * dsin(this%AoA(2)) * dcos(this%AoA(3)) - this%WWW1(2) * dsin(this%AoA(3))]
            this%WWW3(1:3) = matmul(this%TTTnxt(1:3,1:3), this%WWW2(1:3))
            do iND = 1, this%nND
                this%velful(iND,1:3) = [this%WWW3(2) * this%xyzful(iND,3) - this%WWW3(3) * this%xyzful(iND,2), &
                                        this%WWW3(3) * this%xyzful(iND,1) - this%WWW3(1) * this%xyzful(iND,3), &
                                        this%WWW3(1) * this%xyzful(iND,2) - this%WWW3(2) * this%xyzful(iND,1)] + this%UVW(1:3)
                this%velful(iND,4:6) = this%WWW3(1:3)
            enddo
        elseif (this%iBodyModel == 2) then
            error stop 'Legacy FEM model (2) has been removed; use VFIFE (3) or rigid body (1)'
        else
            write(*,*) 'Undefined body model for body ', iFish, ': ', this%iBodyModel
            error stop 'Undefined body model'
        endif
    end subroutine structure_

    subroutine read_structural_datafile(r_Lspan, r_Rspan, r_Nspan, r_dirc, jBC, ele, &
                                        xyzful00, prop, nND, nEL, nEQ, nMT, idat)
        implicit none
        integer :: nND, nEL, nEQ, nMT, idat
        integer :: ele(nEL,5), jBC(nND,6), r_Nspan(nEL)
        real(8) :: xyzful00(nND,6), prop(nEL,10), tmpprop(nMT,10), r_Lspan(nND), r_Rspan(nND), r_dirc(nND,3)
        integer :: i, j, nbc, node, nmp
        character(len=50) :: endin

        ! Read nodes
        read(idat,*) nND
        do i = 1, nND
            read(idat,*) node, xyzful00(node,1), xyzful00(node,2), xyzful00(node,3), &
                r_Lspan(node), r_Rspan(node), r_dirc(node,1), r_dirc(node,2), r_dirc(node,3)
        enddo
        read(idat, '(1a50)') endin

        ! Read elements
        read(idat,*) nEL
        do i = 1, nEL
            read(idat,*) j, ele(j,1:5), r_Nspan(j)
        enddo
        read(idat, '(1a50)') endin

        ! Read boundary conditions (0 = free)
        jBC(1:nND,1:6) = 0
        read(idat,*) nbc
        do i = 1, nbc
            read(idat,*) node, jBC(node,1), jBC(node,2), jBC(node,3), jBC(node,4), jBC(node,5), jBC(node,6)
        enddo
        read(idat, '(1a50)') endin

        ! Read material properties (overwritten by direct ratios for circular rods)
        read(idat,*) nMT
        do i = 1, nMT
            read(idat,*) nmp, tmpprop(nmp,1:8)
        enddo
        do i = 1, nEL
            do j = 1, nMT
                if (ele(i,5) == j) prop(i,1:8) = tmpprop(j,1:8)
            enddo
        enddo
        read(idat, '(1a50)') endin

        nEQ = nND * 6
    end subroutine read_structural_datafile

    subroutine get_angle_triad(triad_n1, triad_n2, tx, ty, tz)
        implicit none
        real(8) :: triad_n1(3,3), triad_n2(3,3)
        real(8) :: rr(3,3)
        real(8) :: tx, ty, tz, dtx, dty, dtz, c1, tt, sint
        integer :: i, j, k

        do i = 1, 3
            do j = 1, 3
                rr(i,j) = 0.0d0
                do k = 1, 3
                    rr(i,j) = rr(i,j) + triad_n2(i,k) * triad_n1(j,k)
                enddo
            enddo
        enddo

        dtx = (rr(3,2) - rr(2,3)) / 2.0d0
        dty = (rr(1,3) - rr(3,1)) / 2.0d0
        dtz = (rr(2,1) - rr(1,2)) / 2.0d0

        sint = dsqrt(dtx*dtx + dty*dty + dtz*dtz)
        if (sint > 1.0d0) sint = 1.0d0
        tt = dasin(sint)
        if (sint < 1.0d-6) then
            c1 = 1.0d0
        else
            c1 = tt / sint
        endif

        tx = c1 * dtx
        ty = c1 * dty
        tz = c1 * dtz
    end subroutine get_angle_triad

    subroutine cptArea(areaElem, nND, nEL, ele, xyzful)
        implicit none
        integer :: nND, nEL, ele(nEL,5)
        real(8) :: areaElem(nEL), xyzful(nND,6)
        integer :: i, j, k, nt, iEL
        real(8) :: x1, x2, x3, y1, y2, y3, z1, z2, z3, ax, ay, az
        do iEL = 1, nEL
            i = ele(iEL,1)
            j = ele(iEL,2)
            k = ele(iEL,3)
            nt = ele(iEL,4)
            x1 = xyzful(i,1); x2 = xyzful(j,1); x3 = xyzful(k,1)
            y1 = xyzful(i,2); y2 = xyzful(j,2); y3 = xyzful(k,2)
            z1 = xyzful(i,3); z2 = xyzful(j,3); z3 = xyzful(k,3)
            if (nt == 2) then
                ax = x2 - x1; ay = y2 - y1; az = z2 - z1
                areaElem(iEL) = dsqrt(ax*ax + ay*ay + az*az)
            elseif (nt == 3) then
                ax = (z1 - z2) * (y3 - y2) + (y2 - y1) * (z3 - z2)
                ay = (x1 - x2) * (z3 - z2) + (z2 - z1) * (x3 - x2)
                az = (y1 - y2) * (x3 - x2) + (x2 - x1) * (y3 - y2)
                areaElem(iEL) = dsqrt(ax*ax + ay*ay + az*az) * 0.5d0
            endif
        enddo
    end subroutine cptArea

    subroutine AoAtoTTT(AoA, TTT)
        implicit none
        real(8), parameter :: pi = 3.141592653589793d0, eps = 1.0d-5
        real(8) :: AoA(3), TTT(3,3), rrx(3,3), rry(3,3), rrz(3,3), vcos, vsin

        TTT(:,:) = 0.0d0
        TTT(1,1) = 1.0d0; TTT(2,2) = 1.0d0; TTT(3,3) = 1.0d0

        vcos = dcos(AoA(1)); vsin = dsin(AoA(1))
        if (dabs(AoA(1)) < eps) then; vcos = 1.0d0; vsin = 0.0d0; endif
        if (dabs(AoA(1) - 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = 1.0d0; endif
        if (dabs(AoA(1) + 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = -1.0d0; endif
        rrx = reshape([1.0d0, 0.0d0, 0.0d0, 0.0d0, vcos, vsin, 0.0d0, -vsin, vcos], [3,3])

        vcos = dcos(AoA(2)); vsin = dsin(AoA(2))
        if (dabs(AoA(2)) < eps) then; vcos = 1.0d0; vsin = 0.0d0; endif
        if (dabs(AoA(2) - 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = 1.0d0; endif
        if (dabs(AoA(2) + 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = -1.0d0; endif
        rry = reshape([vcos, 0.0d0, -vsin, 0.0d0, 1.0d0, 0.0d0, vsin, 0.0d0, vcos], [3,3])

        vcos = dcos(AoA(3)); vsin = dsin(AoA(3))
        if (dabs(AoA(3)) < eps) then; vcos = 1.0d0; vsin = 0.0d0; endif
        if (dabs(AoA(3) - 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = 1.0d0; endif
        if (dabs(AoA(3) + 0.5d0*pi) < eps) then; vcos = 0.0d0; vsin = -1.0d0; endif
        rrz = reshape([vcos, vsin, 0.0d0, -vsin, vcos, 0.0d0, 0.0d0, 0.0d0, 1.0d0], [3,3])

        TTT = matmul(rrz, TTT)
        TTT = matmul(rry, TTT)
        TTT = matmul(rrx, TTT)
    end subroutine AoAtoTTT

end module SolidSolver
