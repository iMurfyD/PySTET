! Python-binding wrapper for STET, built as a separate Python extension
! (pystet) via f2py -- see PYTHON_BINDING_PLAN.md for the full design
! rationale, the toolchain investigation that shaped every choice below,
! and the build recipe (Makefile.pystet + build_python.sh).
!
! This factors the MPI-init/planet-setup logic that main_stet.f90 does
! inline (as a `program`, not reusable as a library entry point) into a
! module f2py can wrap directly: a Fortran module named `stet` with public
! subroutines compiles to Python as pystet.stet.<name>(...).
!
! NAMING NOTE: the public run subroutine is named `run`, not `stet_run`.
! A module procedure cannot share the name of an external subroutine it
! calls -- gfortran rejects it outright ("cannot be called recursively, as
! it is not RECURSIVE") rather than silently recursing. The alternative
! fix (f2py's `fortranname` directive, which would let it keep the exact
! name `stet_run`) was tested and found not to work for module-contained
! procedures in this numpy/f2py version -- see PYTHON_BINDING_PLAN.md's
! "Naming decision" section. So: pystet.stet.run(...), not
! pystet.stet.stet_run(...).
module stet
  implicit none
  private
  public :: init, run

  ! Guards against calling init() more than once per process. The
  ! allocate(...) calls inside stet_init/set_grid_dimensions_default are
  ! all `if (.not. allocated(...))`-guarded for the original single-shot
  ! CLI use case, so a second init() call would silently reuse the first
  ! call's grid/arrays rather than actually reinitializing -- this turns
  ! that into a loud, immediate stop instead of a silent correctness bug.
  logical, save :: IsInitialized = .false.

contains

  !============================================================================
  subroutine init(Coord_ID, Ap_I, F107, F107A, Time, NamePlanet, &
       DoIncludePotentialIn, EparPeakIn_I, EparAltIn_I, EparWidthIn_I, &
       nEnergyIn, EnergyMaxIn, DeltaEIn, TypeGridEIn)
    use ModSeMpi,        only: iComm, iProc, nProc
    use ModSeGrid,       only: DoIncludePotential, iLineGlobal_I
    use ModSeBackground, only: ZEP
    use CON_planet,      only: init_planet_const, set_planet_defaults, &
         is_planet_init
    use ModUtilities,    only: CON_stop, upper_case
    use ModMpi
    implicit none

    ! Coord_ID: (nLineIn, 2) array of [latitude, longitude] in degrees per
    ! field line. nLineIn is inferred from shape(Coord_ID,1) below -- not a
    ! separate argument -- matching the requested Python call shape
    ! (coord_id.shape = (1, 2) in the example).
    real, intent(in) :: Coord_ID(:,:)
    real, intent(in) :: Ap_I(7)
    real, intent(in) :: F107, F107A, Time

    ! Required, not optional: per PYTHON_BINDING_PLAN.md's smoke-test
    ! findings, without this !f2py directive an omitted NamePlanet arrives
    ! as an empty string rather than truly absent, so present(NamePlanet)
    ! alone can't be trusted to recover the 'EARTH' default. (The
    ! directive's default value itself also arrives lowercased at runtime
    ! -- 'earth', not 'EARTH' -- which is why the comparison below
    ! upper-cases before comparing rather than comparing the raw string.)
    character(len=*), intent(in), optional :: NamePlanet
    !f2py character(len=20) :: nameplanet = "EARTH"

    logical, intent(in), optional :: DoIncludePotentialIn

    ! Optional parameterized field-aligned potential structure (one value
    ! per line); see stet_init.f90 for the Gaussian E|| profile this
    ! defines. Ignored unless DoIncludePotentialIn is true. Explicit shape
    ! (tied to Coord_ID's line count), not assumed-shape (:): f2py needs a
    ! known length to synthesize the default array when the caller omits
    ! these, the same way it needs NamePlanet's directive above.
    real, intent(in), optional :: EparPeakIn_I(size(Coord_ID,1))  ! [V/m]
    real, intent(in), optional :: EparAltIn_I(size(Coord_ID,1))   ! [cm]
    real, intent(in), optional :: EparWidthIn_I(size(Coord_ID,1)) ! [cm]
    !f2py real, intent(in), optional :: eparpeakin_i(size(coord_id,1)) = 0.0
    !f2py real, intent(in), optional :: eparaltin_i(size(coord_id,1)) = 0.0
    !f2py real, intent(in), optional :: eparwidthin_i(size(coord_id,1)) = 0.0

    ! Energy-grid overrides, forwarded to stet_init/
    ! set_grid_dimensions_default. See calc_energy_grid (ModGrid.f90) for
    ! how TypeGridE/nEnergy/EnergyMax/DeltaE combine to build the actual
    ! per-bin energy grid. All four are declared as REQUIRED (not
    ! `optional`) Fortran arguments, with their Python-visible defaults
    ! supplied purely by the !f2py directives below, matching the original
    ! hardcoded grid (2-300 eV in 1 eV steps) byte-for-byte when the Python
    ! caller omits them.
    !
    ! PYSTET CHANGE: `optional` + `present()` was tried first here (mirroring
    ! DoIncludePotentialIn above) and found unsafe: f2py has no trouble
    ! treating a plain scalar `optional` dummy without a directive as
    ! omittable from *Python*, but at the Fortran call it still marks the
    ! argument present()=.true. and leaves its value as whatever
    ! uninitialized memory the wrapper's stack frame happened to hold --
    ! confirmed with a temporary debug print, which showed
    ! present(nEnergyIn)=.true. on a call that never passed n_energy from
    ! Python. DoIncludePotentialIn never exposed this because
    ! src/pystet/__init__.py always passes doincludepotentialin explicitly
    ! (never omits it), so its "absent" path was never actually exercised
    ! via f2py. The resulting garbage nEnergy fed allocate() in
    ! set_grid_dimensions_default and corrupted the heap (STATUS_HEAP_
    ! CORRUPTION on every call, even ones with no new arguments at all).
    ! Required args + !f2py defaults sidestep this: f2py always supplies a
    ! concrete value (either the caller's or the directive's), so nothing
    ! downstream ever has to distinguish "present but garbage" from
    ! "present with the real default".
    integer, intent(in) :: nEnergyIn
    real,    intent(in) :: EnergyMaxIn
    real,    intent(in) :: DeltaEIn
    !f2py integer, intent(in) :: nenergyin = 299
    !f2py real,    intent(in) :: energymaxin = 300.5
    !f2py real,    intent(in) :: deltaein = 1.0

    ! TypeGridEIn is character(len=*), so (like NamePlanet above) its !f2py
    ! default directive arrives lowercased ('constde') when the caller
    ! omits it, which would silently fail calc_energy_grid's exact-case
    ! `select case(TypeGridE)`. Mapped to the correctly-cased canonical
    ! string case-insensitively below, the same way NamePlanet is handled.
    character(len=*), intent(in) :: TypeGridEIn
    !f2py character(len=20) :: typegridein = "ConstDE"

    character(len=20) :: NamePlanetLocal, NamePlanetUpper, TypeGridEUpper
    character(len=10) :: TypeGridELocal
    logical :: IsPlanetSet, IsMpiInit
    integer :: nLineIn, iError, i
    !--------------------------------------------------------------------
    if (IsInitialized) then
       call CON_stop('pystet.stet.init: already initialized in this '// &
            'process; call it exactly once')
    end if

    nLineIn = size(Coord_ID, 1)

    ! See calc_energy_grid's TypeGridE select-case (ModGrid.f90) for the
    ! valid (exact-case) values being mapped to here.
    TypeGridEUpper = TypeGridEIn
    call upper_case(TypeGridEUpper)
    select case(TypeGridEUpper)
    case('CONSTDE');    TypeGridELocal = 'ConstDE'
    case('CONSTLOGDE'); TypeGridELocal = 'ConstLogDE'
    case('STAGGERED');  TypeGridELocal = 'Staggered'
    case('GEOMETRIC');  TypeGridELocal = 'Geometric'
    case default
       call CON_stop('pystet.stet.init: type_grid_e must be one of '// &
            'ConstDE, ConstLogDE, Staggered, Geometric')
    end select

    NamePlanetLocal = 'EARTH'
    if (present(NamePlanet)) NamePlanetLocal = NamePlanet

    DoIncludePotential = .false.
    if (present(DoIncludePotentialIn)) &
         DoIncludePotential = DoIncludePotentialIn

    !\
    ! Initiallize MPI (same calls as main_stet.f90, guarded so a second
    ! import of this extension in the same process doesn't re-call
    ! MPI_INIT on an already-initialized MPI runtime).
    !/
    call MPI_Initialized(IsMpiInit, iError)
    if (.not. IsMpiInit) call MPI_INIT(iError)
    iComm = MPI_COMM_WORLD
    call MPI_COMM_RANK(iComm, iProc, iError)
    call MPI_COMM_SIZE(iComm, nProc, iError)

    !\
    ! Initialize the planetary constant library (same logic as
    ! main_stet.f90's NamePlanet=='EARTH' special case, which leaves the
    ! planet re-initializable afterward -- see set_planet_defaults).
    ! Compared case-insensitively: the !f2py directive's default value
    ! arrives lowercased ('earth'), but explicitly-passed values keep
    ! whatever case the caller used, so a raw '==' compare would wrongly
    ! skip set_planet_defaults for exactly the default (most common) case.
    !/
    call init_planet_const
    NamePlanetUpper = NamePlanetLocal
    call upper_case(NamePlanetUpper)
    if (NamePlanetUpper == 'EARTH') then
       call set_planet_defaults
       IsPlanetSet = .true.
    else
       IsPlanetSet = is_planet_init(NamePlanetLocal)
    end if
    if (.not. IsPlanetSet) call CON_stop('Planet not set. Stopping STET')

    ZEP = 2

    !\
    ! Initialize the stet code
    !/
    call stet_init(nLineIn, Coord_ID, Ap_I, F107, F107A, Time, &
         EparPeakIn_I, EparAltIn_I, EparWidthIn_I, &
         nEnergyIn, EnergyMaxIn, DeltaEIn, TypeGridELocal)

    do i = 1, nLineIn
       if (iLineGlobal_I(i) <= 0 .or. iLineGlobal_I(i) > 9999) then
          iLineGlobal_I(i) = i
       end if
    end do

    IsInitialized = .true.
  end subroutine init

  !============================================================================
  ! See the NAMING NOTE at the top of this module for why this is `run`,
  ! not `stet_run`.
  subroutine run(iLine, IsOpen, DoCouplePWOM)
    use ModSeGrid,    only: nLine
    use ModUtilities, only: CON_stop
    implicit none
    integer, intent(in) :: iLine
    logical, intent(in) :: IsOpen, DoCouplePWOM
    !--------------------------------------------------------------------
    if (.not. IsInitialized) &
         call CON_stop('pystet.stet.run: call init() first')
    if (iLine < 1 .or. iLine > nLine) &
         call CON_stop('pystet.stet.run: iLine out of range')

    call stet_run(iLine, IsOpen, DoCouplePWOM)   ! the real top-level routine
                                                  ! -- no collision: this
                                                  ! module's own procedure is
                                                  ! named "run", not
                                                  ! "stet_run"
  end subroutine run

end module stet
