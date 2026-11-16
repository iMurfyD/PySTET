! Initializes the stet code, 

subroutine stet_init(nLineIn,Coord_ID,Ap_I,F107,F107A, TimeIn, &
     EparPeakIn_I, EparAltIn_I, EparWidthIn_I)
  use ModSeGrid, only:update_grid,nLine,Efield_IC,DoIncludePotential,IsVerbose,&
       FieldLineGrid_IC,nIono,nPoint
  use ModSeBackground,only: allocate_background_arrays,mLat_I,mLon_I, &
       set_footpoint_locations,fill_thermal_plasma_empirical,plot_background,&
       plot_ephoto_prod,DoAlignDipoleRot,get_neutrals_and_pe_spectrum
  use ModNumConst,    ONLY: cDegToRad
  use ModSeState,     ONLY: Time,allocate_state_arrays
  implicit none

  integer, intent(in):: nLineIn ! number of lines to be worked on
  real, intent(in) :: Coord_ID(nLineIn,2) ! Lat and Lon in degrees for each line

  !Thermospheric inputs
  real, intent(in) :: Ap_I(7),F107,F107A

  !Time input
  real, intent(in) :: TimeIn

  ! Optional parameterized field-aligned potential structure: a Gaussian
  ! E|| profile centered EparAltIn_I above the top of the ionosphere, with
  ! peak magnitude EparPeakIn_I [V/m] and 1-sigma width EparWidthIn_I [cm].
  ! Only used when DoIncludePotential is true; otherwise Efield_IC stays
  ! zero as before. See calc_potential (ModGrid.f90) for how this maps to
  ! the DeltaPot_IC potential-energy profile used by the transport solver.
  real, intent(in), optional :: EparPeakIn_I(nLineIn)
  real, intent(in), optional :: EparAltIn_I(nLineIn)
  real, intent(in), optional :: EparWidthIn_I(nLineIn)

  integer,parameter :: Lat_=1 ,Lon_=2 !named parameters for Coord_ID

  integer :: iLine !loop variable for line
  real    :: SIono, EparWidth
  integer :: iAlt
  !-----------------------------------------------------------------------------
  
  ! Set nLine to nLineIn
  nLine=nLineIn
  
  ! Set the Time to TimeIn
  Time=TimeIn
  
  !\
  ! Set up the grid
  !/
  if(IsVerbose) write(*,*) 'setting grid dimensions'
  call set_grid_dimensions_default
  
  do iLine=1,nLine
     call update_grid(iLine,Coord_ID(iLine,:),DoOnlySpatial=.true.)
  enddo

  !define the electric field
  Efield_IC(:,:)=0.0

  if (DoIncludePotential .and. present(EparPeakIn_I)) then
     do iLine=1,nLine
        ! 1-sigma width, guarded against zero/negative input
        EparWidth = max(EparWidthIn_I(iLine), 1.0)
        ! reference altitude matches calc_potential's zero-potential point
        ! (top of ionosphere)
        SIono = FieldLineGrid_IC(iLine, nIono)
        do iAlt=1,nPoint
           Efield_IC(iLine,iAlt) = EparPeakIn_I(iLine) * exp( &
                -((FieldLineGrid_IC(iLine,iAlt) - SIono - EparAltIn_I(iLine))**2) &
                / (2.0*EparWidth**2))
        end do
     end do
  end if

  ! after electric field definition we can finish setting up grid. Must be
  ! DoOnlySpatial=.false. here (unlike the first update_grid loop above) so
  ! that update_grid actually calls set_grid_pot, which fills MaxAlt_IC,
  ! nThetaAlt_IIC, KineticEnergy_IIC etc. from the now-defined Efield_IC.
  ! PYSTET CHANGE: this was erroneously .true. (a copy-paste of the first
  ! loop), which meant set_grid_pot never ran -- DoIncludePotential=.true.
  ! unconditionally aborted with a NaN cascade (from reading uninitialized
  ! KineticEnergy_IIC/MaxAlt_IC) regardless of the actual Efield_IC values.
  if (DoIncludePotential) then
     do iLine=1,nLine
        call update_grid(iLine,Coord_ID(iLine,:),DoOnlySpatial=.false.)
     enddo
  endif

  !\
  ! Set the background arrays, sources, and locations
  !/
  ! Allocate the background right
  if(IsVerbose) write(*,*) 'allocating background arrays'
  call allocate_background_arrays
  
  !align dipole and rotation
  DoAlignDipoleRot = .true.
  
  do iLine=1,nLine
     ! set location of field line from inputs
     mLat_I(iLine)=Coord_ID(iLine,Lat_) 
     mLon_I(iLine)=Coord_ID(iLine,Lon_) 
     
     !set glat and glon coords
     call set_footpoint_locations(iLine)
     if(IsVerbose) write(*,*) 'finished setting footpoints'
     ! Get the neutral atmosphere and photo e production spectrum
     call get_neutrals_and_pe_spectrum(iLine,F107,F107A,AP_I)
     if(IsVerbose) write(*,*) 'finished getting neutrals and pe spec'
     ! Fill the background arrays
     if(IsVerbose) write(*,*) 'filling background arrays'
     call fill_thermal_plasma_empirical(iLine,F107,F107A,Time)
  end do
  
  call allocate_state_arrays
  

end subroutine stet_init

!===============================================================================
! set the default grid dimensions and parameters. 
!This should only be done once at the  start of the run
subroutine set_grid_dimensions_default
  use ModSeGrid, only: allocate_grid_arrays, nIono,&
       DrIono1,nIono1,DrIono2,nIono2,DrIono3,nIono3,DrIono4,nIono4,TypeGridE,&
       nEnergy,EnergyMax,DeltaE, nTheta_II
  use ModPlanetConst, ONLY: Planet_, NamePlanet_I
  !-----------------------------------------------------------------------------
 ! For now this is the same as the unit test grid.
  write(*,*) 'creating grid'
  !  call create_se_test_grid
  
    select case(NamePlanet_I(Planet_))

    case('EARTH')

    DrIono1 = 1e6
    nIono1  = 12
    DrIono2 = 2e6
    nIono2  = 10
    DrIono3 = 3e6
    nIono3  = 10
    DrIono4 = 5e6
    nIono4  = 2    

    case('JUPITER')

    DrIono1 = 5.0*1e6
    nIono1  = 12
    DrIono2 = 5.0*2e6
    nIono2  = 10
    DrIono3 = 5.0*3e6
    nIono3  = 10
    DrIono4 = 5.0*5e6
    nIono4  = 2    


    end select
  
  nIono=nIono1+nIono2+nIono3+nIono4
  ! set the energy parameters for the energy grid
  TypeGridE = 'ConstDE'
  !nEnergy=100
  !nEnergy=99
  !    nEnergy=94

  ! Energy grid for only photoelectrons

  nEnergy=299
  EnergyMax=300.5


  ! Energy grid for precipitation
!  nEnergy=999  
!  EnergyMax=1000.5
  DeltaE = 1.0
  
  ! Allocated the grid arrays and populate the bfield, sgrid, and PA grid  
  write(*,*) 'allocating arrays'
  call allocate_grid_arrays
  
  ! default values for theta grid. 
  !nTheta_II(:,1)=5
  !nTheta_II(:,2)=20
  !nTheta_II(:,3)=90
  !nTheta_II(:,4)=20
  !nAngle = 135


  nTheta_II(:,1)=20
  nTheta_II(:,2)=20
  nTheta_II(:,3)=90
  nTheta_II(:,4)=5
  nAngle = 135

end subroutine set_grid_dimensions_default

