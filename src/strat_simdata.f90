! ---------------------------------------------------------------------------------
!     Simstrat a physical 1D model for lakes and reservoirs
!
!     Developed by:  Group of Applied System Analysis
!                    Dept. of Surface Waters - Research and Management
!                    Eawag - Swiss Federal institute of Aquatic Science and Technology
!
!     Copyright (C) 2020, Eawag
!
!
!     This program is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program.  If not, see <http://www.gnu.org/licenses/>. 
! ---------------------------------------------------------------------------------
!<    +---------------------------------------------------------------+
!     |  Data structure definitions for simulation data
!<    +---------------------------------------------------------------+

module strat_simdata
   use strat_kinds
   use strat_grid
   use strat_consts
   use utilities
   implicit none
   private

   ! All Input files
   type, public :: InputConfig
      character(len=:), allocatable          :: MorphName
      character(len=:), allocatable          :: InitName
      character(len=:), allocatable          :: ForcingName
      character(len=:), allocatable          :: AbsorpName
      character(len=:), allocatable          :: GridName
      character(len=:), allocatable          :: QinpName
      character(len=:), allocatable          :: QoutName
      character(len=:), allocatable          :: TinpName
      character(len=:), allocatable          :: SinpName
      real(RK), dimension(:), allocatable    :: read_grid_array_from_json
      real(RK) :: read_grid_value_from_json
      integer :: grid_input_type
   contains
      procedure, pass :: deallocate => input_config_deallocate
   end type

   ! Output formats for the result files: exponential (default) for quantities that can become very small or large,
   ! fixed-point for quantities with a known, moderate range (e.g. temperature, water level, ice thickness)
   character(len=*), parameter, public :: EXPONENTIAL_FORMAT = '(ES14.4E3)'
   character(len=*), parameter, public :: FIXED_FORMAT = '(F12.4)'

   ! Definition of a variable to log
   type, public :: LogVariable
      character(len=:), allocatable :: name
      character(len=16) :: format = EXPONENTIAL_FORMAT ! Output format of the values
      real(RK), dimension(:), pointer :: values => null()
      real(RK), pointer :: values_surf => null()
      logical :: volume_grid, face_grid
   end type

   ! Definition of a AED2 variable to log
   type, public :: LogVariableAED2
      character(len=48), pointer, dimension(:) :: names => null()
      real(RK), dimension(:,:), pointer :: values => null()
      real(RK), dimension(:), pointer :: values_sheet => null()
   end type

   ! Logging configuration
   type, public :: OutputConfig
      character(len=:), allocatable :: PathOut
      character(len=:), allocatable :: zoutName
      character(len=:), allocatable :: toutName
      character(len=:), allocatable :: output_depth_reference
      real(RK), dimension(:), allocatable :: zout, zout_read
      real(RK), dimension(:), allocatable :: tout
      integer(8), dimension(:,:), allocatable :: simulation_times_for_output
      integer, dimension(:), allocatable :: n_timesteps_between_tout
      logical :: write_to_file, output_all
      integer :: number_output_vars
      character(len=20), dimension(:), allocatable :: output_var_names ! Names of output variables
      class(LogVariable), dimension(:), allocatable :: output_vars
      class(LogVariableAED2), allocatable :: output_vars_aed2_state
      class(LogVariableAED2), allocatable :: output_vars_aed2_diagnostic
      class(LogVariableAED2), allocatable :: output_vars_aed2_diagnostic_sheet

      integer :: output_time_type, output_depth_type, thinning_interval
      real(RK) :: depth_interval, thinning_interval_read ! thinning_interval_read is a real to make sure that also values
      ! like 72.0 can be read (which are interpreted as a double)
   contains
      procedure, pass :: deallocate => output_config_deallocate
   end type

   ! Simulation configuration
   type, public :: SimConfig
      integer :: timestep
      integer :: reference_year
      real(RK) :: start_datum
      real(RK) :: end_datum
      integer :: disp_simulation
      logical :: continue_from_snapshot = .false.
      logical :: save_text_restart = .false.
      logical :: use_text_restart = .false.
      logical :: show_bar = .true.
   end type

   ! Model configuration (read from file)
   type, public :: ModelConfig
      integer :: max_length_input_data
      logical :: couple_aed2
      integer :: turbulence_model
      logical :: split_a_seiche
      integer :: stability_func
      integer :: flux_condition
      integer :: forcing_mode
      logical :: user_defined_water_albedo
      logical :: use_filtered_wind
      integer :: seiche_normalization
      integer :: wind_drag_model
      integer :: inflow_mode
      logical :: bottom_friction
      integer :: ice_model
      integer :: snow_model
      integer :: ice_albedo_model = 0 ! Albedo of the snow/ice cover: 0 constant, 1 GLM (Vavrus et al. 1996), 2 Pirazzini et al. (2006) + FLake (strat_forcing)
      integer :: sediment_heat = 0 ! 1: heat exchange with the sediment (heat storage, absorbed light, geothermal flux; strat_sediment)
      integer :: cloud_input = 0 ! Meaning of the cloud column (forcing mode 3): 0 effective cloudiness 1 - solar index (Crawford and
                                 ! Duchon 1999), 1 observed cloud cover (Unsworth and Monteith 1975); see atmospheric_emissivity
   end type

   ! AED2 configuration (read from file)
   type, public :: AED2Config
      character(len=:), allocatable :: aed2_config_file
      character(len=:), allocatable :: path_aed2_initial
      character(len=:), allocatable :: path_aed2_inflow
      logical :: particle_mobility
      logical :: bioshade_feedback
      logical :: output_diagnostic_variables
      real(RK) :: background_extinction
      integer :: benthic_mode
      !integer :: n_zones
      real(RK), dimension(:), allocatable :: zone_heights
   contains
      procedure, pass :: deallocate => aed2_config_deallocate
   end type

   ! Model params (read from file)
   type, public :: ModelParam
      real(RK) :: Lat
      real(RK) :: p_air
      real(RK) :: a_seiche
      real(RK) :: a_seiche_w
      real(RK) :: strat_sumr
      real(RK) :: q_NN
      real(RK) :: f_wind
      real(RK) :: C10_constant
      real(RK) :: CD
      real(RK) :: fgeo
      real(RK) :: p_sw_water
      real(RK) :: p_lw
      real(RK) :: p_windf
      real(RK) :: p_absorb
      real(RK) :: beta_sol ! Fraction of the shortwave radiation (pyranometer, 280-2800 nm) in the UV and NIR (1 - PAR fraction, ~0.55),
                           ! attenuated with the absorption coefficient absorb_nir. The rest (PAR) is attenuated with the absorption coefficient (e.g. 1.7/Secchi depth)
      real(RK) :: wat_albedo
      real(RK) :: p_sw_ice
      real(RK) :: freez_temp
      real(RK) :: snow_temp
      real(RK) :: seiche_ini
      real(RK) :: w_ice_ini
      real(RK) :: b_ice_ini
      real(RK) :: snow_ini
      !real(RK) :: k_min
   end type

   ! Model state (self is actually the simulation data!!!)
   type, public :: ModelState
      ! Iteration variables
      integer :: current_year ! Current year of simulation, used for zenith angle dependent water albedo
      integer :: current_month ! Current month of simulation, used for zenith angle dependent water albedo
      real(RK) :: current_day ! Current day of simulation, used for zenith angle dependent water albedo
      real(RK) :: datum, dt
      integer(8), dimension(2) :: simulation_time, simulation_time_old
      logical :: first_timestep = .true.

      ! Variables located on z_cent grid
      ! Note that for these variables the value at 0 z.b. U(0) is not used
      real(RK), dimension(:), allocatable :: U, V ! Water velocities [m/s]
      real(RK), dimension(:), pointer :: T => null(), S => null() ! Temperature [°C], Salinity [‰]
      real(RK), dimension(:), allocatable :: dS ! Source/sink for salinity
      real(RK), dimension(:, :), allocatable :: Q_inp ! Horizontal inflow [m^3/s]
      real(RK), dimension(:), pointer :: rho => null() ! Water density [kg/m^3]
      real(RK), dimension(:,:), pointer :: AED2_state => null() ! State matrix of AED2 variables (depth, variable)
      real(RK), dimension(:,:), pointer :: AED2_diagnostic => null() ! State matrix of AED2 diagnostic svariables
      real(RK), dimension(:), pointer :: AED2_diagnostic_sheet => null() ! State matrix of AED2 diagnostic svariables
      character(len=48), dimension(:), pointer :: AED2_state_names => null() ! Names of AED2 state variables used in the simulation
      character(len=48), dimension(:), pointer :: AED2_diagnostic_names => null() ! Names of AED2 diagnostic variables used in the simulation
      character(len=48), dimension(:), pointer :: AED2_diagnostic_names_sheet => null() ! Names of AED2 diagnostic surface variables used in the simulation
      integer :: n_pH
   
      ! Variables located on z_upp grid
      real(RK), dimension(:), allocatable :: k, ko ! Turbulent kinetic energy (TKE) [J/kg]
      real(RK), dimension(:), allocatable :: avh
      real(RK), dimension(:), allocatable :: eps ! TKE dissipation rate [W/kg]
      real(RK), dimension(:), allocatable :: num, nuh ! Turbulent viscosity (momentum) and diffusivity(temperature)
      real(RK), dimension(:), allocatable :: P, B ! Shear stress production [W/kg], buoyancy production [W/kg]
      real(RK), dimension(:), allocatable :: NN ! Brunt-Väisälä frequency [s-2]
      real(RK), dimension(:), allocatable :: cmue1, cmue2 ! Model constants
      real(RK), dimension(:), allocatable :: P_Seiche ! Production of TKE [W/kg] and seiche energy [J]
      real(RK) :: E_Seiche
      real(RK) :: gamma ! Proportionality constant for loss of seiche energy

      real(RK), dimension(:), allocatable :: absorb ! Absorption coeff [m-1]
      real(RK), dimension(:), pointer :: absorb_vol => null() ! Absorption coeff on vol grid [m-1]
      real(RK) :: u10, v10, Wf ! Wind speeds, wind factor
      real(RK), pointer :: uv10 => null() ! pointer attribute needed for AED2
      real(RK), pointer :: rain => null() ! pointer attribute needed for AED2, rain is not calculated in Simstrat for the moment, but required by AED2
      real(RK) :: drag, u_taus ! Drag
      real(RK), pointer :: u_taub => null() ! pointer attribute needed for AED2
      real(RK) :: tx, ty ! Shear stress
      real(RK) :: C10 ! Wind drag coefficient
      real(RK) :: SST, heat ! Sea surface temperature and heat flux
      ! Ice cover (strat_forcing -> strat_ice): energy available for melting at the surface of the snow/ice cover [W m-2],
      ! heat conducted from the ice bottom to the surface (> 0: growth at the bottom) [W m-2] and shortwave radiation
      ! absorbed in the snow/ice cover [W m-2] (in the snapshot at the place of the former heat_snow, heat_ice, heat_snowice)
      real(RK) :: ice_melt_flux, ice_cond_flux, ice_sw_abs

      real(RK) :: T_atm ! Air temp at surface
      real(RK), dimension(:), allocatable :: rad, rad_vol ! Solar radiation (in water)
      real(RK), dimension(:), allocatable :: sed_sw ! Shortwave radiation absorbed by the sediment of each cell [W] (sediment model)
      real(RK), dimension(:), allocatable :: Q_vert ! Vertical exchange between boxes
      real(RK), dimension(9,12) :: albedo_data  ! Experimental monthly albedo data for determination of current water albedo
      real(RK) :: albedo_water   ! Current water albedo
      integer :: lat_number ! Latitude band (used for determination of albedo)

      ! Snow and Ice
      real(RK), allocatable :: snow_h ! Snow layer height [m]
      real(RK), allocatable :: total_ice_h ! Total ice layer height [m]
      real(RK), allocatable :: black_ice_h ! Black ice layer height [m]
      real(RK), allocatable :: white_ice_h ! Snowice layer height [m]
      real(RK) :: snow_dens ! Snow density [kg m-3]
      real(RK) :: ice_temp ! Surface temperature of the snow/ice cover [°C]
      real(RK) :: precip ! Precipiation in water eqvivalent hight [m]

      !For saving heatflux
      real(RK), allocatable :: ha ! Incoming long wave [W m-2]
      real(RK), allocatable :: hw ! Outgoing long wave [W m-2]
      real(RK), allocatable :: hk ! Sensible flux [W m-2]
      real(RK), allocatable :: hv ! Latent heat [W m-2]
      real(RK), pointer :: rad0 => null() !  Solar radiation at surface  [W m-2]
      real(RK) :: rad0_nir ! UV and NIR part of the solar radiation entering the water [W m-2]
   
      real(RK) :: cde, cm0
      real(RK) ::  fsed
      real(RK), dimension(:), allocatable     :: fgeo_add
      integer :: n_AED2_state = 0, n_AED2_diagnostic = 0, n_AED2_diagnostic_sheet = 0 ! Stay 0 if AED2 is not coupled


   contains
      procedure, pass :: init => model_state_init
      procedure, pass :: save => save_model_state
      procedure, pass :: load => load_model_state
      procedure, pass :: deallocate => model_state_deallocate
   end type

   ! Structure that encapsulates a full program state
   type, public :: SimulationData
      type(InputConfig), public   :: input_cfg
      type(OutputConfig), public  :: output_cfg
      type(SimConfig), public     :: sim_cfg
      type(ModelConfig), public   :: model_cfg
      type(AED2Config), public    :: aed2_cfg
      type(ModelParam), public    :: model_param
      type(ModelState), public    :: model
      type(StaggeredGrid), public :: grid
   contains
      procedure, pass :: init => simulation_data_init
      procedure, pass :: deallocate => simulation_data_deallocate
   end type

contains
   subroutine simulation_data_init(self, state_size)
      class(SimulationData), intent(inout) :: self
      integer, intent(in) :: state_size
      ! Init model data structures
      call self%model%init(state_size)
   end subroutine

   ! Allocates all arrays of the model state in the correct size
   subroutine model_state_init(self, state_size)
      class(ModelState), intent(inout) :: self
      integer, intent(in) :: state_size

      ! Values on volume grid
      ! Important: Size is smaller than vars on upper grid.
      !            https://en.wikipedia.org/wiki/Off-by-one_error#Fencepost_error ;-)
      allocate (self%U(state_size))
      allocate (self%V(state_size))
      allocate (self%T(state_size))
      allocate (self%S(state_size))
      allocate (self%dS(state_size))
      allocate (self%rho(state_size))
      allocate (self%avh(state_size))

      ! Values on z_upp grid
      allocate (self%k(state_size + 1))
      allocate (self%ko(state_size + 1))
      allocate (self%eps(state_size + 1))
      allocate (self%num(state_size + 1))
      allocate (self%nuh(state_size + 1))
      allocate (self%P(state_size + 1))
      allocate (self%B(state_size + 1))
      allocate (self%NN(state_size + 1))
      allocate (self%cmue1(state_size + 1))
      allocate (self%cmue2(state_size + 1))
      allocate (self%P_Seiche(state_size + 1))

      allocate (self%absorb(state_size + 1))
      allocate (self%absorb_vol(state_size))
      allocate (self%rad(state_size + 1))
      allocate (self%rad_vol(state_size))
      allocate (self%sed_sw(state_size))
      allocate (self%Q_vert(state_size + 1))

      allocate (self%snow_h)
      allocate (self%total_ice_h)
      allocate (self%black_ice_h)
      allocate (self%white_ice_h)

      allocate (self%ha)
      allocate (self%hw)
      allocate (self%hk)
      allocate (self%hv)
      allocate (self%rad0)

      ! Init to zero
      self%U = 0.0_RK
      self%V = 0.0_RK
      self%T = 0.0_RK
      self%S = 0.0_RK
      self%dS = 0.0_RK
      self%rho = 0.0_RK

      self%k = 0.0_RK
      self%ko = 0.0_RK
      self%eps = 0.0_RK
      self%num = 0.0_RK
      self%nuh = 0.0_RK
      self%P = 0.0_RK
      self%B = 0.0_RK
      self%NN = 0.0_RK
      self%cmue1 = 0.0_RK
      self%cmue2 = 0.0_RK
      self%P_Seiche = 0.0_RK
      self%E_Seiche = 0.0_RK

      self%absorb = 0.0_RK
      self%absorb_vol = 0.0_RK
      self%rad = 0.0_RK
      self%rad_vol = 0.0_RK
      self%sed_sw = 0.0_RK
      self%Q_vert = 0.0_RK

      self%snow_h = 0.0_RK
      self%total_ice_h = 0.0_RK
      self%black_ice_h = 0.0_RK
      self%white_ice_h = 0.0_RK
      self%ice_temp = 0.0_RK
      self%ice_melt_flux = 0.0_RK
      self%ice_cond_flux = 0.0_RK
      self%ice_sw_abs = 0.0_RK
      self%snow_dens = rho_s_0
      self%precip = 0.0_RK 
   
      self%ha = 0.0_RK
      self%hw = 0.0_RK
      self%hk = 0.0_RK 
      self%hv = 0.0_RK 
      self%rad0 = 0.0_RK
      self%rad0_nir = 0.0_RK
      self%n_pH = 0

      ! init pointers
      allocate(self%uv10)
      self%uv10 = 0.0_RK
      allocate(self%rain)
      self%rain = 0.0_RK
      allocate(self%u_taub)
      self%u_taub = 0.0_RK

      self%simulation_time_old = 0

   end subroutine

   ! save model state unformatted
   subroutine save_model_state(self, couple_aed2, inflow_mode)
      implicit none
      class(ModelState), intent(in) :: self
      logical, intent(in) :: couple_aed2
      integer, intent(in) :: inflow_mode

      !write(80) self%current_year, self%current_month, self%current_day, self%datum
      !write(80) self%simulation_time(1), self%simulation_time(2), self%simulation_time_old(1), self%simulation_time_old(2)
      call save_array(80, self%U)
      call save_array(80, self%V)
      call save_array(80, self%T)
      call save_array(80, self%S)
      call save_array(80, self%dS)
      call save_array(80, self%rho)
      call save_array(80, self%k)
      call save_array(80, self%ko)
      call save_array(80, self%avh)
      call save_array(80, self%eps)
      call save_array(80, self%num)
      call save_array(80, self%nuh)
      call save_array(80, self%P)
      call save_array(80, self%B)
      call save_array(80, self%NN)
      call save_array(80, self%cmue1)
      call save_array(80, self%cmue2)
      call save_array(80, self%P_Seiche)
      write(80) self%E_Seiche, self%gamma
      call save_array(80, self%absorb)
      call save_array(80, self%absorb_vol)
      write(80) self%u10, self%v10, self%uv10, self%Wf
      write(80) self%u_taub, self%drag, self%u_taus, self%rain
      write(80) self%tx, self%ty
      write(80) self%C10
      write(80) self%SST, self%heat, self%ice_melt_flux, self%ice_cond_flux, self%ice_sw_abs
      write(80) self%T_atm
      call save_array(80, self%rad)
      write(80) self%albedo_data
      write(80) self%albedo_water
      write(80) self%lat_number
      write(80) self%snow_h
      write(80) self%total_ice_h
      write(80) self%black_ice_h
      write(80) self%white_ice_h
      write(80) self%snow_dens
      write(80) self%ice_temp
      write(80) self%precip
      write(80) self%ha
      write(80) self%hw
      write(80) self%hk
      write(80) self%hv
      write(80) self%rad0
      write(80) self%rad0_nir
      write(80) self%cde, self%cm0
      write(80) self%fsed
      call save_array(80, self%fgeo_add)
      if (couple_aed2) then
         call save_matrix(80, self%AED2_state)
         call save_matrix(80, self%AED2_diagnostic)
         call save_array(80, self%AED2_diagnostic_sheet)
      end if
      if (inflow_mode > 0) then
         call save_matrix(80, self%Q_inp)
         call save_array(80, self%Q_vert)
      end if
   end subroutine

   ! load model state unformatted
   subroutine load_model_state(self, couple_aed2, inflow_mode)
      implicit none
      class(ModelState), intent(inout) :: self
      logical, intent(in) :: couple_aed2
      integer, intent(in) :: inflow_mode

      !read(81) self%current_year, self%current_month, self%current_day, self%datum
      !read(81) self%simulation_time(1), self%simulation_time(2), self%simulation_time_old(1), self%simulation_time_old(2)
      call read_array(81, self%U)
      call read_array(81, self%V)
      call read_array(81, self%T)
      call read_array(81, self%S)
      call read_array(81, self%dS)
      call read_array(81, self%rho)
      call read_array(81, self%k)
      call read_array(81, self%ko)
      call read_array(81, self%avh)
      call read_array(81, self%eps)
      call read_array(81, self%num)
      call read_array(81, self%nuh)
      call read_array(81, self%P)
      call read_array(81, self%B)
      call read_array(81, self%NN)
      call read_array(81, self%cmue1)
      call read_array(81, self%cmue2)
      call read_array(81, self%P_Seiche)
      read(81) self%E_Seiche, self%gamma
      call read_array(81, self%absorb)
      call read_array(81, self%absorb_vol)
      read(81) self%u10, self%v10, self%uv10, self%Wf
      read(81) self%u_taub, self%drag, self%u_taus, self%rain
      read(81) self%tx, self%ty
      read(81) self%C10
      read(81) self%SST, self%heat, self%ice_melt_flux, self%ice_cond_flux, self%ice_sw_abs
      read(81) self%T_atm
      call read_array(81, self%rad)
      read(81) self%albedo_data
      read(81) self%albedo_water
      read(81) self%lat_number
      read(81) self%snow_h
      read(81) self%total_ice_h
      read(81) self%black_ice_h
      read(81) self%white_ice_h
      read(81) self%snow_dens
      read(81) self%ice_temp
      read(81) self%precip
      read(81) self%ha
      read(81) self%hw
      read(81) self%hk
      read(81) self%hv
      read(81) self%rad0
      read(81) self%rad0_nir
      read(81) self%cde, self%cm0
      read(81) self%fsed
      call read_array(81, self%fgeo_add)
      if (couple_aed2) then
         call read_matrix(81, self%AED2_state)
         call read_matrix(81, self%AED2_diagnostic)
         call read_array(81, self%AED2_diagnostic_sheet)
      end if
      if (inflow_mode > 0) then
         call read_matrix(81, self%Q_inp)
         call read_array(81, self%Q_vert)
      end if
   end subroutine

   ! Deallocate all data allocated in the simulation data (call after all modules referencing it are finalized)
   subroutine simulation_data_deallocate(self)
      class(SimulationData), intent(inout) :: self

      call self%input_cfg%deallocate()
      call self%output_cfg%deallocate()
      call self%aed2_cfg%deallocate()
      call self%model%deallocate()
      call self%grid%deallocate()
   end subroutine

   ! Deallocate input configuration
   subroutine input_config_deallocate(self)
      class(InputConfig), intent(inout) :: self

      if (allocated(self%MorphName)) deallocate(self%MorphName)
      if (allocated(self%InitName)) deallocate(self%InitName)
      if (allocated(self%ForcingName)) deallocate(self%ForcingName)
      if (allocated(self%AbsorpName)) deallocate(self%AbsorpName)
      if (allocated(self%GridName)) deallocate(self%GridName)
      if (allocated(self%QinpName)) deallocate(self%QinpName)
      if (allocated(self%QoutName)) deallocate(self%QoutName)
      if (allocated(self%TinpName)) deallocate(self%TinpName)
      if (allocated(self%SinpName)) deallocate(self%SinpName)
      if (allocated(self%read_grid_array_from_json)) deallocate(self%read_grid_array_from_json)
   end subroutine

   ! Deallocate output configuration
   ! The pointers in the log variables only reference model state / AED2 data, so they are only nullified here
   subroutine output_config_deallocate(self)
      class(OutputConfig), intent(inout) :: self
      integer :: i

      if (allocated(self%PathOut)) deallocate(self%PathOut)
      if (allocated(self%zoutName)) deallocate(self%zoutName)
      if (allocated(self%toutName)) deallocate(self%toutName)
      if (allocated(self%output_depth_reference)) deallocate(self%output_depth_reference)
      if (allocated(self%zout)) deallocate(self%zout)
      if (allocated(self%zout_read)) deallocate(self%zout_read)
      if (allocated(self%tout)) deallocate(self%tout)
      if (allocated(self%simulation_times_for_output)) deallocate(self%simulation_times_for_output)
      if (allocated(self%n_timesteps_between_tout)) deallocate(self%n_timesteps_between_tout)
      if (allocated(self%output_var_names)) deallocate(self%output_var_names)
      if (allocated(self%output_vars)) then
         do i = 1, size(self%output_vars)
            if (allocated(self%output_vars(i)%name)) deallocate(self%output_vars(i)%name)
            nullify(self%output_vars(i)%values)
            nullify(self%output_vars(i)%values_surf)
         end do
         deallocate(self%output_vars)
      end if
      if (allocated(self%output_vars_aed2_state)) then
         call nullify_log_variable_aed2(self%output_vars_aed2_state)
         deallocate(self%output_vars_aed2_state)
      end if
      if (allocated(self%output_vars_aed2_diagnostic)) then
         call nullify_log_variable_aed2(self%output_vars_aed2_diagnostic)
         deallocate(self%output_vars_aed2_diagnostic)
      end if
      if (allocated(self%output_vars_aed2_diagnostic_sheet)) then
         call nullify_log_variable_aed2(self%output_vars_aed2_diagnostic_sheet)
         deallocate(self%output_vars_aed2_diagnostic_sheet)
      end if
   end subroutine

   subroutine nullify_log_variable_aed2(self)
      class(LogVariableAED2), intent(inout) :: self

      nullify(self%names)
      nullify(self%values)
      nullify(self%values_sheet)
   end subroutine

   ! Deallocate AED2 configuration
   subroutine aed2_config_deallocate(self)
      class(AED2Config), intent(inout) :: self

      if (allocated(self%aed2_config_file)) deallocate(self%aed2_config_file)
      if (allocated(self%path_aed2_initial)) deallocate(self%path_aed2_initial)
      if (allocated(self%path_aed2_inflow)) deallocate(self%path_aed2_inflow)
      if (allocated(self%zone_heights)) deallocate(self%zone_heights)
   end subroutine

   ! Deallocate model state
   ! The AED2 pointers reference memory owned by the SimstratAED2 module, so they are only nullified here
   subroutine model_state_deallocate(self)
      class(ModelState), intent(inout) :: self

      if (allocated(self%U)) deallocate(self%U)
      if (allocated(self%V)) deallocate(self%V)
      if (associated(self%T)) deallocate(self%T)
      if (associated(self%S)) deallocate(self%S)
      if (allocated(self%dS)) deallocate(self%dS)
      if (allocated(self%Q_inp)) deallocate(self%Q_inp)
      if (associated(self%rho)) deallocate(self%rho)
      nullify(self%AED2_state)
      nullify(self%AED2_diagnostic)
      nullify(self%AED2_diagnostic_sheet)
      nullify(self%AED2_state_names)
      nullify(self%AED2_diagnostic_names)
      nullify(self%AED2_diagnostic_names_sheet)

      if (allocated(self%k)) deallocate(self%k)
      if (allocated(self%ko)) deallocate(self%ko)
      if (allocated(self%avh)) deallocate(self%avh)
      if (allocated(self%eps)) deallocate(self%eps)
      if (allocated(self%num)) deallocate(self%num)
      if (allocated(self%nuh)) deallocate(self%nuh)
      if (allocated(self%P)) deallocate(self%P)
      if (allocated(self%B)) deallocate(self%B)
      if (allocated(self%NN)) deallocate(self%NN)
      if (allocated(self%cmue1)) deallocate(self%cmue1)
      if (allocated(self%cmue2)) deallocate(self%cmue2)
      if (allocated(self%P_Seiche)) deallocate(self%P_Seiche)

      if (allocated(self%absorb)) deallocate(self%absorb)
      if (associated(self%absorb_vol)) deallocate(self%absorb_vol)
      if (associated(self%uv10)) deallocate(self%uv10)
      if (associated(self%rain)) deallocate(self%rain)
      if (associated(self%u_taub)) deallocate(self%u_taub)
      if (allocated(self%rad)) deallocate(self%rad)
      if (allocated(self%rad_vol)) deallocate(self%rad_vol)
      if (allocated(self%sed_sw)) deallocate(self%sed_sw)
      if (allocated(self%Q_vert)) deallocate(self%Q_vert)

      if (allocated(self%snow_h)) deallocate(self%snow_h)
      if (allocated(self%total_ice_h)) deallocate(self%total_ice_h)
      if (allocated(self%black_ice_h)) deallocate(self%black_ice_h)
      if (allocated(self%white_ice_h)) deallocate(self%white_ice_h)

      if (allocated(self%ha)) deallocate(self%ha)
      if (allocated(self%hw)) deallocate(self%hw)
      if (allocated(self%hk)) deallocate(self%hk)
      if (allocated(self%hv)) deallocate(self%hv)
      if (associated(self%rad0)) deallocate(self%rad0)

      if (allocated(self%fgeo_add)) deallocate(self%fgeo_add)
   end subroutine

end module strat_simdata
