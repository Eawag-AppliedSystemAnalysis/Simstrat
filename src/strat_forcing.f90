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
!     |  Forcing module
!     |  - Adjusted heat fluxes to snow- and ice-covered lake
!     |  - Reads forcing file and updates state
!     |  - Updates Coriolis force terms
!<    +---------------------------------------------------------------+

module strat_forcing
   use strat_kinds
   use strat_simdata
   use strat_consts
   use strat_grid
   use utilities
   implicit none
   private

   type, public :: ForcingModule
      integer :: nz_grid_max
      class(ModelConfig), pointer :: cfg
      class(StaggeredGrid), pointer :: grid
      class(ModelParam), pointer :: param
      character(len=:), allocatable  :: file  ! Forcing file name

      ! State of reading the forcing file (kept between time steps)
      integer :: unit = 0                   ! Unit of the opened forcing file (0 if not open)
      integer :: eof = 0                    ! End of file reached
      real(RK) :: tb_start, tb_end          ! Start and end time of the current interval
      real(RK) :: A_s(8), A_e(8)            ! Values at start and end of the current interval (8 is the maximum number of columns)
   contains
      procedure, pass :: init => forcing_init
      procedure, pass :: read => forcing_read
      procedure, pass :: update => forcing_update
      procedure, pass :: update_coriolis => forcing_update_coriolis
      procedure, pass :: init_albedo => forcing_init_albedo
      procedure, pass :: update_albedo => forcing_update_albedo
      procedure, pass :: deallocate => forcing_deallocate
   end type

contains

   subroutine forcing_init(self, model_config, model_param, forcing_file, grid)
      implicit none
      class(ForcingModule) :: self
      class(StaggeredGrid), target :: grid
      class(ModelConfig), target :: model_config
      class(ModelParam), target :: model_param
      character(len=:), allocatable :: forcing_file

      self%cfg => model_config
      self%param => model_param
      self%grid => grid
      self%file = forcing_file
      call close_forcing_file(self)
      self%eof = 0

      if(self%cfg%snow_model == 1) call warn('The snow module is turned on. This module needs precipitation data, note that the last column in the forcing file will be interpreted as precipitation.')
      !If precipitation column is missing in forcing file, Simstrat will read dates as precipitation
   end subroutine

   ! Close the forcing file if it is open
   subroutine close_forcing_file(self)
      class(ForcingModule) :: self
      logical :: is_open

      if (self%unit /= 0) then
         inquire (unit=self%unit, opened=is_open)
         if (is_open) close (self%unit)
         self%unit = 0
      end if
   end subroutine

   ! Deallocate all data allocated in self and close the forcing file
   subroutine forcing_deallocate(self)
      class(ForcingModule) :: self

      call close_forcing_file(self)
      if (allocated(self%file)) deallocate(self%file)
   end subroutine

   !Read forcing file to get values A_cur at given datum
   ! This method has more or less been copied from old simstrat
   !AG 2014: revision + correction
   !####################################################################
   subroutine forcing_read(self, datum, A_cur, nval, idx)
      !####################################################################

      implicit none

      ! Global variables
      class(ForcingModule) :: self
      integer, intent(in) :: nval
      logical, intent(in) :: idx
      real(RK), intent(in) :: datum ! Required date
      real(RK), intent(inout) :: A_cur(1:nval) ! Output values

      ! Local variables
      integer :: i

      associate (tb_start=>self%tb_start, tb_end=>self%tb_end, eof=>self%eof, A_s=>self%A_s, A_e=>self%A_e)

      if (idx) then

         call close_forcing_file(self)
         open (newunit=self%unit, status='old', file=self%file)
         eof = 0
         ! Read first values
         read (self%unit, *, end=9)
         read (self%unit, *, end=9) tb_start, (A_s(i), i=1, nval)
         if (datum < tb_start) then
            write(*,*) '[WARNING] ','First forcing date after simulation start time. datum=', datum,  'start=', tb_start
         end if
         read (self%unit, *, end=7) tb_end, (A_e(i), i=1, nval)

         call ok("Forcing input file successfully read")
      end if

      if (datum <= tb_start .or. eof == 1) then ! If datum before first date or end of file reached
         goto 8
      else
         do while (datum > tb_end) ! Move to appropriate interval to get correct values
            tb_start = tb_end
            A_s(1:nval) = A_e(1:nval)
            ! Read next value
            read (self%unit, *, end=7) tb_end, (A_e(i), i=1, nval)
         end do
         ! Linearly interpolate values at correct datum
         A_cur(1:nval) = A_s(1:nval) + (datum - tb_start)/(tb_end - tb_start)*(A_e(1:nval) - A_s(1:nval))
      end if
      return

  7   eof = 1
      if(datum>tb_start) call warn('Last forcing date before simulation end time.')


  8   A_cur(1:nval) = A_s(1:nval)       ! Take first value of current interval
      return

  9   call error('Unable to read forcing file (no data found).')

      end associate
   end subroutine

   ! Compute appropriate forcing parameters at given datum
   ! Copied from old simstrat, NEEDS refactoring!
   ! AG 2014: revision
   !######################################################################
   subroutine forcing_update(self, state)
      !######################################################################
      implicit none
      class(ForcingModule) :: self
      class(ModelState) :: state

      ! Local iables
      integer :: nval_offset
      real(RK) :: tau
      real(RK) :: A_cur(8) ! 8 is the maximum number of columns in the forcing file
      real(RK) :: fu, Vap_wat, heat0, emissivity, dTv
      real(RK) :: T_surf, F_glob, Vap_atm, Cloud
      real(RK) :: H_A, H_K, H_V, H_W, emiss_A
      real(RK) :: Lw_in, trans, U_ice
      real(RK) :: a_black, a_white, a_snow
      associate (cfg=>self%cfg, param=>self%param)

      ! Albedo of black ice, white ice and snow (IceAlbedoModel)
      call cover_albedos(cfg%ice_albedo_model, state, a_black, a_white, a_snow)

      if((state%snow_h + state%white_ice_h + state%black_ice_h) > 0) then ! Ice cover
         T_surf = param%Freez_Temp
      else
         T_surf = state%T(self%grid%ubnd_vol) ! Free water
      end if

      ! Number of values to read, depending on filtered wind and precipitation
      nval_offset = 0
      if (cfg%use_filtered_wind) then ! Add additional column for filtered wind
        nval_offset = nval_offset + 1
      end if
      if (cfg%snow_model == 1) then ! Add additional column for precipitation used in the snow model
        nval_offset = nval_offset + 1
      endif

      ! Forcing mode 1 (date, U10, V10, T_lake, H_sol)
      if (cfg%forcing_mode == 1) then
         if (cfg%ice_model == 1) then
            call error('Ice module not compatible with forcing mode 1, use 2, 3 or 5.')
         end if

         call self%read (state%datum, A_cur, 4 + nval_offset, state%first_timestep)
         state%u10 = A_cur(1)*param%f_wind ! MS 2014: added f_wind
         state%v10 = A_cur(2)*param%f_wind ! MS 2014: added f_wind
         state%uv10 = sqrt(state%u10**2 + state%v10**2) ! AG 2014
         state%SST = A_cur(3) ! Lake surface temperature
         state%rad0 = max(A_cur(4),0.0_RK)*(1 - state%albedo_water)*(1 - param%beta_sol) * param%p_sw_water ! PAR part
         state%rad0_nir = max(A_cur(4),0.0_RK)*(1 - state%albedo_water)*param%beta_sol * param%p_sw_water ! UV and NIR part
         state%heat = 0.0_RK
         state%T_atm = 0.0_RK
         state%precip = 0.0_RK
         if (cfg%use_filtered_wind) then
            state%Wf = A_cur(5) ! AG 2014
         end if

      ! Forcing mode 2 (date, U10, V10, T_atm, H_sol, Vap)
      else if (cfg%forcing_mode >= 2) then
         if (cfg%forcing_mode == 2) then
            call self%read (state%datum, A_cur, 5 + nval_offset, state%first_timestep)
            state%u10 = A_cur(1)*param%f_wind ! MS 2014: added f_wind
            state%v10 = A_cur(2)*param%f_wind ! MS 2014: added f_wind
            state%T_atm = A_cur(3)
            A_cur(4) = max(A_cur(4),0.0_RK)  ! To avoid negative values because of numerical problems

            if (state%black_ice_h > 0 .and. state%white_ice_h == 0 .and. state%snow_h == 0) then ! Ice
               F_glob = A_cur(4)*(1 - a_black) * param%p_sw_ice
            else if (state%white_ice_h > 0 .and. state%snow_h == 0) then ! Snowice
               F_glob = A_cur(4)*(1 - a_white) * param%p_sw_ice
            else if (state%snow_h > 0) then ! Snow
               F_glob = A_cur(4)*(1 - a_snow) * param%p_sw_ice
            else ! Water
               F_glob = A_cur(4)*(1 - state%albedo_water) * param%p_sw_water
            end if

            Vap_atm = A_cur(5)
            Cloud = 0.5
            if (cfg%use_filtered_wind) state%Wf = A_cur(6) ! AG 2014
            if (cfg%snow_model == 1 .and. cfg%use_filtered_wind) then
               state%precip = max(A_cur(7),0.0_RK)
            else if (cfg%snow_model == 1) then
               state%precip = max(A_cur(6),0.0_RK)
            end if

         ! Forcing mode 3 (date, U10, V10, T_atm, H_sol, Vap, Clouds)
         else if (cfg%forcing_mode == 3) then
            call self%read (state%datum, A_cur, 6 + nval_offset, state%first_timestep)
            state%u10 = A_cur(1)*param%f_wind ! MS 2014: added f_wind
            state%v10 = A_cur(2)*param%f_wind ! MS 2014: added f_wind
            state%T_atm = A_cur(3)
            A_cur(4) = max(A_cur(4),0.0_RK)  ! To avoid negative values because of numerical problems

            if (state%black_ice_h > 0 .and. state%white_ice_h == 0 .and. state%snow_h == 0) then ! Ice
               F_glob = A_cur(4)*(1 - a_black) * param%p_sw_ice
            else if (state%white_ice_h > 0 .and. state%snow_h == 0) then ! Snowice
               F_glob = A_cur(4)*(1 - a_white) * param%p_sw_ice
            else if (state%snow_h > 0) then ! Snow
               F_glob = A_cur(4)*(1 - a_snow) * param%p_sw_ice
            else ! Water
               F_glob = A_cur(4)*(1 - state%albedo_water) * param%p_sw_water
            end if

            Vap_atm = A_cur(5)
            Cloud = A_cur(6)
            if (Cloud < -1e-6 .or. Cloud > 1.000001) then
               write (*,'(A,F12.6)') 'Cloud : ' , Cloud
               write (*,'(A,F12.6)') 'Date  : ' , state%datum
               call error('Cloudiness should always be between 0 and 1.')
            end if
            if (cfg%use_filtered_wind) state%Wf = A_cur(7) !AG 2014
            if (cfg%snow_model == 1 .and. cfg%use_filtered_wind) then
               state%precip = max(A_cur(8),0.0_RK)
            else if (cfg%snow_model == 1) then
               state%precip = max(A_cur(7),0.0_RK)
            end if

         ! Forcing mode 4 (date, U10, V10, H_net, H_sol)
         else if (cfg%forcing_mode == 4) then
            if (cfg%ice_model == 1) then
               call error('Ice module not compatible with forcing mode 4, use 2, 3 or 5.')
            end if

            call self%read (state%datum, A_cur, 4 + nval_offset, state%first_timestep)
            state%u10 = A_cur(1)*param%f_wind ! MS 2014: added f_wind
            state%v10 = A_cur(2)*param%f_wind ! MS 2014: added f_wind
            heat0 = A_cur(3) ! MS 2014
            F_glob = max(A_cur(4),0.0_RK) * (1 - state%albedo_water) * param%p_sw_water
            state%T_atm = 0.0_RK
            if (cfg%use_filtered_wind) state%Wf = A_cur(5) ! AG 2014

         ! Forcing 5 (date, U10, V10, T_atm, H_sol, Vap, ILWR)
         else if (cfg%forcing_mode == 5) then
            call self%read (state%datum, A_cur, 6 + nval_offset, state%first_timestep)
            state%u10 = A_cur(1)*param%f_wind !MS 2014: added f_wind
            state%v10 = A_cur(2)*param%f_wind !MS 2014: added f_wind
            state%T_atm = A_cur(3)
            A_cur(4) = max(A_cur(4),0.0_RK)  ! To avoid negative values because of numerical problems

            if (state%black_ice_h > 0 .and. state%white_ice_h == 0 .and. state%snow_h == 0) then ! Ice
               F_glob = A_cur(4)*(1 - a_black) * param%p_sw_ice
            else if (state%white_ice_h > 0 .and. state%snow_h == 0) then ! Snowice
               F_glob = A_cur(4)*(1 - a_white) * param%p_sw_ice
            else if (state%snow_h > 0) then ! Snow
               F_glob = A_cur(4)*(1 - a_snow) * param%p_sw_ice
            else ! Water
               F_glob = A_cur(4)*(1 - state%albedo_water) * param%p_sw_water
            end if

            Vap_atm = A_cur(5)
            Lw_in = A_cur(6) ! Measured incoming longwave radiation
            H_A = (1 - r_a)*Lw_in ! FB 2023: add reflection of longwave radiation
            if (cfg%use_filtered_wind) state%Wf = A_cur(7) ! AG 2014
            if (cfg%snow_model == 1 .and. cfg%use_filtered_wind) then
               state%precip = max(A_cur(8),0.0_RK)
            else if (cfg%snow_model == 1) then
               state%precip = max(A_cur(7),0.0_RK)
            end if
         else
            call error('Wrong forcing type (must be 1, 2, 3, 4 or 5).')
         end if
         state%uv10 = sqrt(state%u10**2 + state%v10**2) ! AG 2014

         if (cfg%forcing_mode /= 4) then ! Heat fluxes calculations (forcing 2, 3 and 5)
            if (state%black_ice_h + state%white_ice_h == 0) then !Free water

               ! Water vapor saturation pressure in air at water temperature (Gill 1992) [millibar]
               Vap_wat = 10**((0.7859_RK + 0.03477_RK*T_surf)/(1 + 0.00412_RK*T_surf))
               Vap_wat = Vap_wat*(1 + 1e-6_RK*param%p_air*(4.5_RK + 0.00006_RK*T_surf**2))

               ! Free convection: virtual temperature difference between the saturated air at the water surface and the
               ! ambient air (Adams et al. 1990, Eq. 11, with Delta Theta_v = T_sv - T_av defined below Eq. 7);
               ! virtual temperature T_v = T/(1 - 0.378*e/p_air) [K]
               dTv = (T_surf + 273.15_RK)/(1 - 0.378_RK*Vap_wat/param%p_air) - (state%T_atm + 273.15_RK)/(1 - 0.378_RK*Vap_atm/param%p_air)

               ! Wind speed at 2 m from the wind speed at 10 m with a logarithmic profile over the lake surface:
               ! U2 = U10*ln(2/z0)/ln(10/z0) = 0.851*U10 for z0 = 2e-4 m (was the power law (2/10)**0.31 = 0.6072,
               ! typical of land with obstacles)
               fu = sqrt((2.7_RK*max(0.0_RK,dTv)**0.333_RK)**2 + (log(2.0_RK/z0_water)/log(10.0_RK/z0_water)*3.1_RK*state%uv10)**2)
               fu = fu*param%p_windf ! Provided fitting factor p_windf (~1)


               ! Long-wave radiation: clear sky according to Dilley and O'Brien (1998) with a cloud correction depending on
               ! ModelConfig.CloudInput (function atmospheric_emissivity). See Flerchinger et al. (2009) for an evaluation of
               ! different long-wave radiation algorithms
               if (cfg%forcing_mode /= 5) then
                  emiss_A = atmospheric_emissivity(state%T_atm, Vap_atm, Cloud, cfg%cloud_input)
                  H_A = (1 - r_a)*emiss_A*sig*(state%T_atm + 273.15_RK)**4
               end if

               H_A = H_A*param%p_lw ! Provided fitting factor p_radin (~1)

               H_W = -emiss_water*sig*(T_surf + 273.15_RK)**4

               ! Flux of sensible heat (convection)
               ! The Bowen coefficient is proportional to air pressure (Bowen 1926), like the psychrometric constant
               ! cp_air*p_air/(0.622*L_v). A constant B0 overestimates sensible heat at altitude (e.g. by 23 % at 815 hPa / 1800 m).
               H_K = -B0*(param%p_air/p_ref_bowen)*fu*(T_surf - state%T_atm)

               ! Flux of latent heat (evaporation, condensation)
               H_V = -fu*(Vap_wat - Vap_atm)

               ! Global heat flux (positive: air to water, negative: water to air)
               state%heat = H_A + H_W + H_K + H_V
               ! Shortwave radiation entering the water, absorbed in strat_temp: the PAR part (fraction 1 - beta_sol) is attenuated
               ! with the absorption coefficient, the UV and NIR part (fraction beta_sol of 280-2800 nm) with the absorption coefficient absorb_nir
               state%rad0 = F_glob * (1 - param%beta_sol)
               state%rad0_nir = F_glob * param%beta_sol

               state%ice_melt_flux = 0
               state%ice_cond_flux = 0
               state%ice_sw_abs = 0

            else if (state%black_ice_h > 0 .or. state%white_ice_h > 0) then ! Ice Cover
               ! Snow/ice cover (ice module of Love Raaman Vinnå 2018, revised 2026): heat fluxes at the surface of the cover
               ! following Leppäranta (2009, 2014), surface temperature T0 from the surface energy balance with the heat
               ! conducted through ice and snow (quasi-steady linear temperature profile, Leppäranta 2014, Eq. 6.3-6.6):
               !   Q_0(T0) + (T_f - T0)/R = 0,  R = h_ice/k_ice + h_snowice/k_ice + h_snow/k_snow
               ! If T0 would exceed the melting point, T0 = T_f and Q_0(T_f) melts the cover from above (ice_melt_flux).
               ! The conducted heat (T_f - T0)/R freezes water at the ice bottom (ice_cond_flux, used in strat_ice).
               ! Matti Leppäranta (2009), Modelling the Formation and Decay of Lake Ice, DOI: 10.1007/978-90-481-2945-4_5,
               ! In G. George (Ed.), The Impact of Climate Change on European Lakes (pp. 63–83), Springer.
               ! Leppäranta, M. (2014). Freezing of lakes and the evolution of their ice cover. Springer. ISBN 978-3-642-29080-0

               ! Shortwave radiation: the PAR part (fraction 1 - beta_sol) is attenuated in snow, snow ice and ice (Leppäranta
               ! 2014, Eq. 6.12) and the transmitted part enters the water; the UV and NIR part (fraction beta_sol) and the PAR
               ! absorbed in the cover are absorbed by the cover (surface energy balance).
               trans = exp(-lambda_snow*state%snow_h - lambda_snowice*state%white_ice_h - lambda_ice*state%black_ice_h)
               state%rad0 = F_glob*(1 - param%beta_sol)*trans
               state%rad0_nir = 0.0_RK
               state%ice_sw_abs = F_glob - state%rad0

               ! Incoming longwave radiation as for open water (same atmosphere: Dilley and O'Brien 1998 with the cloud
               ! correction of atmospheric_emissivity, or measured in forcing mode 5, with the fitting factor p_lw),
               ! absorbed with the emissivity of the surface
               if (state%snow_h > 0) then
                  emissivity = emiss_snow
               else
                  emissivity = emiss_ice
               end if
               if (cfg%forcing_mode /= 5) then
                  emiss_A = atmospheric_emissivity(state%T_atm, Vap_atm, Cloud, cfg%cloud_input)
                  Lw_in = emiss_A*sig*(state%T_atm + 273.15_RK)**4
               end if
               Lw_in = emissivity*Lw_in*param%p_lw

               ! Turbulent heat fluxes at the ice surface with the measured wind (without f_wind): f_wind calibrates the wind
               ! stress and mixing in the lake (often 0.1-0.3 in small lakes) and must not suppress the heat exchange of the
               ! ice with the air (over open water, free convection keeps the winter fluxes nearly independent of f_wind)
               if (param%f_wind > 0) then
                  U_ice = state%uv10/param%f_wind
               else
                  U_ice = state%uv10
               end if
               call ice_surface_balance(state, param%freez_temp, param%p_air, Lw_in, emissivity, Vap_atm, U_ice, H_A, H_W, H_K, H_V)

               ! No heat flux at the water surface under ice (exchange at the ice bottom in strat_ice)
               state%heat = 0.0_RK

               ! Suppress wind turbulence with wind lid (heat flux affected by wind still active on snow and ice)
               state%u10 = 0
               state%v10 = 0
               state%uv10 = 0
            end if
            ! save for output, not used in calculations
            state%ha = H_A
            state%hw = H_W
            state%hk = H_K
            state%hv = H_V
         else !Forcing mode 4
            state%heat = heat0
            state%rad0 = F_glob * (1 - param%beta_sol) ! PAR part
            state%rad0_nir = F_glob * param%beta_sol ! UV and NIR part
            state%ice_melt_flux = 0
            state%ice_cond_flux = 0
            state%ice_sw_abs = 0
         end if
         if (cfg%ice_model == 0) then
            if (state%T(self%grid%ubnd_vol) < 0 .and. state%heat < 0) then
               state%heat = 0
               state%T(self%grid%ubnd_vol) = 0
            end if
         end if
      end if

      ! Drag coefficient as a function of wind speed (AG 2014)
      if (cfg%wind_drag_model == 1) then ! Constant wind drag coefficient
         state%C10 = param%C10_constant
      else if (cfg%wind_drag_model == 2) then ! Ocean model
         state%C10 = param%C10_constant*(-0.000000712_RK*state%uv10**2 + 0.00007387_RK*state%uv10 + 0.0006605_RK)
      else if (cfg%wind_drag_model == 3) then ! Lake model (Wüest and Lorke 2003)
         if (state%uv10 <= 0.1) then
            state%C10 = param%C10_constant*0.06215_RK
         else if (state%uv10 <= 3.85_RK) then
              state%C10 = param%C10_constant*0.0044_RK*state%uv10**(-1.15_RK)
         else ! Polynomial approximation of Charnock's law
            state%C10 = param%C10_constant*(-0.000000712_RK*state%uv10**2 + 0.00007387_RK*state%uv10 + 0.0006605_RK)
         end if
      end if

      tau = state%C10*rho_air/rho_0*state%uv10**2
      state%u_taus = sqrt(tau)

      state%tx = state%C10*rho_air/rho_0*state%uv10*state%u10
      state%ty = state%C10*rho_air/rho_0*state%uv10*state%v10
      return
      end associate
   end subroutine

   ! Surface energy balance of the snow/ice cover (Leppäranta 2014, Ch. 6): surface temperature T0 (state%ice_temp), heat
   ! conducted through the cover (state%ice_cond_flux) and energy for melting at the surface (state%ice_melt_flux)
   subroutine ice_surface_balance(state, T_f, p_air, Lw_in, emissivity, Vap_atm, U, H_A, H_W, H_K, H_V)
      implicit none
      class(ModelState) :: state
      real(RK), intent(in) :: T_f, p_air, Lw_in, emissivity, Vap_atm, U ! U: wind speed at 10 m for the heat fluxes [m/s]
      real(RK), intent(out) :: H_A, H_W, H_K, H_V
      real(RK) :: R, T0, T_lo, T_hi, g, dg, c_k, c_v, e_s, k_snow
      integer :: i

      ! Thermal resistance of the cover [m2 K/W]; snow conductivity from the snow density (Yen 1981)
      k_snow = k_ice*(state%snow_dens/rho_0)**k_snow_exp
      R = (state%black_ice_h + state%white_ice_h)/k_ice + state%snow_h/k_snow

      ! Bulk transfer of sensible and latent heat (Leppäranta 2009), latent heat of sublimation, specific humidity 0.622*e/p_air
      c_k = rho_air*cp_air*Hk_CH*U
      c_v = rho_air*l_s*Hv_CE*U*0.622_RK/p_air

      ! Net heat flux into the surface at the melting point: if >= 0, the surface melts
      call surface_flux(T_f, g, dg)
      if (g >= 0) then
         T0 = T_f
         state%ice_melt_flux = g
         state%ice_cond_flux = 0.0_RK
      else
         ! g(T0) = Q_0(T0) + (T_f - T0)/R is strictly decreasing: safeguarded Newton iteration in [T_lo, T_f]
         T_lo = -100.0_RK
         T_hi = T_f
         T0 = min(state%ice_temp, T_f)
         do i = 1, 50
            call surface_flux(T0, g, dg)
            g = g + (T_f - T0)/R
            dg = dg - 1/R
            if (g > 0) then
               T_lo = T0
            else
               T_hi = T0
            end if
            T0 = T0 - g/dg
            if (T0 <= T_lo .or. T0 >= T_hi) T0 = 0.5_RK*(T_lo + T_hi)
            if (abs(g/dg) < 1e-5_RK .or. T_hi - T_lo < 1e-5_RK) exit
         end do
         call surface_flux(T0, g, dg)
         state%ice_melt_flux = 0.0_RK
         ! Conducted heat = heat lost at the surface: at the solution (T_f - T0)/R = -Q_0(T0). -Q_0 is used because
         ! (T_f - T0)/R amplifies the remaining error of T0 by 1/R: for ice of ~1e-14 m (top cell cooled to just below
         ! the freezing point, or a rounding residue after melting) this gave ~1e10 W/m2 and hundreds of metres of ice
         ! in one time step (Schliersee, 01.12.2026)
         state%ice_cond_flux = max(-g, 0.0_RK)
      end if
      state%ice_temp = T0

   contains

      ! Net heat flux from the atmosphere into the surface at the surface temperature T [W m-2] and its derivative
      subroutine surface_flux(T, Q, dQ)
         real(RK), intent(in) :: T
         real(RK), intent(out) :: Q, dQ
         ! Saturation vapour pressure over ice [hPa] (Magnus formula, Alduchov and Eskridge 1996)
         e_s = 6.1115_RK*exp(22.452_RK*T/(272.55_RK + T))
         H_A = Lw_in
         H_W = -emissivity*sig*(T + 273.15_RK)**4
         H_K = c_k*(state%T_atm - T)
         H_V = c_v*(Vap_atm - e_s)
         Q = state%ice_sw_abs + H_A + H_W + H_K + H_V
         dQ = -4*emissivity*sig*(T + 273.15_RK)**3 - c_k - c_v*e_s*22.452_RK*272.55_RK/(272.55_RK + T)**2
      end subroutine

   end subroutine

   ! Coriolis forces
   subroutine forcing_update_coriolis(self, state)
      implicit none
      class(ForcingModule) :: self
      class(ModelState) :: state
      real(RK) :: cori
      real(RK), dimension(size(state%U)) :: u_temp
      associate (grid=>self%grid, dt=>state%dt, param=>self%param)

         ! Calculate u_taub before changing U resp V
         state%u_taub = sqrt(param%CD*(state%U(1)**2 + state%V(1)**2))

         ! Calculate coriolis parameter based on latitude
         cori = 2.0_RK*7.292e-5_RK*sin(param%Lat*pi/180.0_RK)

         ! Update state based on coriolis parameter
         u_temp = state%U

         state%U(1:grid%ubnd_vol) = state%U(1:grid%ubnd_vol)*cos(Cori*dt) + state%V(1:grid%ubnd_vol)*sin(Cori*dt)
         state%V(1:grid%ubnd_vol) = -u_temp(1:grid%ubnd_vol)*sin(Cori*dt) + state%V(1:grid%ubnd_vol)*cos(Cori*dt)

         return
      end associate
   end subroutine

   subroutine forcing_init_albedo(self, state, sim_cfg)
      implicit none
      class(ForcingModule) :: self
      class(ModelState) :: state
      class(SimConfig) :: sim_cfg

      call init_calendar(sim_cfg%reference_year, state%datum, state%current_year, state%current_month, state%current_day)

      ! Monthly albedo data according to Grishchenko, in Cogley 1979
      if (self%param%Lat > 0)  then ! Northern hemisphere (1.000 if no sun)
         state%albedo_data(9,1:12) = [1.000_RK, 0.301_RK, 0.333_RK, 0.253_RK, 0.167_RK, 0.133_RK, 0.150_RK, 0.226_RK, 0.317_RK, 0.301_RK, 1.000_RK, 1.000_RK]
         state%albedo_data(8,1:12) = [0.301_RK, 0.337_RK, 0.266_RK, 0.178_RK, 0.138_RK, 0.123_RK, 0.132_RK, 0.163_RK, 0.238_RK, 0.329_RK, 0.301_RK, 1.000_RK]
         state%albedo_data(7,1:12) = [0.340_RK, 0.281_RK, 0.185_RK, 0.122_RK, 0.099_RK, 0.095_RK, 0.097_RK, 0.113_RK, 0.163_RK, 0.254_RK, 0.336_RK, 0.325_RK]
         state%albedo_data(6,1:12) = [0.263_RK, 0.193_RK, 0.127_RK, 0.093_RK, 0.080_RK, 0.077_RK, 0.079_RK, 0.088_RK, 0.114_RK, 0.174_RK, 0.249_RK, 0.294_RK]
         state%albedo_data(5,1:12) = [0.178_RK, 0.131_RK, 0.095_RK, 0.077_RK, 0.071_RK, 0.070_RK, 0.070_RK, 0.075_RK, 0.088_RK, 0.120_RK, 0.169_RK, 0.198_RK]
         state%albedo_data(4,1:12) = [0.121_RK, 0.097_RK, 0.078_RK, 0.069_RK, 0.066_RK, 0.065_RK, 0.066_RK, 0.068_RK, 0.075_RK, 0.091_RK, 0.116_RK, 0.132_RK]
         state%albedo_data(3,1:12) = [0.091_RK, 0.079_RK, 0.070_RK, 0.065_RK, 0.064_RK, 0.064_RK, 0.064_RK, 0.064_RK, 0.068_RK, 0.076_RK, 0.089_RK, 0.097_RK]
         state%albedo_data(2,1:12) = [0.076_RK, 0.070_RK, 0.065_RK, 0.063_RK, 0.063_RK, 0.064_RK, 0.063_RK, 0.063_RK, 0.064_RK, 0.069_RK, 0.075_RK, 0.079_RK]
         state%albedo_data(1,1:12) = [0.069_RK, 0.065_RK, 0.063_RK, 0.063_RK, 0.065_RK, 0.066_RK, 0.065_RK, 0.063_RK, 0.063_RK, 0.065_RK, 0.068_RK, 0.070_RK]

         if (self%param%Lat < 10) then
           state%lat_number = 1
         else if (self%param%Lat < 20) then
           state%lat_number = 2
         else if (self%param%Lat < 30) then
           state%lat_number = 3
         else if (self%param%Lat < 40) then
           state%lat_number = 4
         else if (self%param%Lat < 50) then
           state%lat_number = 5
         else if (self%param%Lat < 60) then
           state%lat_number = 6
         else if (self%param%Lat < 70) then
           state%lat_number = 7
         else if (self%param%Lat < 80) then
           state%lat_number = 8
         else
           state%lat_number = 9
         end if

      else  ! Southern hemisphere (1.000 if no sun)
         state%albedo_data(9,1:12) = [0.150_RK, 0.226_RK, 0.317_RK, 0.301_RK, 1.000_RK, 1.000_RK, 1.000_RK, 0.301_RK, 0.333_RK, 0.253_RK, 0.167_RK, 0.133_RK]
         state%albedo_data(8,1:12) = [0.132_RK, 0.163_RK, 0.238_RK, 0.329_RK, 0.301_RK, 1.000_RK, 0.301_RK, 0.337_RK, 0.266_RK, 0.178_RK, 0.138_RK, 0.123_RK]
         state%albedo_data(7,1:12) = [0.097_RK, 0.113_RK, 0.163_RK, 0.254_RK, 0.336_RK, 0.325_RK, 0.340_RK, 0.281_RK, 0.185_RK, 0.122_RK, 0.099_RK, 0.095_RK]
         state%albedo_data(6,1:12) = [0.079_RK, 0.088_RK, 0.114_RK, 0.174_RK, 0.249_RK, 0.294_RK, 0.263_RK, 0.193_RK, 0.127_RK, 0.093_RK, 0.080_RK, 0.077_RK]
         state%albedo_data(5,1:12) = [0.070_RK, 0.075_RK, 0.088_RK, 0.120_RK, 0.169_RK, 0.198_RK, 0.178_RK, 0.131_RK, 0.095_RK, 0.077_RK, 0.071_RK, 0.070_RK]
         state%albedo_data(4,1:12) = [0.066_RK, 0.068_RK, 0.075_RK, 0.091_RK, 0.116_RK, 0.132_RK, 0.121_RK, 0.097_RK, 0.078_RK, 0.069_RK, 0.066_RK, 0.065_RK]
         state%albedo_data(3,1:12) = [0.064_RK, 0.064_RK, 0.068_RK, 0.076_RK, 0.089_RK, 0.097_RK, 0.091_RK, 0.079_RK, 0.070_RK, 0.065_RK, 0.064_RK, 0.064_RK]
         state%albedo_data(2,1:12) = [0.063_RK, 0.063_RK, 0.064_RK, 0.069_RK, 0.075_RK, 0.079_RK, 0.076_RK, 0.070_RK, 0.065_RK, 0.063_RK, 0.063_RK, 0.064_RK]
         state%albedo_data(1,1:12) = [0.065_RK, 0.063_RK, 0.063_RK, 0.065_RK, 0.068_RK, 0.070_RK, 0.069_RK, 0.065_RK, 0.063_RK, 0.063_RK, 0.065_RK, 0.066_RK]

         if (self%param%Lat > -10) then
           state%lat_number = 1
         else if (self%param%Lat > -20) then
           state%lat_number = 2
         else if (self%param%Lat > -30) then
           state%lat_number = 3
         else if (self%param%Lat > -40) then
           state%lat_number = 4
         else if (self%param%Lat > -50) then
           state%lat_number = 5
         else if (self%param%Lat > -60) then
           state%lat_number = 6
         else if (self%param%Lat > -70) then
           state%lat_number = 7
         else if (self%param%Lat > -80) then
           state%lat_number = 8
         else
           state%lat_number = 9
         end if
      end if

   end subroutine

   subroutine forcing_update_albedo(self, state)
      implicit none
      class(ForcingModule) :: self
      class(ModelState) :: state

      ! Local variables
      real(RK) :: albedo_start, albedo_end
      integer :: previous_month, next_month

      ! Determine current calendar day and month
      call update_calendar(state%current_year, state%current_month, state%current_day, state%dt)

      ! Determine albedo as a function of latitude and month according to Grishchenko (in Cogley 1979)
      ! Linear interpolation, assuming that the monthly data is representative of the 15. of each month (also for months with 28, 29 and 31 days)
      ! There is still a small jump in the albedo value when the month changes. Solving this problem would require a more sophisticated interpolation
      ! or even a continuous function. But the jump is very small and occurs during the night, when anyways no sun light is reaching the lake.

      ! If date before 16th of current month
      if (state%current_day < 16) then
         if(state%current_month == 1) then
            previous_month = 12
         else
            previous_month = state%current_month - 1
         end if

         ! Get albedo values for previous and current month
         albedo_start = state%albedo_data(state%lat_number, previous_month)
         albedo_end = state%albedo_data(state%lat_number, state%current_month)

         ! Linear interpolation
         state%albedo_water = albedo_start + (state%current_day + 15) * (albedo_end - albedo_start)/30
      else
         if(state%current_month == 12) then
            next_month = 1
         else
            next_month = state%current_month + 1
         end if

         ! Get albedo values for current and next month
         albedo_start = state%albedo_data(state%lat_number, state%current_month)
         albedo_end = state%albedo_data(state%lat_number, next_month)

         ! Linear interpolation
         state%albedo_water = albedo_start + (state%current_day - 15) * (albedo_end - albedo_start)/30
      end if

   end subroutine

   ! Albedo of black ice, white ice and snow on the ice (IceAlbedoModel):
   ! 0: constants (ice_albedo, snowice_albedo, snow_albedo).
   ! 1: GLM (Hipsey et al. 2019) after Vavrus et al. (1996): albedo by the surface temperature of the cover, linear between
   !    the cold (<= -5 degC) and the melting value; ice thinner than glm_thick_ice darker, albedo_water + 0.44*(h - h_min)**0.28
   !    without temperature dependence; snow thinner than glm_thin_snow blended linearly with the ice albedo.
   ! 2: cold-ice albedo by thickness, min(0.55, 0.85 h**1.5 + 0.15) (Pirazzini et al. 2006, Yang et al. 2012), relaxed
   !    towards 0.10 as the surface temperature approaches the freezing point (FLake, CLM lake model); snow 0.75, snow thinner
   !    than pir_thin_snow blended linearly with the ice albedo.
   ! In models 1 and 2 black and white ice have the same albedo.
   ! Emissivity of the atmosphere for the incoming longwave radiation. Clear sky according to Dilley and O'Brien (1998)
   ! (465 instead of 4650 because Vap_atm is in [hPa]), corrected for clouds depending on ModelConfig.CloudInput:
   ! 0: Crawford and Duchon (1999), eps = (1 - c)*eps_clear + c, with the effective cloudiness c = 1 - solar index
   !    (1 - measured / clear-sky solar radiation), which is how Crawford and Duchon derived it (default)
   ! 1: Unsworth and Monteith (1975), eps = (1 - 0.84*c)*eps_clear + 0.84*c, with the observed (or modelled) cloud cover c
   pure real(RK) function atmospheric_emissivity(T_atm, Vap_atm, cloud, cloud_input) result(emiss)
      real(RK), intent(in) :: T_atm, Vap_atm, cloud
      integer, intent(in) :: cloud_input
      real(RK) :: H_clear
      ! Clear-sky longwave radiation [W/m2]; the order of the operations below keeps option 0 bit-identical to the former code
      H_clear = 59.38_RK + 113.7_RK*((T_atm + 273.15_RK)/273.16_RK)**6 + 96.96_RK*sqrt(465*Vap_atm/(T_atm + 273.15_RK)*0.04_RK)
      if (cloud_input == 1) then
         emiss = (1 - 0.84_RK*cloud)*H_clear/sig/(T_atm + 273.15_RK)**4 + 0.84_RK*cloud
      else
         emiss = (1 - cloud)*H_clear/sig/(T_atm + 273.15_RK)**4 + cloud
      end if
   end function

   subroutine cover_albedos(model, state, a_black, a_white, a_snow)
      implicit none
      integer, intent(in) :: model
      class(ModelState), intent(in) :: state
      real(RK), intent(out) :: a_black, a_white, a_snow
      real(RK) :: h_ice, T_ice, a_ice, f_cold

      a_black = ice_albedo
      a_white = snowice_albedo
      a_snow = snow_albedo
      h_ice = state%black_ice_h + state%white_ice_h
      T_ice = min(state%ice_temp, 0.0_RK)
      if (model == 1) then
         if (h_ice > glm_thick_ice) then
            a_ice = glm_ice_albedo_melt + (glm_ice_albedo_cold - glm_ice_albedo_melt)*min(-T_ice/5.0_RK, 1.0_RK)
         else
            a_ice = state%albedo_water + 0.44_RK*max(h_ice - glm_min_ice_h, 0.0_RK)**0.28_RK
         end if
         a_black = a_ice
         a_white = a_ice
         a_snow = glm_snow_albedo_melt + (glm_snow_albedo_cold - glm_snow_albedo_melt)*min(-T_ice/5.0_RK, 1.0_RK)
         if (state%snow_h < glm_thin_snow) a_snow = a_snow - (glm_thin_snow - state%snow_h)/glm_thin_snow*(a_snow - a_ice)
      else if (model == 2) then
         ! Weight of the cold-ice albedo, 1 - exp(-c*(T_f - T)/T_f) (FLake, CLM lake model)
         f_cold = 1.0_RK - exp(-flake_c_albice*(-T_ice)/flake_T_f)
         a_ice = min(pir_ice_albedo_max, 0.85_RK*h_ice**1.5_RK + 0.15_RK)
         a_ice = flake_albedo_blueice + (a_ice - flake_albedo_blueice)*f_cold
         a_black = a_ice
         a_white = a_ice
         a_snow = pir_snow_albedo
         if (state%snow_h < pir_thin_snow) a_snow = a_ice + state%snow_h/pir_thin_snow*(pir_snow_albedo - a_ice)
      end if
   end subroutine

end module strat_forcing

