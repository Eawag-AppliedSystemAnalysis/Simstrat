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
!     |  Simstrat - Ice module
!<    +---------------------------------------------------------------+

! References:
! ------ !
! Leppäranta, M. (2009). Modelling the formation and decay of lake ice. In G. George (Ed.), The Impact of Climate Change
! on European Lakes (pp. 63–83). Springer. https://doi.org/10.1007/978-90-481-2945-4_5
! Leppäranta, M. (2014). Freezing of lakes and the evolution of their ice cover. Springer. ISBN 978-3-642-29080-0
! ------ !
! Saloranta, T. M., & Andersen, T. (2007).
! MyLake—A multi-year lake simulation model code suitable for uncertainty and sensitivity analysis simulations.
! Ecological Modelling, 207(1), 45–60.
! ------ !
! Yen (1981)
! Review of thermal properties of snow, ice and sea ice
! ------ !
! Saloranta, T. M. (2000).
! Modeling the evolution of snow, snow ice and ice in the Baltic Sea. Tellus A, 52(1), 93–108.
!--------------------------------------------------
! Ice module constructed in 2018 by:
! Dr. Love Råman Vinnå
! Department Surface Waters Research & Management
! Eawag, Seestrase 79, 6047 Kastanienbaum, Switzerland
!
! Revised 2026 (energy-conserving thermodynamics after Leppäranta 2014, see doc/developer/ice_model.md):
! - the surface energy balance of the cover (strat_forcing, ice_surface_balance) gives the surface temperature, the heat
!   conducted through ice and snow (growth at the ice bottom) and the energy for melting at the surface, at all air
!   temperatures (before: growth from the air temperature with the MyLake/Stefan law, melting only with T_air > T_f)
! - the ice bottom exchanges heat with the top water cell at every time step: the top cell is kept at the freezing
!   point and its heat content above (below) it melts (freezes) ice
! - layers: snow (top), snow ice (white ice, from flooded snow), ice (black ice, grows at the bottom); melting from
!   above removes snow, snow ice, ice; melting from below removes ice, snow ice, snow
! - energy that is left when the cover has melted, and the latent heat for melting snow that falls into the water at
!   ice-off, are applied to the top water cell (before: added to state%heat after the temperature update, i.e. lost)
module strat_ice
   use strat_forcing
   use strat_consts
   use strat_simdata
   use strat_grid
   implicit none
   private

   ! Common Types
   type, public :: IceModule
      class(ModelConfig), pointer :: model_cfg
      class(ModelParam), pointer :: model_param
      class(StaggeredGrid), pointer :: grid

   contains
      ! To initialize and run the ice module with subroutines
      procedure, pass :: init => ice_module_init
      procedure, pass :: update => ice_module_update

      ! The model itself
      procedure, pass :: do_snow_build          => snow_build
      procedure, pass :: do_snow_compaction     => snow_compaction
      procedure, pass :: do_snow_ice_formation  => snow_ice_formation

   end type

contains

   ! Initiate ice model
   subroutine ice_module_init(self, state, model_cfg, model_param, grid)
      implicit none
      class(IceModule) :: self
      class(ModelState) :: state
      class(ModelConfig), target :: model_cfg
      class(ModelParam), target :: model_param
      class(StaggeredGrid), target :: grid

      self%model_cfg => model_cfg
      self%model_param => model_param
      self%grid => grid

      if (self%model_cfg%ice_model == 1) then
         state%white_ice_h = model_param%w_ice_ini
         state%black_ice_h = model_param%b_ice_ini
         state%snow_h = model_param%snow_ini
         state%total_ice_h = state%white_ice_h + state%black_ice_h
         if (state%total_ice_h == 0) state%snow_h = 0
      end if

   end subroutine

   ! Subroutine ice_module_update (after the temperature update; the fluxes of the snow/ice cover come from strat_forcing
   ! at the beginning of the time step)
   subroutine ice_module_update(self, state, param)
      implicit none
      class(IceModule)  :: self
      class(ModelState) :: state
      class(ModelParam) :: param
      real(RK) :: E_cell, E, f_area
      integer :: top

      top = self%grid%ubnd_vol
      ! Heat content per m2 of lake surface of the top water cell per K [J m-2 K-1]: the cell volume is h*(Az_top + Az_bottom)/2
      ! (same area factor as for the surface heat flux in strat_temp)
      f_area = (self%grid%Az(self%grid%ubnd_fce) + self%grid%Az(self%grid%ubnd_fce - 1))/(2*self%grid%Az(self%grid%ubnd_fce))
      E_cell = cp*rho_0*self%grid%h(top)*f_area

      if (state%black_ice_h + state%white_ice_h == 0) then
         !-------------------
         ! Open water: ice forms when the top cell is cooled below the freezing point
         !-------------------
         if (state%T(top) < param%freez_temp) then
            state%black_ice_h = (param%freez_temp - state%T(top))*E_cell/(l_h*ice_dens)
            state%T(top) = param%freez_temp
            state%ice_temp = param%freez_temp
            state%snow_h = 0
            state%snow_dens = rho_s_0
         end if
      else
         !-------------------
         ! Ice cover
         !-------------------
         ! Snowfall onto the ice (rain is not considered)
         if (self%model_cfg%snow_model == 1) then
            if (param%snow_temp >= state%T_atm .and. state%precip > 0) call self%do_snow_build(state)
            if (state%snow_h > 0) call self%do_snow_compaction(state)
         end if

         ! Melting at the surface (energy surplus of the surface energy balance, strat_forcing): snow, snow ice, ice
         E = state%ice_melt_flux*state%dt
         if (E > 0) call melt_layers(E, state%snow_h, state%white_ice_h, state%black_ice_h, state%snow_dens)

         ! Snow ice formation by flooding when the snow load exceeds the buoyancy of the ice (not while the surface melts);
         ! the latent heat of the flooding water that freezes is conducted to the surface instead of the heat from the
         ! ice bottom (less growth at the bottom)
         if (self%model_cfg%snow_model == 1 .and. state%snow_h > 0 .and. state%black_ice_h + state%white_ice_h > 0 &
             .and. state%ice_melt_flux == 0) call self%do_snow_ice_formation(state, E)

         ! Ice bottom: heat conducted to the surface freezes water, the heat content of the top water cell above the
         ! freezing point melts ice (the top cell is kept at the freezing point under the ice)
         if (state%black_ice_h + state%white_ice_h > 0) then
            E = E + (state%T(top) - param%freez_temp)*E_cell - state%ice_cond_flux*state%dt
            state%T(top) = param%freez_temp
            if (E < 0) then
               state%black_ice_h = state%black_ice_h - E/(l_h*ice_dens)
               E = 0
            else if (E > 0) then
               call melt_layers(E, state%black_ice_h, state%white_ice_h, state%snow_h, state%snow_dens, from_below=.true.)
            end if
         end if

         if (state%black_ice_h + state%white_ice_h == 0) then
            ! Ice-off: remaining snow falls into the water and takes the latent heat for melting from it
            E = E - l_h*state%snow_dens*state%snow_h
            state%snow_h = 0
            state%snow_dens = rho_s_0
            ! Energy left after melting the whole cover warms (snow: cools) the top water cell
            state%T(top) = state%T(top) + E/E_cell
            state%ice_temp = param%freez_temp
         end if
      end if

      ! Update total ice thickness
      state%total_ice_h = state%white_ice_h + state%black_ice_h

   end subroutine

   ! Melt the layers h1, h2, h3 (in this order) with the energy E [J m-2]; on return, E is the energy left when all layers
   ! have melted. Densities: from above snow (rho_snow), snow ice, ice; from below ice, snow ice, snow.
   subroutine melt_layers(E, h1, h2, h3, rho_snow, from_below)
      implicit none
      real(RK), intent(inout) :: E, h1, h2, h3
      real(RK), intent(in) :: rho_snow
      logical, intent(in), optional :: from_below
      real(RK) :: rho(3)
      logical :: below

      below = .false.
      if (present(from_below)) below = from_below
      if (below) then
         rho = [ice_dens, snowice_dens, rho_snow]
      else
         rho = [rho_snow, snowice_dens, ice_dens]
      end if
      call melt_one(E, h1, rho(1))
      call melt_one(E, h2, rho(2))
      call melt_one(E, h3, rho(3))

   contains

      subroutine melt_one(E, h, dens)
         real(RK), intent(inout) :: E, h
         real(RK), intent(in) :: dens
         real(RK) :: E_layer
         if (E <= 0 .or. h <= 0) return
         E_layer = l_h*dens*h
         if (E >= E_layer) then
            E = E - E_layer
            h = 0
         else
            h = h - E/(l_h*dens)
            E = 0
         end if
      end subroutine

   end subroutine

   ! Snow layer build-up
   subroutine snow_build(self, state)
      implicit none
      class(IceModule) :: self
      class(ModelState) :: state
      real(RK) :: snow_h_new

      ! New snow height (precipitation in m/h water equivalent)
      snow_h_new = (state%precip/3600)*state%dt*(rho_0/rho_s_0)

      ! Combine the old and the new snow layer (mass-weighted density)
      state%snow_dens = (state%snow_dens*state%snow_h + rho_s_0*snow_h_new)/(state%snow_h + snow_h_new)
      state%snow_h = state%snow_h + snow_h_new

   end subroutine

   ! Compaction of the snow layer under its own weight, Yen (1981) eq. 7: d(rho)/dt = C1*W*rho*exp(-C2*rho) with the load
   ! W [m water equivalent] in the middle of the layer (half of the snow water equivalent); the snow mass is conserved
   ! (before: only the load of the new snow, only during snowfall)
   subroutine snow_compaction(self, state)
      implicit none
      class(IceModule) :: self
      class(ModelState) :: state
      real(RK) :: Ws, dens_new

      Ws = 0.5_RK*state%snow_h*state%snow_dens/rho_0
      dens_new = min(state%snow_dens + state%snow_dens*C01*Ws*exp(-C02*state%snow_dens)*state%dt, rho_s_max)
      if (dens_new > state%snow_dens) then
         state%snow_h = state%snow_h*state%snow_dens/dens_new
         state%snow_dens = dens_new
      end if

   end subroutine

   ! Snow ice formation, if the weight of the snow exceeds the buoyancy of the ice (Saloranta 2000): the flooded snow
   ! (the part of the snow mass above the buoyancy limit) becomes snow ice of the same thickness. The latent heat released
   ! by the freezing flooding water (snow ice density minus snow density) is added to E [J m-2], the energy at the ice bottom.
   subroutine snow_ice_formation(self, state, E)
      implicit none
      class(IceModule) :: self
      class(ModelState) :: state
      real(RK), intent(inout) :: E
      real(RK) :: snow_weight, buoyancy_ice, dh

      snow_weight = state%snow_h*state%snow_dens ! [kg m-2]
      buoyancy_ice = state%black_ice_h*(rho_0 - ice_dens) + state%white_ice_h*(rho_0 - snowice_dens) ! [kg m-2]
      if (snow_weight > buoyancy_ice) then
         dh = min((snow_weight - buoyancy_ice)/state%snow_dens, state%snow_h)
         state%snow_h = state%snow_h - dh
         state%white_ice_h = state%white_ice_h + dh
         E = E + l_h*max(snowice_dens - state%snow_dens, 0.0_RK)*dh
      end if

   end subroutine

end module
