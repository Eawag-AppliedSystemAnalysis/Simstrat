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
!     |  Model constants
!<    +---------------------------------------------------------------+
  module strat_consts
     use strat_kinds
     implicit none

    ! *** General constants ***
     real(RK), parameter     :: pi = 4.0_RK*DATAN(1.0_RK) ! pi [-] (Proper way to calculate PI up to machine precision)
     real(RK), parameter     :: rho_air = 1.2_RK ! density of air [kg/m3]
     real(RK), parameter     :: g = 9.81_RK ! Earth gravitational acceleration [m/s2]
     real(RK), parameter     :: kappa = 0.41_RK ! Von Karman constant [-]
     real(RK), parameter     :: K_s = 0.05_RK ! Bottom roughness [m]
     real(RK), parameter     :: z0 = 0.5_RK ! Surface roughness [m]

    ! *** Constants for freshwater ***
     real(RK), parameter     :: rho_0 = 1000.0_RK ! Mean freshwater density (seawater: 1023) [kg/m3]
     real(RK), parameter     :: cp = 4182_RK ! Mean freshwater heat capacity (seawater: 3992) [J/kg/K]
     real(RK), parameter     :: cp_air = 1005_RK ! Mean air heat capacity [J/kg/K]

    ! *** Further parameters controlling water dynamic ***
     real(RK), parameter     :: Prndtl = 0.8_RK ! Turbulent Prandtl number
     real(RK), parameter     :: k_min = 1.0e-12_RK ! Min value allowed for turbulent kinetic energy
     real(RK), parameter     :: eps_min = 1.0e-15_RK ! Min value allowed for TKE dissipation
     real(RK), parameter     :: avh_min = 1.0e-8_RK ! Min value allowed for turbulent viscosity at boundaries

    ! *** Ice Parameters (strat_ice, ModelConfig.IceModel = 1)
     real(RK), parameter     :: k_ice = 2.22_RK ! Thermal conductivity of ice at 0 °C [W/m/K] (also used for snow ice)
     ! Thermal conductivity of snow: k_ice*(rho_snow/1000)**1.885 [W/m/K] (Yen 1981; 0.16 at 250 kg/m3, 0.48 at 450 kg/m3), in strat_forcing
     real(RK), parameter     :: k_snow_exp = 1.885_RK ! Exponent of the snow conductivity (Yen 1981)
     real(RK), parameter     :: l_h = 3.34e+5_RK! Latent heat of melting, [J kg-1]
     real(RK), parameter     :: l_s = 2.834e+6_RK ! Latent heat of sublimation (melting + evaporation) [J kg-1]
     real(RK), parameter     :: ice_dens = 916.2_RK !ice density kg m-3
     real(RK), parameter     :: snowice_dens = 875_RK !snow ice density  [kg m-3] Saloranta 2000
     real(RK), parameter     :: rho_s_0 = 250_RK ! New snowfall density [kg/m3]
     real(RK), parameter     :: rho_s_max = 450_RK ! maximum (wet) snow dens [kg/m3]
     real(RK), parameter     :: emiss_water = 0.97_RK ! Emissivity water
     real(RK), parameter     :: emiss_ice = 0.98_RK   ! Emissivity ice and snow ice
     real(RK), parameter     :: emiss_snow = 0.98_RK  ! Emissivity snow (0.97-0.99, Warren 1982; independent of the density)
     real(RK), parameter     :: C01 = 5.8_RK / 3600_RK ! snow compresion in [m^-1 sec^-1] to match model timestep, initaly [m/h], from Yen (1981) page 5, C1 range [2.6 to 9.0] 
     real(RK), parameter     :: C02 = 21.0_RK / 1000_RK !snow compresion in [m^3/kg] initaly [m^3/Mg], from Yen (1981) page 5
     real(RK), parameter     :: Hk_CH = 1.5e-3_RK !convectiv bulk exchange coefficient, Matti Leppäranta 2009 and Gill 1982
     real(RK), parameter     :: Hv_CE = 1.5e-3_RK !latent bulk exchange coefficient, Matti Leppäranta 2009 and Gill 1982
     ! Attenuation of the PAR part (fraction 1 - beta_sol) of the shortwave radiation in snow, snow ice and ice (Leppäranta 2014,
     ! Eq. 6.12); the UV and NIR part (fraction beta_sol) is absorbed at the surface of the snow/ice cover
     real(RK), parameter     :: lambda_snow = 24_RK ! lambda (light absorption) snow [m-1]
     real(RK), parameter     :: lambda_snowice = 3_RK ! lambda (light absorption) white ice [m-1]
     real(RK), parameter     :: lambda_ice = 1_RK ! lambda (light absorption) black ice [m-1]
     real(RK), parameter     :: ice_albedo = 0.25_RK ! Albedo black ice
     real(RK), parameter     :: snowice_albedo = 0.35_RK ! Albedo white ice
     real(RK), parameter     :: snow_albedo = 0.7_RK ! Albedo snow
     ! Albedo by surface temperature and ice thickness (IceAlbedoModel = 1), as in GLM (Hipsey et al. 2019) after Vavrus et al.
     ! (1996): cold (<= -5 degC) and melting (0 degC) values, linear in between; thin ice darker
     real(RK), parameter     :: glm_ice_albedo_cold = 0.60_RK ! Thick ice at <= -5 degC
     real(RK), parameter     :: glm_ice_albedo_melt = 0.44_RK ! Thick ice at 0 degC
     real(RK), parameter     :: glm_snow_albedo_cold = 0.70_RK ! Snow at <= -5 degC
     real(RK), parameter     :: glm_snow_albedo_melt = 0.50_RK ! Snow at 0 degC
     real(RK), parameter     :: glm_thick_ice = 0.55_RK ! Ice thicker than this uses the temperature dependence [m]
     real(RK), parameter     :: glm_min_ice_h = 0.05_RK ! Minimum ice thickness in the thin-ice albedo [m]
     real(RK), parameter     :: glm_thin_snow = 0.1_RK ! Snow thinner than this is blended with the ice albedo [m]
     ! Albedo by ice thickness (Pirazzini et al. 2006, as in Yang et al. 2012) and surface temperature (FLake, Mironov and
     ! Ritter 2004, Mironov et al. 2010; CLM lake model, Subin et al. 2012) (IceAlbedoModel = 2):
     ! cold ice min(0.55, 0.85 h**1.5 + 0.15), relaxed towards the melting-ice albedo as
     ! albedo = a_melt + (a_cold - a_melt)*(1 - exp(-c*(T_f - T)/T_f)), T in K; snow 0.75, blended with the ice below 0.1 m
     real(RK), parameter     :: pir_ice_albedo_max = 0.55_RK ! Albedo of thick cold ice
     real(RK), parameter     :: pir_snow_albedo = 0.75_RK ! Albedo of snow thicker than pir_thin_snow
     real(RK), parameter     :: pir_thin_snow = 0.1_RK ! Snow thinner than this is blended with the ice albedo [m]
     real(RK), parameter     :: flake_albedo_blueice = 0.10_RK ! albedo_blueice_ref (melting ice)
     real(RK), parameter     :: flake_c_albice = 95.6_RK ! c_albice_MR
     real(RK), parameter     :: flake_T_f = 273.15_RK ! Freezing point in the formula [K]

    ! *** Parameters for k-eps model ***
     real(RK), parameter     :: ce1 = 1.44_RK
     real(RK), parameter     :: ce2 = 1.92_RK
     real(RK), parameter     :: ce3 = -0.4_RK
     real(RK), parameter     :: sig_k = 1.0_RK
     real(RK)                :: sig_e = 1.3_RK
     real(RK), parameter     :: cmue = 0.09_RK
     real(RK), parameter     :: r_a = 0.03_RK ! Ratio of reflected to total long-wave iradiance
     real(RK), parameter     :: B0 = 0.61_RK ! Bowen coefficient at the reference pressure p_ref_bowen [hPa/K] (Bowen 1926)
     real(RK), parameter     :: p_ref_bowen = 1000.0_RK ! Reference air pressure of B0 [hPa]
     real(RK), parameter     :: z0_water = 2e-4_RK ! Roughness length of the lake surface for the wind profile [m]
     real(RK), parameter     :: absorb_nir = 4.0_RK ! Absorption coefficient of the UV/NIR part (fraction beta_sol) of the shortwave radiation [m-1]
                                                    ! (same fraction absorbed in the top 0.5 m as the UV/NIR part of the solar spectrum)
     ! *** Sediment heat model (strat_sediment, ModelConfig.SedimentHeat = 1): water-saturated fine sediment ***
     real(RK), parameter     :: lambda_sed = 1.2_RK ! Thermal conductivity of the sediment [W/m/K]
     real(RK), parameter     :: rhoc_sed = 3.0e6_RK ! Volumetric heat capacity of the sediment [J/m3/K]
     integer, parameter      :: n_sed = 10 ! Number of sediment layers (thickness 0.02 m at the top, x1.8 per layer, 8.9 m in total)
     real(RK), parameter     :: dz_sed_top = 0.02_RK ! Thickness of the top sediment layer [m]
     real(RK), parameter     :: dz_sed_factor = 1.8_RK ! Thickness ratio of successive sediment layers
     real(RK), parameter     :: seconds_per_year = 365.25_RK*86400 ! [s]
     real(RK), parameter     :: dt_sed = 3600.0_RK ! Time step of the sediment model [s] (multiple of the model time step, at least one)
     real(RK), parameter     :: sig = 5.67e-8_RK ! Stefan-Boltzmann constant [W/m2/K4]

     ! *** Parameters for MY model  ***
     real(RK), parameter     :: a1 = 0.92_RK
     real(RK), parameter     :: a2 = 0.74_RK
     real(RK), parameter     :: b1 = 16.6_RK
     real(RK), parameter     :: b2 = 10.1_RK
     real(RK), parameter     :: c1 = 0.08_RK
     real(RK), parameter     :: e1 = 1.8_RK
     real(RK), parameter     :: e2 = 1.33_RK
     real(RK), parameter     :: sl = 0.2_RK

  end module strat_consts
