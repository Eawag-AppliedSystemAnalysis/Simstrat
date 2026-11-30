# Ice and snow model (ModelConfig.IceModel = 1, SnowModel = 1)

Revision of November 2026 (branch `ice-model`, based on `sediment-heat-88`). The structure of the original model
(Love Råman Vinnå 2018: snow, snow ice, black ice; surface fluxes after Leppäranta 2009/2014; snow density and
snow ice formation after Yen 1981 and Saloranta 2000) is kept. The thermodynamics is now that of Leppäranta (2014,
Ch. 6): a quasi-steady ("zero-layer") ice/snow cover whose surface temperature follows from the surface energy
balance. Input files, parameters and the snapshot format are unchanged.

## 1. Problems of the previous version

| # | Problem | Effect | Status |
|---|---------|--------|--------|
| P1 | Energy left after the cover melted (and the melt of snow at ice-off) was added to `state%heat` **after** the temperature update; the next forcing update overwrote it (code review A1). | Energy lost at every ice-off; water under the last ice set to the freezing point without heat. | Fixed: applied to the top water cell in `strat_ice`. |
| P2 | With only white ice left and T_air <= T_f, `ice_formation` took the "first ice" branch: top cell set to T_f, negative black ice thickness whose energy was lost (A1b). In cold air the water under the ice was set to T_f at every time step: an artificial heat sink. | Water under the ice lost heat; white ice could not grow at the bottom. | Fixed: one bottom energy balance for any cover (growth creates black ice under white ice). |
| P3 | Heat from the water melted the ice from below only when T_air > T_f; otherwise the top cell was set to T_f and its heat discarded (A1b). | Heat sink under the ice in winter; ice too thick in spring. | Fixed: top cell kept at T_f at every time step under ice, its heat content above T_f melts ice (below: freezes). |
| P4 | Sign of the snow melt at ice-off: melting the remaining snow took energy from... nobody; it was **added** to the water (A1c). | (Lost through P1.) | Fixed: latent heat taken from the top water cell. |
| P5 | Ice growth from the air temperature only (MyLake/Stefan law with an empirical insulation factor P = max(k_i h_s/(k_s h_i), 1/(10 h_i))); white ice did not insulate; with T_air <= T_f all surface fluxes were set to 0 and the absorbed shortwave radiation (`heat_ice`, `heat_snow`) was not used. | Growth independent of radiation, wind and humidity; no melting on sunny days below 0 °C. | Replaced: surface temperature from the energy balance, growth = conduction - heat from the water (Leppäranta 2014, Eq. 6.3-6.6), white ice and snow (density-dependent conductivity, Yen 1981) insulate. |
| P6 | Melting from above only when T_air > T_f, and the net flux was clipped at >= 0. | Late melt at high altitude: Lioson kept ice through the summer in 10 of 45 years. | Fixed: melting whenever the energy balance at the melting point is positive. |
| P7 | Latent heat flux over ice used `(l_h + l_e)` with `l_e = 0`, i.e. the latent heat of **melting** (3.34e5 J/kg) instead of sublimation (2.83e6 J/kg), and a fixed saturation humidity at 0 °C. | Latent heat flux 8.5 times too small. | Fixed: latent heat of sublimation, saturation vapour pressure over ice at the surface temperature (Magnus). |
| P8 | Snow emissivity 5e-4·rho + 0.675 (0.80-0.90), incoming longwave not multiplied by the emissivity (FINDINGS §10.1). | Snow gained 30-80 W/m2 too much. | Fixed: emissivity 0.98 (Warren 1982), absorbed incoming longwave = emissivity × incoming. |
| P9 | Incoming longwave over ice from a different formula (Leppäranta 2009, without `p_lw`) than over open water (Dilley and O'Brien 1998 + Crawford and Duchon 1999, × `p_lw`) (§10.4). | Jump in the atmospheric longwave at ice-on/off; calibrated `p_lw` not applied in winter. | Fixed: same incoming longwave as over water (also measured longwave in forcing mode 5), × `p_lw`. |
| P10 | All shortwave transmitted through the cover with the PAR attenuation (`lambda_ice` = 1 m-1 for the whole spectrum); the beta_sol (UV/NIR) part of the transmitted light went into the top water cell (§10.2). | Too much heat into the water, too little for melting the cover. | Fixed: UV/NIR part absorbed by the cover; only the PAR part is attenuated (Leppäranta 2014, Eq. 6.12) and enters the water. |
| P11 | `snow_temp` was both the rain/snow threshold and the snow melt threshold (§10.5). | Calibrated `snow_temp` controlled melting. | Fixed: only the rain/snow threshold; melting from the energy balance. |
| P12 | Snow compaction (Yen 1981) only during snowfall and only with the load of the new snow. | Snow density stayed near 250 kg/m3. | Fixed: compaction at every time step with the load in the middle of the snow layer. |
| P13 | Snow ice formation (flooding) only in cold air; the latent heat of the freezing flood water was not accounted for. | Ice from lake water without energy. | Fixed: at every time step without surface melt; the latent heat reduces the growth at the ice bottom. |
| P14 | Heat content of the top cell computed with the cell height only (`cp·rho·h`), without the area factor used for the surface flux in `strat_temp`. | Small energy error in lakes with a strongly sloping shore. | Fixed: `cp·rho·h·(A_top + A_bottom)/(2 A_top)`. |
| P15 | (Revision itself, found 30.11.2026) The turbulent heat fluxes at the ice surface used the wind scaled with the calibrated `f_wind` (0.1-0.3 in many small lakes). | Too little heat from warm air: ice too thick and too long (Bichelsee 0.38 m, ice-off day 85 vs 64; PEST stuck). Over open water, free convection keeps the winter fluxes nearly independent of `f_wind`. | Fixed: measured wind (`uv10/f_wind`) for the ice surface fluxes; `f_wind` only for wind stress and mixing. |

Remaining simplifications (not changed, part of the approach):

- Quasi-steady cover: no heat capacity of ice and snow (the "cold content" of 0.5 m of ice at -5 °C equals the melt of ~1 cm of ice).
- The heat content of the top water cell is exchanged with the ice instantly (no under-ice boundary layer); the heat flux from the water is whatever the k-epsilon model delivers to the top cell.
- Constant albedos (snow 0.7, snow ice 0.35, ice 0.25), no ageing of snow; constant attenuation coefficients.
- Rain on snow/ice and snow falling into open water are not considered (no mass or latent heat), meltwater leaves the cover at 0 °C.
  (Tested 29.11.2026: removing the latent heat of snow falling into open water from the surface water changed the Joux ice-on by
  at most 1-3 days and did not produce the missed ice winters; RMSE 0.880 -> 0.895 after recalibration. Not included.)
- Ice forms only when the whole top cell (typically 0.3-0.5 m) is cooled to the freezing point.
- No wind stress under ice; the wind still drives the sensible and latent heat flux at the ice surface.

## 2. Model (revised)

Layers from top: snow (h_s, density rho_s), snow ice (white ice, h_w), ice (black ice, h_b).

**Forcing (`strat_forcing`, `ice_surface_balance`)**, at the beginning of each time step, with ice:

- Shortwave: F = Q_sw (1 - albedo) p_sw_ice; transmitted to the water (PAR only):
  `rad0 = F (1 - beta_sol) exp(-lambda_s h_s - lambda_w h_w - lambda_b h_b)`, `rad0_nir = 0`;
  absorbed by the cover: `F - rad0`.
- Longwave: `eps L_in p_lw - eps sigma T0^4` (eps = 0.98 for snow and ice, L_in as over open water).
- Sensible/latent: `rho_a c_a C_H U (T_a - T0)`, `rho_a L_s C_E U (q_a - q_s,ice(T0))`, C_H = C_E = 1.5e-3, U = measured wind at 10 m (without f_wind, P15).
- Conduction: `(T_f - T0)/R`, `R = (h_b + h_w)/k_ice + h_s/k_snow`, `k_snow = k_ice (rho_s/1000)^1.885`.
- Balance `Q0(T0) + (T_f - T0)/R = 0`, solved by a safeguarded Newton iteration. If Q0(T_f) >= 0, T0 = T_f and
  Q0(T_f) is the melt flux at the surface (`ice_melt_flux`); otherwise the conduction flux `ice_cond_flux` grows ice.
- No heat flux at the water surface (`heat = 0`), no wind stress.

**Ice module (`strat_ice`)**, after the temperature update:

1. Open water: if the top cell is below the freezing point, its heat deficit forms black ice and the cell is set to T_f.
2. Snowfall (T_air <= snow_temp), compaction.
3. Surface melt with `ice_melt_flux`: snow, snow ice, ice.
4. Snow ice formation by flooding (snow load > buoyancy), latent heat of the flood water to the bottom balance.
5. Bottom: `E = (T_top - T_f) c_p rho V_top/A - ice_cond_flux dt`; E < 0 grows black ice, E > 0 melts ice, snow ice, snow;
   the top cell is set to T_f.
6. Ice-off: remaining snow melts with heat from the top cell; energy left over warms the top cell.

The energy of the cover is closed: every flux either changes the thickness of a layer or the temperature of the top cell.

## 3. Tests (29.11.2026)

Setup as in operations: topographic shading, sediment heat (SedimentHeat = 1), beta_sol 0.55, observations with sampling
times; reference = calibration `simstrat_305_much_improved2_sedheat_shading_improved` (old ice model). New model with the
old parameters ("new, old par.") and recalibrated with calibrate_local.py --setup improved --multistart auto ("new, cal.").

RMSE overall / surface / bottom [°C]:

| Lake | old | new, old par. | new, cal. | parameters new, cal. (a_seiche, f_wind, p_lw, snow_temp) |
|------|-----|---------------|-----------|------|
| Joux | 0.857 / 0.830 / 0.896 | 0.884 / 0.925 / 0.953 | 0.880 / 0.876 / 0.912 | 0.0067, 0.99, 0.93, 0.5 |
| Klöntalersee | 1.742 / 2.718 / 2.447 | 1.722 / 2.821 / 2.130 | 1.796 / 2.710 / 2.401 | 0.0098, 0.79, 0.94, 1.07 |
| Lioson | 1.763 / 2.447 / 0.038 | 1.835 / 1.817 / 0.394 | 1.587 / 2.597 / 0.433 | 0.022, 0.18, 0.80, 6.7 |

Ice, Joux (observed ice-on/off 2010-2017, D. Meylan): ice-off bias / MAE old -10 / 13 d, new old par. +1 / 7 d,
new cal. -2 / 5 d; ice-on 13-14 d too early in all versions; winter 2014/15 (observed ice) missed and 2013/14 (no ice)
with a few days of ice in all versions -> ice onset depends on the open-water cooling, not on the ice module.

Ice, Lioson (no ice observations; open water in all June profiles, e.g. 4.4 °C on 12 June 2002, 5.0 °C on 19 June 1990,
i.e. ice-off around early/mid June): median ice-off old day 167 with ice into July in 12 of 44 years (old parameters with
snow_temp 9.1 as melt threshold); new with old parameters day 159, 2 years; new recalibrated day 174, 15 years. The
recalibration again delays the ice-off (snow_temp 6.7 as rain/snow threshold, p_lw at the lower bound, f_wind 0.18) to
compensate the summer bias (July -2.1 °C, August +1.8 °C), most likely the missing cold meltwater inflow. The
temperature RMSE alone does not constrain the ice at Lioson.

Klöntalersee: ice-off median day 98 (old), 114 (new, old par.), 108 (new, cal.); the spring cold bias (April -6 °C,
May -4 °C) is the same in all versions.

Ice-free lake (Murten, 1500 days): output identical to the old build.
