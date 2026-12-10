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
| P16 | (Revision itself, found 01.12.2026) The heat conducted through the cover was computed as `(T_f - T0)/R`, which amplifies the remaining error of the iterated surface temperature T0 (~1e-5 K) by 1/R. | Ice of ~1e-14 m (top cell cooled to just below the freezing point, or a rounding residue after melting) gave ~1e10 W/m2 and 450 m of black ice in one time step (Schliersee, start 13 Jan 2006); the calibration stalled at the start values. | Fixed: conducted heat = heat lost at the surface, `-Q_0(T0)` (identical at the solution, bounded for any thickness). Joux, Lioson, Hugiweiher, Hasensee Ost unchanged, Bichelsee RMSE +0.003. |

Remaining simplifications (not changed, part of the approach):

- Quasi-steady cover: no heat capacity of ice and snow (the "cold content" of 0.5 m of ice at -5 °C equals the melt of ~1 cm of ice;
  tested 10.12.2026, ice-off < 1 d later, see Section 5.3).
- The heat content of the top water cell is exchanged with the ice instantly (no under-ice boundary layer); the heat flux from the water is whatever the k-epsilon model delivers to the top cell.
- Constant albedos by default (snow 0.7, snow ice 0.35, ice 0.25); optional albedo by thickness and surface temperature
  (`IceAlbedoModel`, Section 2); no ageing of snow; constant attenuation coefficients.
- Rain on snow/ice and snow falling into open water are not considered (no mass or latent heat), meltwater leaves the cover at 0 °C.
  (Tested 29.11.2026: removing the latent heat of snow falling into open water from the surface water changed the Joux ice-on by
  at most 1-3 days and did not produce the missed ice winters; RMSE 0.880 -> 0.895 after recalibration. Not included.)
- Ice forms only when the whole top cell (typically 0.3-0.5 m) is cooled to the freezing point.
- No wind stress under ice; the wind still drives the sensible and latent heat flux at the ice surface.

## 2. Model (revised)

Layers from top: snow (h_s, density rho_s), snow ice (white ice, h_w), ice (black ice, h_b).

**Forcing (`strat_forcing`, `ice_surface_balance`)**, at the beginning of each time step, with ice:

- Albedo (`cover_albedos`, `ModelConfig.IceAlbedoModel`, optional, default 0):
  - 0: constant, black ice 0.25, white ice 0.35, snow 0.70.
  - 1: GLM (Hipsey et al. 2019) after Vavrus et al. (1996): ice thicker than 0.55 m 0.60 at <= -5 °C to 0.44 at 0 °C
    (linear in T0), thinner ice `albedo_water + 0.44 (h - 0.05)^0.28`; snow 0.70 to 0.50, snow thinner than 0.1 m blended
    linearly with the ice albedo.
  - 2: cold-ice albedo by thickness `min(0.55, 0.85 h^1.5 + 0.15)` (Pirazzini et al. 2006, as in Yang et al. 2012),
    relaxed towards 0.10 as T0 approaches the freezing point, `a = 0.10 + (a_cold - 0.10)(1 - exp(-95.6 (T_f - T0)/273.15))`
    (FLake, Mironov et al. 2010; CLM lake model, Subin et al. 2012); snow 0.75, blended below 0.1 m.
  In 1 and 2 black and white ice have the same albedo; h is the total ice thickness, T0 the surface temperature of the
  previous time step.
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

## 4. Tests with the P15 build (30.11.-01.12.2026)

Build `simstrat_linux_305_much_improved2_sedheat_ice2` (P15), setup as in §3, `snow_temp` bounds 0-3 °C, local
calibrations (calibrate_local.py, --setup improved --multistart auto) in `operational-simstrat/calibration/icecmp_*`.

### 4.1 Calibrated parameters

RMSE overall [°C]; A = a_seiche, f_wind, p_lw, snow_temp; B = p_windf instead of p_lw (p_lw = 1); C = B + p_sw_water;
D = all five (a_seiche, f_wind, p_lw, p_windf, snow_temp):

| Lake | A | B | C | D |
|------|---|---|---|---|
| Joux | 0.879 | 0.842 | **0.793** | 0.828 |
| Klöntalersee | 1.638 | 1.487 | **1.414** | 1.457 |
| Brenet | 1.215 | 1.150 | 1.158 | **1.143** |
| Bichelsee | 1.200 | 0.990 | 0.992 | **0.973** |
| Chavonnes | 2.025 | 2.968 | 2.100 | **1.752** |
| Lioson | 2.257 | 3.471 | 2.659 | **2.023** |

D is better than A for all lakes and the only setup that does not degrade the alpine lakes. p_windf reaches the upper
bound 1.5 in 4 of 6 lakes. Joux ice dates (5 observed winters): ice-off MAE A 5.0, B 6.6, C 9.6, D 5.6 d; ice-on MAE
A 13.2, B 10.8, C 5.6, D 11.0 d (C: less open-water cooling in autumn, but ice-off ~10 d early and no ice in 2018,
2021, 2025). Winters 2009/10 and 2014/15 with observed ice are missed by all versions; A, B and D form a few days of
ice in 2013/14 (none observed).

### 4.2 Sensitivity tests (fixed parameters)

- Ice-surface wind `f_wind`-scaled with a minimum transfer speed U0 instead of the measured wind (P15): U0 = 0 never
  melts the ice at Bichelsee; U0 = 2 m/s gives Bichelsee 1.226, Lioson 2.447, Chavonnes 2.028, Joux 0.872 -> no gain,
  P15 kept.
- Snow albedo: constant 0.8 instead of 0.7 improves Lioson (2.257 -> 1.784, ice-off day 147 -> 160) and Chavonnes
  (2.025 -> 1.873) but degrades Joux (0.879 -> 0.902) and Bichelsee (1.191 -> 1.254). Temperature-dependent (Winton/CSIM
  type) and age-dependent (CLASS type) snow albedo: Lioson 2.356 / 2.100, Chavonnes 2.082 / 1.921. Not adopted. (GLM:
  Vavrus et al. 1996, snow 0.7 below -5 °C to 0.5 at 0 °C, thin-snow blending; GOTM/STIM: Winton 0.85 minus 0.12 near
  melting, or MyLake constant 0.3.)
- Air temperature of the forcing at Lioson/Chavonnes (Col des Mosses, 1412 m, lapse rate 0.65 K/100 m): the measured
  lapse rate Col des Mosses - Les Diablerets is 0.38-0.60 K/100 m, so the forcing is rather too cold -> not the cause of
  the warm summer bias.

### 4.3 Alpine lakes (Lioson, Chavonnes): precipitation and meltwater

- Precipitation: Col des Mosses has hourly data from Oct 2015; 1981-2015 was filled from Pully with the legacy rescaling
  (-28 % compared to the daily totals at Col des Mosses). With the monthly ratio gap filling (operational-simstrat branch
  `precipitation-gap-fill`) about -14 to -18 %, mostly a change of the station ratio (1.42 in 1995-2014, 1.22 in
  2016-2025). Recalibrated: A Lioson 2.257 -> 2.123, Chavonnes 2.025 -> 1.938 (E); D 2.023 -> 1.937, 1.752 -> 1.681 (G).
- Meltwater inflow (test only, not operational): degree-day snow model in elevation bands up to 600 m above the lake,
  linear reservoir (5 d), mean inflow from the residence time (Lioson 0.030 m3/s; Chavonnes 0.025 m3/s assumed), inflow
  temperature melt 1 °C / rain-fed water <= 6 °C, plunging inflow (InflowMode 2). Recalibrated with D (F):

| Lake | G (no meltwater) overall / surface / bottom | F (meltwater) | ice-off G -> F (mean day) |
|------|------|------|------|
| Lioson | 1.937 / 1.78 / 0.47 | 1.762 / 1.92 / 0.58 | 148 -> 144 |
| Chavonnes | 1.681 / 1.63 / 0.35 | 1.565 / 1.72 / 0.35 | 141 -> 136 |

  The meltwater improves the intermediate depths, the surface gets slightly worse; the inflow under the ice melts it
  4-5 d earlier. Without meltwater (warm inflow up to 15 °C) the effect is negligible, i.e. the inflow temperature
  matters most.
- Old ice model for comparison: Lioson 1.763 and Chavonnes 1.736, but with `snow_temp` 9-10 °C as snow melt threshold
  (P11); with `snow_temp` <= 3 °C the old model gives about 2.65 / 2.40.

Conclusion: with all corrections the alpine lakes still have p_lw (0.8), p_windf (1.5) and snow_temp (3) at the bounds
and a warm surface bias in June after the ice-off (Lioson +3 °C). Missing meltwater and too little precipitation explain
part of the error; the rest is most likely the timing of the ice-off and the spring warming. These lakes should not
drive the choice of parameters for the other lakes as long as inflows (catchment model) are missing.

## 5. Albedo schemes, p_sw_ice and heat capacity (07.-10.12.2026)

### 5.1 Calibrations of 60 ice lakes

60 lakes with regular ice cover, final calibration setup (CMA-ES + PEST; a_seiche, f_wind, p_lw, p_absorb with Secchi-based
bounds; snow_temp fixed at 1 °C; sediment heat; topographic shading), each scheme calibrated separately, without and with
p_sw_ice (bounds 0.5-1.1). Overall RMSE (°C), mean (median), and mean by altitude. Test numbering in brackets: 1 was a snow
age albedo (Douville et al. 1995), 3 the thickness albedo of scheme 2 with an exponential decay while bare ice melts
(Jakkila et al. 2009; the decay rate is not published), 5 the FLake albedo (0.60 cold, 0.10 melting).

| Scheme | without p_sw_ice | with p_sw_ice | < 600 m (25) | 600-1000 m (19) | > 1000 m (16) |
|---|---|---|---|---|---|
| 0 constant | 1.504 (1.413) | 1.421 (1.258) | 1.603 / 1.554 | 1.227 / 1.199 | 1.678 / 1.475 |
| 1 GLM (test 2) | 1.486 (1.382) | 1.396 (1.246) | 1.545 / 1.507 | 1.213 / 1.185 | 1.718 / 1.475 |
| 2 Pirazzini + FLake (test 4) | 1.478 (1.325) | 1.396 (1.274) | 1.541 / 1.510 | 1.180 / 1.173 | 1.733 / 1.483 |
| test 3 (melt decay) | 1.467 (1.294) | - | 1.537 | 1.180 | 1.698 |
| test 5 (FLake) | 1.495 (1.413) | 1.404 (1.297) | 1.573 / 1.518 | 1.198 / 1.191 | 1.727 / 1.480 |

(altitude columns: without / with p_sw_ice)

- The schemes improve the lakes below 1000 m by ~0.06 °C; above 1000 m they are slightly worse than the constant albedo.
- Scheme 2 is best in most lakes (without p_sw_ice 20 of 60, with p_sw_ice 25 of 60; better than scheme 0 with p_sw_ice in
  46, worse in 5 lakes). Scheme 1 is close. Both are fully published; scheme 2 is the recommended choice.
- Closest published relative of scheme 2: CICE (ccsm3 shortwave), thickness dependence up to ~0.5 m and an albedo decrease of
  0.075 per K in the last degree below melting. The GLM albedo (scheme 1) was checked against glm_surface.c.
- p_sw_ice lowers the mean RMSE by ~0.08 °C (alpine lakes > 1000 m by 0.20-0.25 °C). Calibrated values: median 1.10 below
  600 m (16 of 25 lakes at the upper bound), 0.84 above 1000 m (8 of 16 below 0.8), correlation with altitude -0.6 (scheme 2).
  p_sw_ice is a constant factor for the whole ice period, i.e. a lake-specific correction of the absorbed shortwave under
  ice (uncertain albedo of snow and white ice, shading and radiation at low sun), like p_lw for the longwave; it does not
  represent seasonal processes such as candling. Whether it is calibrated operationally is not decided yet.

### 5.2 Other lake ice models (checked in the source code)

- GLM: quasi-steady like this model (Patterson and Hamblin 1988), no heat capacity; albedo = scheme 1.
- GOTM/STIM: Lebedev (empirical, degree days), MyLake (Stefan's law, melt whenever T_air >= T_f), Winton (2000, two ice
  layers with heat capacity, snow without heat capacity, from sea ice).
- HIGHTSI (Yang et al. 2012): heat conduction equation in snow and ice.

### 5.3 Heat capacity of the cover (test, not included)

Cold content of the layer reached by the daily temperature cycle (penetration depth `sqrt(kappa P/pi)`, P = 1 d: ~0.18 m in
ice, snow first), linear profile from T0 to T_f; cooling taken from the conduction to the ice bottom, the melt flux first
fills the cold content, the rest cools the water at ice-off (energy conserving). Forward runs with the final parameters
(7 lakes, 400-1900 m): ice-off +0.0 to +0.6 d on average (max +6 d, Steinsee), maximum thickness unchanged. Reason: in the
quasi-steady model the heat lost in a cold night grows ice at the bottom, which has to be melted again, so the energy is
the same and only the timing within the day shifts. Winton's scheme would give the same order of magnitude. Not included.
