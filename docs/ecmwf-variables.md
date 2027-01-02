# Reading the variables of the ECMWF

A file of ERA5, of ERA5-Land or of the open data of the ECMWF names a variable
in its own way: a number, a short name, a unit, a rule of accumulation. This
page says which quantity kind of nomogram each one is, and what to do with its
value before a formula takes it. nomogram reads no file: it says what the
numbers mean. The table grows with the catalog; only the variables whose kind
exists are in it.

## What identifies a variable

- **`GRIB_paramId`**, with `units` and `GRIB_stepType`. The short name is not
  enough: `tp` is a depth in metres under 228 and a mass in kg/m² under
  228228, a factor of 1000 apart.
- **Not the CF standard name of the file.** ecCodes 2.50.0 gives none to the
  total precipitation, and gives a few variables the name of another quantity:

| paramId | Short name | Standard name in the file | What the value is |
|---|---|---|---|
| 177 | `str` | `surface_net_upward_longwave_flux` | net flux positive **downward**: the opposite sign |
| 146, 147 | `sshf`, `slhf` | `surface_upward_sensible_heat_flux`, `surface_upward_latent_heat_flux` | fluxes positive downward |
| 139 | `stl1` | `surface_temperature` | temperature of the soil, from 0 to 7 cm |

## An accumulated value needs its duration

The unit is the same, not the time over which the value builds up:

| Data | The value accumulates over | For a mean rate |
|---|---|---|
| ERA5, hourly | the hour that ends at the time of the value | divide by 3600 s |
| ERA5, ensemble | 3 hours | divide by 10 800 s |
| ERA5-Land, hourly | the hours since 00 UTC; it starts again at 01 UTC | subtract the value of the hour before, except at 01 UTC, then divide by 3600 s |
| open data, forecasts of the IFS | the time since the start of the forecast | subtract the value of an earlier step, then divide by the time between the two |
| ERA5 and ERA5-Land, monthly means of the daily means | one day, on average | divide by 86 400 s |
| ERA5-Land, monthly means by hour of the day | the hours since 00 UTC, as the hourly data | subtract the value of the hour before, except at 01 UTC, then divide by 3600 s |

An accumulated flux divided by its duration is a **mean** over it, not the
value of an instant.

## The table

*To the kind*: `none`, the value as it is; `÷ duration`, the rule above;
`÷ density`, by the density of water, 1000 kg/m³, with
`precipitation_depth_from_mass` or `precipitation_rate_from_mass_flux`. A
quantity marked "downward" is positive downward, in the file and in nomogram.

| paramId | Short name | Quantity | Unit in the file | Value | To the kind | Kind |
|---|---|---|---|---|---|---|
| 228 | `tp` | total precipitation | `m` | accumulated | none | `PrecipitationDepth` |
| 228228 | `tp` | total precipitation | `kg m**-2` | accumulated | ÷ density | `PrecipitationDepth` |
| 142 | `lsp` | large-scale precipitation | `m` | accumulated | none | `PrecipitationDepth` |
| 143 | `cp` | convective precipitation | `m` | accumulated | none | `PrecipitationDepth` |
| 260048 | `tprate` | total precipitation rate | `kg m**-2 s**-1` | instant | ÷ density | `PrecipitationRate` |
| 235055 | `avg_tprate` | total precipitation rate | `kg m**-2 s**-1` | mean | ÷ density | `PrecipitationRate` |
| 228218 | `crr` | convective rain rate | `kg m**-2 s**-1` | instant | ÷ density | `RainfallRate` |
| 228219 | `lsrr` | large-scale rain rate | `kg m**-2 s**-1` | instant | ÷ density | `RainfallRate` |
| 228220 | `csfr` | convective snowfall rate | `kg m**-2 s**-1` | instant | ÷ density | `SnowfallRate` |
| 228221 | `lssfr` | large-scale snowfall rate | `kg m**-2 s**-1` | instant | ÷ density | `SnowfallRate` |
| 235031 | `avg_tsrwe` | total snowfall rate | `kg m**-2 s**-1` | mean | ÷ density | `SnowfallRate` |
| 169 | `ssrd` | solar radiation received | `J m**-2` | accumulated | ÷ duration | `DownwellingShortwaveFlux` |
| 175 | `strd` | longwave radiation received | `J m**-2` | accumulated | ÷ duration | `DownwellingLongwaveFlux` |
| 176 | `ssr` | net solar radiation, downward | `J m**-2` | accumulated | ÷ duration | `NetDownwardShortwaveFlux` |
| 177 | `str` | net longwave radiation, downward | `J m**-2` | accumulated | ÷ duration | `NetDownwardLongwaveFlux` |
| 146 | `sshf` | sensible heat flux, downward | `J m**-2` | accumulated | ÷ duration | `SurfaceDownwardSensibleHeatFlux` |
| 147 | `slhf` | latent heat flux, downward | `J m**-2` | accumulated | ÷ duration | `SurfaceDownwardLatentHeatFlux` |
| 232 | `ie` | moisture flux, downward | `kg m**-2 s**-1` | instant | none | `SurfaceDownwardWaterVapourFlux` |
| 32 | `asn` | albedo of the snow | `(0 - 1)` | instant | none | `SurfaceAlbedo` |
| 238 | `tsn` | temperature of the snow layer | `K` | instant | none | `ThermodynamicTemperature` |
| 139 | `stl1` | temperature of the soil, 0 to 7 cm | `K` | instant | none | `ThermodynamicTemperature` |
| 39 to 42 | `swvl1` to `swvl4` | water in the soil, four layers | `m**3 m**-3` | instant | none | `SoilWaterContent` |
| 260360 | `sot` | temperature of the soil, by layer (open data) | `K` | instant | none | `ThermodynamicTemperature` |
| 260199 | `vsw` | water in the soil, by layer (open data) | `m**3 m**-3` | instant | none | `SoilWaterContent` |
| 8 | `sro` | surface runoff | `m` | accumulated | none | `SurfaceRunoffDepth` |
| 240024 | `dis24` | discharge of a river (GloFAS) | `m**3 s**-1` | mean | none | `Discharge` |
| 144 | `sf` | snowfall, as water | `m` | accumulated | none | `SnowfallDepth` |
| 141 | `sd` | snow on the ground, as water | `m` | instant | none | `SnowWaterEquivalent` |
| 228141 | `sd` | snow on the ground, as water (GloFAS) | `kg m**-2` | instant | ÷ density | `SnowWaterEquivalent` |
| 33 | `rsn` | density of the snow | `kg m**-3` | instant | none | `SnowDensity` |
| 66 | `lai_lv` | leaf area index, low vegetation | `m**2 m**-2` | instant | none | `LeafAreaIndex` |
| 67 | `lai_hv` | leaf area index, high vegetation | `m**2 m**-2` | instant | none | `LeafAreaIndex` |
| 27 | `cvl` | part of the grid box under low vegetation | `(0 - 1)` | fixed | none | `VegetationAreaFraction` |
| 28 | `cvh` | part of the grid box under high vegetation | `(0 - 1)` | fixed | none | `VegetationAreaFraction` |
| 34 | `sst` | temperature of the sea surface | `K` | instant | none | `ThermodynamicTemperature` |
| 235 | `skt` | temperature of the skin of the surface | `K` | instant | none | `ThermodynamicTemperature` |
| 31 | `ci` | sea ice area fraction | `(0 - 1)` | instant | none | `SeaIceAreaFraction` |
| 148 | `chnk` | Charnock coefficient | `Numeric` | instant | none | `CharnockCoefficient` |
| 140229 | `swh` | significant height, wind sea and swell | `m` | instant | none | `SpectralSignificantWaveHeight` |
| 140234 | `shww` | significant height of the wind sea | `m` | instant | none | `SpectralSignificantWaveHeight` |
| 140237 | `shts` | significant height of the whole swell | `m` | instant | none | `SpectralSignificantWaveHeight` |
| 140231 | `pp1d` | period at the peak of the spectrum | `s` | instant | none | `PeakWavePeriod` |
| 140232 | `mwp` | mean period, of the energy | `s` | instant | none | `WaveEnergyPeriod` |
| 140220 | `mp1` | mean period, from the first moment | `s` | instant | none | `MeanWavePeriodFromFirstMoment` |
| 140112 | `wefxm` | energy flux of the waves, per length of crest | `W m**-1` | instant | none | `WaveEnergyFlux` |
| 140219 | `wmb` | depth of the sea in the wave model | `m` | fixed | none | `WaterDepth` |
| 140245 | `wind` | neutral wind at 10 m, as the waves take it | `m s**-1` | instant | none | `EquivalentNeutralWindSpeed` |
| 140233 | `cdww` | drag coefficient with waves, neutral | `dimensionless` | instant | none | `NeutralSurfaceDragCoefficientForMomentum` |
| 140209 | `rhoao` | density of the air over the sea | `kg m**-3` | instant | none | `DensityOfMoistAir` |

A solar flux accumulated over a whole day, night included, and divided by
86 400 s is a `DailyMeanDownwellingShortwaveFlux`, which the formulas of
agrometeorology take.

```python
from nomogram.catalog import catalog
from nomogram.units import Q_

f = catalog().formulations
water = Q_(1000, "kg/m**3")
rate = f["precipitation_rate_from_mass_flux"]
rate.evaluate(F=Q_(0.001, "kg/m**2/s"), rho_w=water)  # 3.6 mm/h
solar = Q_(3.6e6, "J/m**2") / Q_(1, "hour")  # ssrd of an hour: 1000 W/m2
```

## What to keep apart

- `mxtpr` (228226), the largest rate since the last archive, is the largest
  value of a time step of the model: not the largest mean intensity over a
  duration that [intensity-duration-frequency relations](extreme-rainfall.md)
  give.
- The evaporation (`e`, 182) is positive downward, so negative when the surface
  evaporates, and the potential evaporation (`pev`, 228251) has not the same
  definition in all the data: neither is in the table.
- `sd` is the water that the snow holds, not its depth; 10 m and more marks a
  glacier.
- The open data number the variables of the soil in another way: one number for
  the four layers, which the level tells apart, where ERA5 has one number per
  layer.
- The precipitation of a grid box is a mean over its area, not that of a rain
  gauge.
- `swh` is the height from the spectrum, Hm0, not the mean of the highest third
  of the waves, H1/3, about 5 % lower.
- `mwp` is the mean period of the energy, Tm-1,0: a formula that takes the
  period at the peak, `pp1d`, does not take it.
- Over the sea, `skt` is a `SeaSurfaceSkinTemperature`: the scheme of the IFS
  counts the cooling of the skin, which is not to be subtracted again; Kang et
  al. (2024, p. 8562) find little of it in ERA5. In ERA5, `sst` is the
  temperature of the water below the layer the sun warms.
- The names `stl1` and `sst` hold temperatures of the soil and of the water,
  not the radiative temperature of the land (`LandSurfaceTemperature`).

## Sources

- ECMWF parameter database (<https://codes.ecmwf.int/grib/param-db/>), read
  on 31 December 2026, for the numbers, names and units.
- ecCodes 2.50.0, for the CF standard names written in the files.
- ERA5 and ERA5-Land data documentation of the ECMWF, for the accumulations.
- A file of the open data of the ECMWF (IFS, 0.25°, forecast of 24 hours from
  31 December 2026), read with ecCodes, for its numbers, units and
  accumulations.
