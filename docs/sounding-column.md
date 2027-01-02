# From a sounding to a column: water, CAPE and CIN

- Measurements: the sounding of Norman (Oklahoma), 4 May 1999, 00 UTC, as
  distributed with MetPy (BSD-3-Clause), 30 levels from 959 to 268.6 hPa.
- The tests compute every value of this page again for each version, and
  fail if one changes.

The precipitable water, the convective available potential energy (CAPE)
and the convective inhibition (CIN) are integrals over a profile. A formula
of the catalog takes values, not profiles: it gives the share of **one
layer**, and the column is the sum of its layers, as the IFS itself
computes the precipitable water (CY50R1, Part I, equation 3.12).

| Quantity | Formula of a layer | Sum |
|---|---|---|
| Precipitable water | `precipitable_water_of_layer` | all the layers |
| CAPE | `parcel_buoyancy_energy_of_layer` | the positive layers above the level of free convection |
| CIN | the same | the negative layers below this level |
| Thickness | `ecmwf_ifs_hypsometric_geopotential` | all the layers |

## The water

The vapour pressure comes from the dew point by `bolton1980`, used here also
below the -35 °C where its author stops (`basis="physical"`). The specific humidity of a layer is the mean of its two ends. `evaluate`
takes arrays, one value per layer:

```python
q = value("specific_humidity_from_mixing_ratio", "", r=Q_(r, ""))
layers = value(
    "precipitable_water_of_layer",
    "kg/m^2",
    q=Q_((q[:-1] + q[1:]) / 2, ""),
    p_b=Q_(p[:-1], "hPa"),
    p_t=Q_(p[1:], "hPa"),
)
return float(layers.sum())
```

The column holds 26.5 kg/m², that is 26.5 mm of water. MetPy 1.7.1 gives
26.7 mm on the same levels: it integrates the mixing ratio, not the specific
humidity.

## The parcel

CAPE depends on the parcel chosen. This page lifts the air of the first
level, 959 hPa: dry to its condensation level, 915 hPa, then saturated.

```python
level = F["bolton1980_lcl_temperature_dew_point"].evaluate(T=start, T_d=dew)
```

Below, `temperature_of_rising_unsaturated_parcel` gives its temperature at each
pressure; above, `temperature_of_rising_saturated_parcel`. Other works lift the mean of the lowest 50 or 100 hPa, or the most
unstable parcel: compare only values of the same parcel.

## CAPE and CIN

Where the parcel becomes lighter than the air around it, the sign changes
inside a layer. The script first adds these levels, then sorts the layers by
their sign, on both sides of the free convection:

```python
levels = cut(*profile) if cutting else profile
free = np.flatnonzero((layers > 0) & (p[1:] < p_lcl))
below, above = layers[: free[0]], layers[free[0] :]
return float(above[above > 0].sum()), float(below[below < 0].sum())
```

The negative layers above the equilibrium level, where the parcel is heavier
than the air again, belong to neither sum. This sounding stops below that
level; on one that reaches the stratosphere, counting them would make the CIN
a hundred times larger.

| Levels | CAPE, J/kg | CIN, J/kg | Water, kg/m² |
|---|---|---|---|
| 600 levels, interpolated | 2445 | -43.4 | 26.4 |
| the 30 levels of the sounding | 2440 | -42.8 | 26.5 |
| 8 levels: both ends, 925, 850, 700, 500, 400 and 300 hPa | 2362 | -29.5 | 30.2 |
| the same, not cut at the changes of sign | 2351 | -20.5 | 30.2 |

- **The CAPE stands a coarse profile**, 3 % less here with 8 levels.
- **The CIN does not**: it lives in a thin layer. With 8 levels, a third of it
  is lost, and more than half without the cut.
- **The water depends on the dry layers seen**: the 8 levels miss the dry air
  that begins at 790 hPa, and give 14 % more.

MetPy 1.7.1, whose parcel follows another saturated adiabat, gives 2470 and
-41.4 J/kg on the same levels. The air is still lighter than its environment
at the last level: the CAPE is that of the sounding, cut at 268.6 hPa, not that
of the whole storm.

`maximum_updraught_speed` turns this CAPE into 70 m/s, an upper bound: real
updraughts stay well below.

## Before comparing with other data

- **The CAPE that ERA5 archives follows another form**: the IFS replaces the
  virtual potential temperatures by equivalent ones (CY50R1, Part IV, equation
  6.73 and p. 114). With the equivalent potential temperatures of Bolton, this
  form gives 3446 J/kg on this sounding, 41 % more. The IFS also keeps the
  largest value of several departure levels.
- **The sign of the CIN** is a convention: negative here, as the work of the
  buoyancy; positive in the IFS (equation 6.75).
- **The virtual temperature** counts the vapour. Without it, the energy is
  another one.

The same sums on a whole sounding, and its diagrams:
[Thermodynamic diagrams](thermodynamic-diagrams.md).

The whole computation is in
[examples/sounding_column.py](examples/sounding_column.py).
