# Thermodynamic diagrams of a sounding

- Measurements: the radiosonde of Trappes (France), 20 June 2026, 12 UTC,
  from IGRA 2.2, 53 levels from 999.3 to 120.6 hPa. Model: the profile of
  ARPEGE at the same place and hour, 23 levels. Sources and rights:
  [the notice of the data](examples/data/NOTICE.md).
- The tests compute every value of this page again for each version, and
  fail if one changes.

A thermodynamic diagram is a sheet on which a point is a temperature and a
pressure. The emagram, the skew-T, the tephigram and the Stüve diagram show
the same five families of lines and "differ only in the arrangement of these
coordinates" (AWS/TR-79/006, p. 1-1). Here, each diagram is one function,
from (T, p) to the place on the paper; every curve comes from a formula of
the catalog.

![One sounding on four diagrams](images/thermodynamic-diagrams.png)

## Four functions

| Diagram | Across | Upward | Energy per area, at 950, 700, 400 and 200 hPa |
|---|---|---|---|
| Emagram | T | ln(1000/p) | 1.00, 1.00, 1.00, 1.00 |
| Skewed emagram | T + the height on the paper | ln(1000/p) | 1.00, 1.00, 1.00, 1.00 |
| Tephigram | T and ln θ, turned by 45° | | 1.00, 1.00, 1.00, 1.00 |
| Stüve | T | 1 − (p/1000)^(2/7) | 1.00, 1.09, 1.28, 1.56 |

The coordinates follow Stull (2017, section 5.2, p. 122), the angle of 45°
being a choice of scale.

```python
def skewed(t: Any, p: Any) -> tuple[Any, Any]:
    x, y = emagram(t, p)
    return x + y, y
```

**The last column says what an area is worth.** The script draws a small
loop at four levels, and divides the energy of this cycle by the area on the
paper. On the first three diagrams, the ratio is the same everywhere: the
area between the parcel and the air shows the energy, wherever it is. On the
Stüve diagram, the same area is worth 56 % more at 200 hPa than at 950 hPa.
In exchange, its dry adiabats are straight.

## Five families of lines

| Lines | Formula |
|---|---|
| Isobars, isotherms | none: they are the coordinates |
| Dry adiabats | `metpy171_temperature_from_potential_temperature` |
| Saturated pseudoadiabats | `temperature_on_pseudoadiabat` |
| Saturation mixing ratio | `metpy171_dew_point_from_mixing_ratio` |

Another formula changes the lines, and nothing else in the script.

## The sounding and the model

The parcel is that of the first level, as on the page
[From a sounding to a column](sounding-column.md), which explains the sums.
The vapour pressure of the model comes from its relative humidity by
`bolton1980`, used here also below the -35 °C where its author stops.

![The sounding and ARPEGE on the skewed emagram](images/thermodynamic-diagrams-model.png)

| | Sounding | ARPEGE |
|---|---|---|
| Condensation level, hPa | 853 | 865 |
| Free convection, hPa | 795 | 826 |
| Equilibrium level, hPa | 189 | 189 |
| CAPE, J/kg | 2688 | 2839 |
| CIN, J/kg | -12 | -4 |
| Precipitable water, kg/m² | 41.0 | 39.0 |

The two agree on the temperature, and part on the humidity: the sounding
crosses dry layers near 850, 600 and 450 hPa, which the model smooths.

MetPy 1.7.1 gives a CAPE of 2667 and 2803 J/kg on the same levels, and no
CIN. It takes the net energy below the free convection, and this parcel, warmed
by the ground, is lighter than the air up to its condensation level: that
energy exceeds what the layer above takes back. The script counts the
negative layers only.

## The same curve, in larger steps

`temperature_of_rising_saturated_parcel` keeps the equivalent potential
temperature of Bolton (1980) and has no step. Many programs follow the
lapse rate of the saturated air instead, from one level to the next. The
script does so with `saturated_adiabatic_lapse_rate` and a constant latent
heat:

| Parcel | CAPE on the sounding, J/kg | CAPE on ARPEGE, J/kg |
|---|---|---|
| Bolton, without a step | 2688 | 2839 |
| Lapse rate, 16 steps between two levels | 2704 | 2878 |
| Lapse rate, 4 steps | 2748 | 2960 |
| Lapse rate, 1 step | 2921 | 3291 |

- **The two formulas agree** within 1.4 % once the steps are small.
- **The step matters more than the formula**: one step between two levels
  adds 9 % to the CAPE of the sounding, and 16 % to that of the model, whose
  levels lie further apart.

A CAPE is therefore compared with its method. The file of IGRA gives
3267 J/kg for this sounding, by a method its format document does not
describe.

## The wind: the hodograph

A hodograph joins the ends of the wind vectors, level after level: the
distance between two points is the difference of two winds, which forecasters
call shear. `wind_vector_difference` gives it.

![Hodograph of the sounding, from the ground to 6 km](images/hodograph.png)

| Lowest 6 km | Value |
|---|---|
| From the ground to 6 km, m/s | 9.1 |
| Sum over six layers of 1 km, m/s | 14.3 |
| From the mean wind of 0-500 m to that of 0-6 km, m/s | 5.1 |
| Bulk Richardson number, with this CAPE | 208 |

- **Three differences, three values**: a threshold holds only for the one it
  was set on.
- **The number is that of a thunderstorm**, the CAPE over half the square of
  the third difference (`thunderstorm_bulk_richardson_number`). Above 50, Stull
  (2017, table 14-2, p. 521) gives multicell storms. It is not the bulk
  Richardson number of a turbulent layer.

The whole computation is in
[examples/thermodynamic_diagrams.py](examples/thermodynamic_diagrams.py).
