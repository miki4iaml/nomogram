# The evaporation duct over a young sea, a developed sea and a swell

- Computed with the formulations of the catalog; the tests compute every
  value of this page again, and fail if one changes.
- The method and the vocabulary of the duct are in
  [the evaporation duct](evaporation-duct.md), from a ship's measurements.

Waves give the sea its roughness, and the roughness acts on the wind, the
temperature and the humidity near the surface, hence on the height of the
evaporation duct. This page asks how much: the same air over seas of
different ages.

## The sea and the air

The age of a sea is the speed of its highest waves over the wind at 10 m,
c_p / U_10: about 0.4 where the wind has just risen or blows from a near
coast, 1.2 for a fully developed sea (Edson et al. 2013, p. 1598). Three
seas are compared, in winds of 6 and 10 m/s:

| Sea | Wind (m/s) | c_p / U_10 | Height of the waves (m) | c_p (m/s) |
|---|---|---|---|---|
| young | 6 | 0.4 | 0.17 | 2.4 |
| developed | 6 | 1.2 | 0.79 | 7.2 |
| swell | 6 | 3.1 | 2.00 | 18.7 |
| young | 10 | 0.4 | 0.48 | 4.0 |
| developed | 10 | 1.2 | 2.19 | 12.0 |
| swell | 10 | 1.9 | 2.00 | 18.7 |

The swell comes from elsewhere: 2 m, a period of 12 s. The height of the
two others follows from the wind and the age by the line the code of
COARE 3.6 takes where no height is given,
H = U² (0.02 (c_p/U)^1.1 - 0.0025), which the catalog does not hold.

The skin of the sea is at 26 °C. The air is measured at 10 m: 1 K cooler
than the sea with a relative humidity of 75 %, as warm as the sea with
80 %, or 1 K warmer with 75 %; the pressure is 1015 hPa. These are chosen
cases, not measurements.

## The roughness

Four formulations of the catalog give the roughness length from the waves,
here at the friction velocity of COARE 3.6 with the cooler air:

| Roughness length (mm) | Young, 6 m/s | Developed, 6 m/s | Young, 10 m/s | Developed, 10 m/s |
|---|---|---|---|---|
| Edson et al. 2013, wave age | 0.155 | 0.067 | 0.526 | 0.203 |
| Edson et al. 2013, age and height | 0.154 | 0.071 | 0.493 | 0.204 |
| COARE 3.6, age and height | 0.212 | 0.077 | 0.698 | 0.227 |
| Taylor and Yelland 2001, steepness | 0.216 | 0.047 | 0.599 | 0.130 |

All four give the young sea a roughness two to five times that of the
developed one, whose waves are higher but less steep. The first three add
the part of a smooth flow, 0.11 ν/u\*; the fourth, as its authors write
it, does not.

## The height of the duct

The system `coare36_surface_layer_waves` of the catalog solves the surface
layer over waves of known height and speed, and the rest of the chain is
that of [the evaporation duct](evaporation-duct.md):

```python
system = duct.CATALOG.systems["coare36_surface_layer_waves"]
solution = system.evaluate(
    H_m0=Q_(sea["H_m0"], "m"),
    c_p=Q_(sea["c_p"], "m/s"),
    T=a["T"],
    T_surf=a["T_surf"],
    q=a["q"],
    q_surf=a["q_surf"],
    U=Q_(m["u"], "m/s"),
    z_u=Q_(m["zu"], "m"),
    z_t=Q_(m["zt"], "m"),
    z_q=Q_(m["zq"], "m"),
    z_i=Q_(m["zi"], "m"),
    nu=a["nu"],
    g=a["g"],
)
```

Three ways give the height, in metres, over the young sea and the
developed one:

| Wind, air | Minimum of M | Fairall et al. 1978 | Frederickson et al. 1994 |
|---|---|---|---|
| 6 m/s, 1 K cooler than the sea | 11.8 → 11.6 | 13.5 → 13.6 | 12.9 → 12.7 |
| 6 m/s, as warm as the sea | 11.4 → 11.5 | 11.9 → 12.2 | 12.4 → 12.5 |
| 6 m/s, 1 K warmer than the sea | 22.1 → 26.7 | 24.1 → 31.3 | 31.8 → 45.6 |
| 10 m/s, 1 K cooler than the sea | 14.8 → 14.7 | 15.5 → 15.7 | 16.1 → 16.0 |
| 10 m/s, as warm as the sea | 12.4 → 12.8 | 12.5 → 13.0 | 13.8 → 14.2 |
| 10 m/s, 1 K warmer than the sea | 15.8 → 17.3 | 15.7 → 17.3 | 18.3 → 20.5 |

- **With an air cooler than the sea or as warm**, the age of the sea
  changes the height by 4 % at most, whatever the way, though the
  roughness changes threefold. Over the developed sea the friction velocity
  is 8 to 11 % lower and the humidity scale q\* 6 to 8 % larger in size,
  which raises the duct; the Obukhov length is 21 to 25 % shorter, a more
  unstable air, which lowers it.
- **With an air warmer than the sea**, the duct is higher over the
  developed sea: by a fifth in a wind of 6 m/s, for the minimum of M, and
  a tenth at 10 m/s. The shorter Obukhov length is then a more stable air,
  which raises the duct too: the two effects add up.
- In that stable air in a light wind, the ways differ more from one
  another than the seas do.

![The roughness length by four laws against the wave age in a wind of 10 m/s; the height of the duct against the wave age for three airs and two winds](images/duct-sea-state.png)

## The skin counts as much

The surface temperature is that of the skin, which is usually cooler than
the water just below: by 0.18 to 0.30 K in the ten test cases of COARE 3.6
kept in the repository. Taking the temperature below the skin for that of
the skin is thus an error of about 0.2 K. Lowering the skin by 0.2 K, and
its humidity with it
(`coare36_surface_humidity_of_cool_skin`), moves the minimum of M of the
developed sea:

| Wind, air | Skin at 26 °C | 0.2 K cooler |
|---|---|---|
| 6 m/s, 1 K cooler than the sea | 11.6 | 11.7 |
| 6 m/s, as warm as the sea | 11.5 | 12.1 |
| 6 m/s, 1 K warmer than the sea | 26.7 | 35.1 |
| 10 m/s, 1 K cooler than the sea | 14.7 | 14.7 |
| 10 m/s, as warm as the sea | 12.8 | 12.8 |
| 10 m/s, 1 K warmer than the sea | 17.3 | 17.4 |

In the case where the sea state matters most, a warmer air in a light
wind, these 0.2 K matter more. The system
`coare36_surface_layer_cool_skin` computes the skin with the fluxes, from
the temperature below it.

## A swell, outside what the formulas were fitted on

Under a swell, the same system gives a roughness below 0.07 mm, and ducts of 11.4, 11.6 and 34.3 m at
6 m/s, 14.7, 13.3 and 19.4 m at 10 m/s, in the order of the airs above.
These values do not describe the sea:

- Edson et al. (2013) checked their law for waves slower than 33 times the
  friction velocity; the swell here goes 54 to 103 times faster than it;
- the waves of the wind, which add their own roughness to the swell, are
  not in the calculation: one height and one speed stand for the whole sea.

For a sea of wind and swell together, the height and the speed of the wind
sea alone are the ones these laws were made for.

## What this page leaves out

- The ways of Paulus and Jeske, which take no roughness.
- The layer just above the waves, which they disturb and where these
  profiles do not hold.
- The spray, and the direction of the waves to the wind.

The script that computes these values and draws the figure is
[`docs/examples/duct_sea_state.py`](examples/duct_sea_state.py).

## References

The sources the formulations of the chain cite, and those of the
formulations and constants they use, written by the script:

- Alduchov, O. A.; Eskridge, R. E. (1996). *Improved Magnus form approximation of saturation vapor pressure*. Journal of Applied Meteorology 35, 601-609. <https://doi.org/10.1175/1520-0450(1996)035%3C0601:IMFAOS%3E2.0.CO;2>
- Buck, A. L. (1981). *New equations for computing vapor pressure and enhancement factor*. Journal of Applied Meteorology 20, 1527-1532. <https://doi.org/10.1175/1520-0450(1981)020%3C1527:NEFCVP%3E2.0.CO;2>
- Bureau International des Poids et Mesures (2019). *The International System of Units (SI), 9th edition*. BIPM, version 4.01 (June 2026). <https://doi.org/10.59161/AUEZ1291>
- Businger, J. A. (1985). *The marine boundary layer, from air-sea interface to inversion*. NCAR Technical Note NCAR/TN-252+STR, National Center for Atmospheric Research, Boulder. <https://opensky.ucar.edu/system/files/2024-08/technotes_362.pdf>
- ECMWF (2024). *IFS Documentation CY49R1 - Part IV: Physical Processes*. <https://doi.org/10.21957/c731ee1102>
- Edson, J. B., Jampana, V., Weller, R. A., Bigorre, S. P., Plueddemann, A. J., Fairall, C. W., Miller, S. D., Mahrt, L., Vickers, D. and Hersbach, H. (2013). *On the exchange of momentum over the open ocean*. Journal of Physical Oceanography, 43, 1589-1610. <https://doi.org/10.1175/JPO-D-12-0173.1>
- Fairall, C. W., Blomquist, B., Bariteau, L. and Edson, J. B. (2018). *The TOGA-COARE Bulk Air-Sea Flux Algorithm*. <https://github.com/NOAA-PSL/COARE-algorithm>
- Fairall, C. W., Bradley, E. F., Hare, J. E., Grachev, A. A. and Edson, J. B. (2003). *Bulk parameterization of air-sea fluxes: updates and verification for the COARE algorithm*. Journal of Climate, 16, 571-591. <https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2>
- Fairall, C. W., Davidson, K. L., Schacher, G. E. and Houlihan, T. M. (1978). *Evaporation duct height measurements in the Mid-Atlantic: final report*. Naval Postgraduate School, Monterey, California, report NPS61-78-005, 15 August 1978. <https://hdl.handle.net/10945/29858>
- Fairall, C. W.; Bradley, E. F.; Rogers, D. P.; Edson, J. B.; Young, G. S. (1996). *Bulk parameterization of air-sea fluxes for Tropical Ocean-Global Atmosphere Coupled-Ocean Atmosphere Response Experiment*. Journal of Geophysical Research 101(C2), 3747-3764. <https://doi.org/10.1029/95JC03205>
- Frederickson, P. A., Davidson, K. L. and Jones, F. K. (1994). *The effect of infrared sea surface temperature measurements on evaporation duct height estimation*. Naval Postgraduate School, Monterey, California, report NPS-MR-94-003, November 1994. <https://hdl.handle.net/10945/28715>
- ITU-R (2017). *Recommendation ITU-R P.834-9: Effects of tropospheric refraction on radiowave propagation*. <https://www.itu.int/rec/R-REC-P.834-9-201712-I>
- ITU-R (2019). *Recommendation ITU-R P.453-14: The radio refractive index: its formula and refractivity data*. <https://www.itu.int/rec/R-REC-P.453-14-201908-I>
- NOAA Physical Sciences Laboratory (2026). *COARE 3.6 bulk flux algorithm, Python version (coare36vn_zrf_et.py)*. <https://github.com/NOAA-PSL/COARE-algorithm/blob/bd1cac80d2dae454e699f9ef46204dfd88086a71/Python/COARE3.6/coare36vn_zrf_et.py>
- Taylor, P. K. and Yelland, M. J. (2001). *The dependence of sea surface roughness on the height and steepness of the waves*. Journal of Physical Oceanography, 31, 572-590. <https://doi.org/10.1175/1520-0485(2001)031%3C0572:TDOSSR%3E2.0.CO;2>
- U.S. Army Corps of Engineers (2008). *Coastal Engineering Manual, EM 1110-2-1100, Part II, Chapter 1: Water Wave Mechanics*.
- World Meteorological Organization (2024). *Guide to Instruments and Methods of Observation (WMO-No. 8), Volume I*. <https://doi.org/10.59327/WMO/CIMO/1>
