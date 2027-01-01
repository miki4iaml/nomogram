# The evaporation duct: from shipboard measurements to the duct height

- Measurements and reference values: the test data of COARE 3.6 and its
  outputs, Python version (NOAA-PSL/COARE-algorithm, commit `bd1cac8` of
  2026-03-17, MIT licence). Thanks to the NOAA Physical Sciences
  Laboratory for publishing the algorithm with the data that test it.
- Computed with nomogram 0.8.0 on 2026-11-21; the tests compute every
  value of this page again for each later version, and fail if one
  changes.

Over the sea, the humidity falls quickly with height in the first metres,
and with it the radio refractivity N. A horizontal wave whose refraction
exceeds the curvature of the Earth is trapped, or ducted (Fairall et al.
1978, p. 11): below the height where the modified refractivity
M = N + 157 h (h in km, ITU-R P.453, equation 17) is at its minimum, the
evaporation duct. Its height is computed from routine measurements at
sea, through the surface layer, by several methods that disagree.

This page chains the formulations of the catalog from the measurements of
a ship to the height of the duct, with two algorithms of the surface
layer, COARE 3.6 and the IFS, and four ways to the height. Every step
names its entry of the catalog; the few that are not in it are said.

## The measurements

The test data of COARE 3.6 (NOAA-PSL/COARE-algorithm, MIT licence), one
row in 20 (`docs/examples/data/coare36_test.csv`, see its notice): 109
measurements between 13° N and 16° N, the wind at 18 m, the temperature and
the relative humidity at 17 m, the pressure, and the sea temperature, a
little more than 1 °C above the air's (median 1.1 °C). All are unstable:
the Obukhov length COARE gives runs from -326 m to -4.5 m, for winds of
2.3 to 12.4 m/s.

The skin temperature and the humidity at the sea surface are the ones
COARE computes, with its warm layer and its cool skin: they are inputs
here.

## The surface layer, a system of equations

The scales u\*, θ\* and q\* and the Obukhov length L depend on each other:
both algorithms iterate. Each step is a formulation of the catalog,
called by its key:

| Step | COARE 3.6 | IFS (CY49R1, Part IV) |
|---|---|---|
| Charnock coefficient, roughness for momentum | `coare36_charnock_coefficient`, `edson2013_roughness_length_momentum` | `ecmwf_ifs_roughness_length_momentum_sea` |
| Roughness for heat and humidity | `coare36_roughness_length_heat`, `coare36_roughness_length_humidity` | `ecmwf_ifs_roughness_length_heat_sea`, `ecmwf_ifs_roughness_length_humidity_sea` |
| Stability | `coare36_obukhov_length`, from the scales | `ecmwf_ifs_bulk_richardson_number` (3.26), then `ecmwf_ifs_obukhov_length_from_bulk_richardson_number` (3.25) |
| Scales | `coare36_friction_velocity`, `coare36_temperature_scale`, `coare36_humidity_scale` | `ecmwf_ifs_transfer_coefficient_momentum`, `_heat`, `_humidity` (3.16 to 3.18), `ecmwf_ifs_friction_velocity` |
| Gustiness of free convection | `coare36_virtual_temperature_flux`, `coare36_convective_gust`, `coare36_wind_speed_with_gust` | `ecmwf_ifs_virtual_temperature_flux` (3.10), `ecmwf_ifs_free_convection_velocity_scale` (3.20), `ecmwf_ifs_wind_speed_free_convection` (3.19) |
| Viscosity of air | `coare36_kinematic_viscosity_of_air` | in its roughness lengths |

Both add a gustiness to the wind in free convection, from the virtual
temperature flux at the surface: COARE 1.2 w\* with a boundary layer of
600 m, the IFS w\* with 1000 m; these fluxes are of the kind
`KinematicHeatFlux`, which QUDT 3.5.4 added after a pull request from
nomogram. COARE takes the normal
gravity of WGS 84 at the latitude (`wmo_normal_gravity_wgs84`), the IFS
its standard gravity g_n. Without a wave model, the IFS chain takes the
roughness lengths for heat and humidity of a smooth surface, which the
IFS kept until CY49R1, when it added a dependency on the sea state
(3.30 to 3.34).

Two steps show how the catalog keeps a formula within its bounds:

- below a 10 m neutral wind of 2.94 m/s, the line of Edson et al. (2013)
  gives a negative Charnock coefficient, beyond the bounds of its kind,
  which nomogram gives as NaN unless asked; COARE takes it, its smooth
  flow term keeping the roughness length positive, and so does its system
  in the catalog, which declares that practice for those two equations
  (`outside = "ignore"`), for one measurement;
- equation 3.25 of the IFS is an implicit equation in L, solved at each
  iteration; its root has the sign of Ri_b, on either side of the pole at
  L = 0, near which the residual is no longer computed meaningfully: the
  solver seeks the edge of that region only to the resolution of its
  grids, and finds the root without being told the side.

```python
m = measurements()
a = air(m)
by_coare, by_ifs = coare(m, a), ifs(m, a)
z_star = duct_heights(a, by_coare)
length = value(
    "ecmwf_ifs_obukhov_length_from_bulk_richardson_number",
    "m",
    Ri_b=Q_(richardson, ONE),
    z_n=z_n,
    z_0M=z_0["z_0M"],
    z_0H=z_0["z_0H"],
)
```

The loop of COARE is a system of the catalog, `coare36_surface_layer`:
its formulations in the order the code computes them, whose unknowns are
the variables read before they are computed in a pass (the three scales,
the Charnock coefficient and the wind with gustiness), solved together by
Newton's method, in four steps at most (`nomogram.systems`; see
[the loop of COARE 3.6, solved as a system](coare-system.md)):

```python
system = CATALOG.systems["coare36_surface_layer"]
solution = system.evaluate(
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
units = {"u_s": "m/s", "T_s": "K", "q_s": "kg/kg", "L": "m", "z_0M": "m"}
return {k: np.asarray(solution[k].to(u).magnitude) for k, u in units.items()}
```

It gives back the outputs of COARE: the median deviations are 0.02 % on
u\*, 0.04 % on the roughness length, 0.5 % on L, 0.8 % on q\* and 0.01 %
on θ\* (2.3 × 10⁻⁵ K at most). They come from what the script takes
otherwise, the humidity at 17 m and the gravity: given those the code
computes itself (its saturation humidity, with the enhancement factor of
Buck, and its gravity), the system gives back its outputs to about 10⁻⁶,
10⁻⁵ for L and 5 × 10⁻⁵ for θ\*, the value nearest 0, which follows the
skin temperature of the data, given to seven digits. The ten passes the
code iterates give the same values (`method="fixed-point"`).

On the same measurements, the IFS departs from COARE: its roughness
length is twice COARE's (a Charnock coefficient of 0.018, where the line
of Edson et al. gives about 0.012 at 10 m/s), u\* +6 %, L +20 % (less
unstable), θ\* -6 % and q\* -3 %, in medians.

## From the profiles to the duct

The profiles of temperature and humidity of COARE carry the measurements
from 17 m to any height (`coare36_temperature_at_height`,
`coare36_specific_humidity_at_height`), the pressure follows the
hypsometric equation (`wmo_hypsometric_pressure`), the vapour pressure its
definition (`wmo_vapour_pressure_definition`), and P.453 gives N
(`itu_r_p453_refractivity_total_pressure`) and M
(`itu_r_p453_modified_refractivity`), from 0.1 m to 100 m:

```python
profiles = modified_refractivity(m, a, by_coare)
return value(
    "itu_r_p453_modified_refractivity",
    "ppm",
    N=Q_(n, "ppm"),
    h=Q_(HEIGHTS[None, :], "m"),
)
```

The height of the minimum of M runs from 7.7 m to 19.0 m.

## Four ways to the duct height

| Way | Source, in the catalog | What it assumes |
|---|---|---|
| Minimum of M | the profiles of COARE 3.6, P.453 | κ = 0.4 and the stability functions of COARE; 157 = 10⁶/a, an Earth of radius about 6370 km |
| z\* of Fairall et al. (1978), equation 25 | `fairall1978_evaporation_duct_height` | κ = 0.35, α_T = 1.35, φ_T of their appendix B; 0.125 = 0.157 - 0.032 m⁻¹, the critical gradient (the same 157) and the hydrostatic term near sea level |
| z\* of Frederickson et al. (1994), equation 3 | `frederickson1994_evaporation_duct_height` | k = 0.4, no α_T, φ_s; the same 0.125; q\* in g/kg |
| Paulus-Jeske (NOSC TD 1596) | the `paulus1989_*` steps | its bulk Richardson number (wind in knots), profile coefficient and potential refractivity; the measurements at its reference height, 6 m |

Fairall et al. and Frederickson et al. take the scales: those of COARE,
the scale of mixing ratio of Fairall et al. derived from that of specific
humidity (dr = dq/(1 - q)²); and those of the IFS for Fairall et al.
Paulus-Jeske takes the measurements, at 17 and 18 m here, as if at 6 m.
Against the minimum of M, in medians over the 109 measurements:

| Way | Deviation from the minimum of M |
|---|---|
| z\* of Fairall et al., scales of COARE | +11 % |
| z\* of Frederickson et al., scales of COARE | +9 % |
| z\* of Fairall et al., scales of the IFS | +13 % |
| Paulus-Jeske | +64 % (+46 % to +75 %) |

The scales of the two algorithms change the height of Fairall et al. by
about 1 %, less than the ways differ from one another.

![The modified refractivity M along the height for one measurement, its minimum and the duct heights of the four ways; the duct heights along the series of measurements](images/evaporation-duct.png)

The script that computes these values and draws the figure is
[`docs/examples/evaporation_duct.py`](examples/evaporation_duct.py); a
test checks that the code shown here is its own and that this page gives
the values it computes.

[The same air over a young sea, a developed sea and a
swell](duct-sea-state.md) shows what the waves change to this height.

## What the chain shows

The catalog holds the alternatives side by side (two algorithms of the
surface layer, four ways to the height), each with its source, its
assumptions and its bounds; a formula appears once, in its own entry,
whatever the chain that calls it; a value beyond the bounds of its kind
is NaN unless asked, which keeps a chain from going on silently.

## References

The sources the formulations of the chain cite, and those of the
formulations and constants they use, followed through the links of the
catalog (`Catalog.uses`) and written by the script:

- Alduchov, O. A.; Eskridge, R. E. (1996). *Improved Magnus form approximation of saturation vapor pressure*. Journal of Applied Meteorology 35, 601-609. <https://doi.org/10.1175/1520-0450(1996)035%3C0601:IMFAOS%3E2.0.CO;2>
- Beljaars, A. (1992). *The parametrization of the planetary boundary layer*. ECMWF Meteorological Training Course Lecture Series (May 1992; reprinted 2002). <https://www.ecmwf.int/sites/default/files/elibrary/2002/16959-parametrization-planetary-boundary-layer.pdf>
- Beljaars, A. C. M. (1995). *The parametrization of surface fluxes in large-scale models under free convection*. Quarterly Journal of the Royal Meteorological Society, 121, 255-270. <https://doi.org/10.1002/qj.49712152203>
- Beljaars, A. C. M. and Holtslag, A. A. M. (1991). *Flux parameterization over land surfaces for atmospheric models*. Journal of Applied Meteorology, 30, 327-341. <https://doi.org/10.1175/1520-0450(1991)030%3C0327:FPOLSF%3E2.0.CO;2>
- Brutsaert, W. (1982). *Evaporation into the Atmosphere*. D. Reidel, Dordrecht.
- Buck, A. L. (1981). *New equations for computing vapor pressure and enhancement factor*. Journal of Applied Meteorology 20, 1527-1532. <https://doi.org/10.1175/1520-0450(1981)020%3C1527:NEFCVP%3E2.0.CO;2>
- Bureau International des Poids et Mesures (2019). *The International System of Units (SI), 9th edition*. BIPM, version 4.01 (June 2026). <https://doi.org/10.59161/AUEZ1291>
- Businger, J. A. (1985). *The marine boundary layer, from air-sea interface to inversion*. NCAR Technical Note NCAR/TN-252+STR, National Center for Atmospheric Research, Boulder. <https://opensky.ucar.edu/system/files/2024-08/technotes_362.pdf>
- ECMWF (2024). *IFS Documentation CY49R1 - Part IV: Physical Processes*. <https://doi.org/10.21957/c731ee1102>
- Edson, J. B., Jampana, V., Weller, R. A., Bigorre, S. P., Plueddemann, A. J., Fairall, C. W., Miller, S. D., Mahrt, L., Vickers, D. and Hersbach, H. (2013). *On the exchange of momentum over the open ocean*. Journal of Physical Oceanography, 43, 1589-1610. <https://doi.org/10.1175/JPO-D-12-0173.1>
- Fairall, C. W., Bradley, E. F., Hare, J. E., Grachev, A. A. and Edson, J. B. (2003). *Bulk parameterization of air-sea fluxes: updates and verification for the COARE algorithm*. Journal of Climate, 16, 571-591. <https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2>
- Fairall, C. W., Davidson, K. L., Schacher, G. E. and Houlihan, T. M. (1978). *Evaporation duct height measurements in the Mid-Atlantic: final report*. Naval Postgraduate School, Monterey, California, report NPS61-78-005, 15 August 1978. <https://hdl.handle.net/10945/29858>
- Fairall, C. W.; Bradley, E. F.; Rogers, D. P.; Edson, J. B.; Young, G. S. (1996). *Bulk parameterization of air-sea fluxes for Tropical Ocean-Global Atmosphere Coupled-Ocean Atmosphere Response Experiment*. Journal of Geophysical Research 101(C2), 3747-3764. <https://doi.org/10.1029/95JC03205>
- Frederickson, P. A., Davidson, K. L. and Jones, F. K. (1994). *The effect of infrared sea surface temperature measurements on evaporation duct height estimation*. Naval Postgraduate School, Monterey, California, report NPS-MR-94-003, November 1994. <https://hdl.handle.net/10945/28715>
- Holtslag, A. A. M. and De Bruin, H. A. R. (1988). *Applied modeling of the nighttime surface energy balance over land*. Journal of Applied Meteorology, 27, 689-704. <https://doi.org/10.1175/1520-0450(1988)027%3C0689:AMOTNS%3E2.0.CO;2>
- ITU-R (2017). *Recommendation ITU-R P.834-9: Effects of tropospheric refraction on radiowave propagation*. <https://www.itu.int/rec/R-REC-P.834-9-201712-I>
- ITU-R (2019). *Recommendation ITU-R P.453-14: The radio refractive index: its formula and refractivity data*. <https://www.itu.int/rec/R-REC-P.453-14-201908-I>
- Kramm, G., Amaya, D. J., Foken, T. and Molders, N. (2013). *Hans A. Panofsky's integral similarity function, at fifty*. Atmospheric and Climate Sciences, 3, 581-594. <https://doi.org/10.4236/acs.2013.34061>
- Large, W. G. and Yeager, S. G. (2004). *Diurnal to decadal global forcing for ocean and sea-ice models: the data sets and flux climatologies*. NCAR Technical Note NCAR/TN-460+STR, National Center for Atmospheric Research, Boulder. <https://doi.org/10.5065/D6KK98Q6>
- NOAA Physical Sciences Laboratory (2026). *COARE 3.6 bulk flux algorithm, Python version (coare36vn_zrf_et.py)*. <https://github.com/NOAA-PSL/COARE-algorithm/blob/bd1cac80d2dae454e699f9ef46204dfd88086a71/Python/COARE3.6/coare36vn_zrf_et.py>
- Patterson, W. L.; Hattan, C. P.; Lindem, G. E.; Paulus, R. A.; Hitney, H. V.; Anderson, K. D.; Barrios, A. E. (1994). *Engineer's Refractive Effects Prediction System (EREPS) Version 3.0*. Naval Command, Control and Ocean Surveillance Center, San Diego, Technical Document 2648, May 1994 (AD-A283 748). <https://archive.org/details/DTIC_ADA283748>
- Paulson, C. A. (1970). *The mathematical representation of wind speed and temperature profiles in the unstable atmospheric surface layer*. Journal of Applied Meteorology, 9, 857-861. <https://doi.org/10.1175/1520-0450(1970)009%3C0857:TMROWS%3E2.0.CO;2>
- Paulus, R. A. (1989). *Specification for evaporation duct height calculations*. Naval Ocean Systems Center, San Diego, Technical Document 1596, July 1989 (AD-A213 841). <https://archive.org/details/DTIC_ADA213841>
- Paulus, R. A. (1990). *Evaporation duct effects on sea clutter*. IEEE Transactions on Antennas and Propagation, 38 (11), 1765-1771. <https://doi.org/10.1109/8.102737>
- World Meteorological Organization (2024). *Guide to Instruments and Methods of Observation (WMO-No. 8), Volume I*. <https://doi.org/10.59327/WMO/CIMO/1>
