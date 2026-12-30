# A clear day of a radiation station

SURFRAD, a network of NOAA, measures the radiation at the surface minute by
minute (Augustine et al., 2000, 2005). This page takes one clear day of one
of its stations, Desert Rock (Nevada, 36.62° N, 116.02° W, 1007 m), 14 June
2024, and computes with the catalog what the station measured. One minute in
ten is kept ([the data and their licence](examples/data/NOTICE.md)).

![Solar and longwave radiation measured at Desert Rock along the day, and computed by clear-sky formulas](images/radiation-day.png)

One day at one station does not rank the formulas: most were fitted on other
places and other days. It shows how far apart they are, and what each needs.

## The Sun

The data give the zenith angle at the middle of each minute. The declination,
the right ascension and the hour angle of WMO-No. 8 give the true angle, and
its two expressions of the refraction, below and above 75°, the apparent one.
Over the 86 moments when the Sun is up, the apparent angle is within 0.06° of
the file, the largest deviation at 88°. Without the refraction it would be
0.33°.

## The solar radiation

The station measures the direct beam on a plane that faces the Sun, and the
diffuse light. `downwelling_shortwave_flux` puts them together: 1052 W/m² at
19:40 UTC, the Sun at 13.4° from the zenith. The pyranometer of the station,
left out of the extract, reads 1070 W/m² in the file of that day. The formulas
of a clear sky need the zenith angle alone, except that of Berger and Duffie,
which also takes the irradiance outside the atmosphere: 1319 W/m² that day,
further from the Sun than on average.

| Formula | Key | at the maximum | energy of the day |
|---|---|---|---|
| Haurwitz (1945) | `haurwitz1945_clear_sky` | −4.4 % | −2.8 % |
| Robledo and Soler (2000) | `robledo_soler2000_clear_sky` | −7.8 % | −4.2 % |
| Berger and Duffie (1979) | `berger_duffie1979_clear_sky` | −14.6 % | −10.3 % |
| Adnot et al. (1979) | `adnot1979_clear_sky` | −12.4 % | −12.1 % |
| Kasten and Czeplak (1980) | `kasten_czeplak1980_clear_sky` | −18.7 % | −16.3 % |

The day is that of universal time: the end of one afternoon, then the morning
and most of the next.

## The longwave radiation of the sky

The formulas take the temperature of the air near the surface, and some its
vapour pressure, here from 3.5 to 6.2 hPa: dry air, between 7 and 16 % of
relative humidity. The measured flux goes from 315 to 359 W/m². Mean
deviations, in W/m²:

| Formula | Key | uses the humidity | Sun down | Sun up |
|---|---|---|---|---|
| Prata (1996) | `prata1996_clear_sky` | yes | −6 | +10 |
| Konzelmann et al. (1994) | `konzelmann1994_clear_sky` | yes | −2 | +16 |
| Idso (1981) | `idso1981_clear_sky` | yes | +2 | +17 |
| Angstrom (1918) | `angstrom1918_clear_sky` | yes | +0 | +20 |
| Brutsaert (1975) | `brutsaert1975_clear_sky` | yes | −29 | −9 |
| Dilley and O'Brien (1998) | `dilley_obrien1998_clear_sky` | yes | −28 | −13 |
| Satterlund (1979) | `satterlund1979_clear_sky` | yes | +14 | +35 |
| Brunt (1932) | `brunt1932_clear_sky` | yes | −38 | −21 |
| Monteith and Unsworth (1990) | `monteith_unsworth1990_clear_sky` | no | +31 | +55 |
| Swinbank (1963) | `swinbank1963_clear_sky` | no | +50 | +82 |
| Idso and Jackson (1969) | `idso_jackson1969_clear_sky` | no | +54 | +87 |

The three formulas of the temperature alone, which cannot tell a dry air from
a moist one, are the highest here. Every formula stands higher against the
measurement with the Sun up than with the Sun down, by 15 to 33 W/m²: over the
day, the radiation of a black body at the air temperature varies by 111 W/m²,
the flux measured by 44 W/m².

## The balance

The net flux is the solar and longwave radiation received less what the
surface reflects and emits: `net_downward_shortwave_flux`,
`net_downward_longwave_flux`, then
`net_downward_radiative_flux_from_net_fluxes`, all positive downward. It stays
within 0.8 W/m² of the net flux of the file, from −132 W/m² to 555 W/m², 130
W/m² on average. At the maximum the surface reflects 21 % of the solar
radiation (`surface_albedo`).

At night the instruments of the solar radiation read slightly below zero. A
negative flux has no meaning for the formulas, which then give no value: the
example sets these readings to zero, as the station does before its own
balance.

The script [docs/examples/radiation_day.py](examples/radiation_day.py)
computes every value of this page and draws the figure.

## References

- Augustine, J. A., DeLuisi, J. J., and Long, C. N. (2000): SURFRAD, a
  national surface radiation budget network for atmospheric research.
  *Bulletin of the American Meteorological Society*, 81, 2341-2357.
- Augustine, J. A., Hodges, G. B., Cornwall, C. R., Michalsky, J. J., and
  Medina, C. I. (2005): An update on SURFRAD, the GCOS surface radiation
  budget network for the continental United States. *Journal of Atmospheric
  and Oceanic Technology*, 22, 1460-1472.
