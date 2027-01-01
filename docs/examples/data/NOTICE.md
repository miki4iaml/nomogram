# Third-party data of the examples

## COARE 3.6 test data

`coare36_test.csv` holds one row in 20 of the test data of the COARE 3.6
bulk flux algorithm, `test_36_data.txt`, and of its outputs,
`test_36_output_withnowavesinput_withwarmlayer.txt`, from the repository
NOAA-PSL/COARE-algorithm (<https://github.com/NOAA-PSL/COARE-algorithm>),
directory `Python/COARE3.6`, commit
`bd1cac80d2dae454e699f9ef46204dfd88086a71`.

Columns: the inputs `jd` (day of the year), `u` (wind speed, m/s, at
`zu`, m), `ta` (air temperature, °C, at `zt`), `rh` (relative humidity,
%, at `zq`), `P` (pressure, hPa), `tsnk` (sea temperature, °C), `lat`
(latitude, degrees), `zi` (height of the boundary layer, m, 600 in the
test); the outputs `Qs` (specific humidity at the sea surface, g/kg),
`usr`, `tsr`, `qsr` (scales of wind, m/s, temperature, K, and specific
humidity, kg/kg), `L` (Obukhov length, m), `zo` (roughness length, m)
and `gust` (gustiness, m/s). Changes: the rows and columns were selected, the values rounded to
seven significant digits, and `T_skin` added, the skin temperature COARE
computes with its warm layer and cool skin, `tsg + dT_warm_to_skin -
dT_skinx` (°C): `tsg` is the sea temperature of the data at the depth
`ztsg`, to which the warm layer of the test adds `dT_warm_to_skin`, as
the latent heat of vaporization `Le` and the surface humidity `Qs` of the
outputs show (they follow from it to 2e-8 K).

`coare36_waves_test.csv` holds ten rows of the same data, with the outputs
`test_36_output_withwavesinput_withwarmlayer.txt` of the same commit: the
same columns, without `tsnk`, and the inputs `cp` (phase speed of the
dominant waves, m/s) and `sigH` (significant wave height, m). Changes: the
rows and columns were selected, the values rounded to ten significant
digits, and `T_skin` added in the same way.

`coare36_cool_skin_test.csv` holds ten rows of the same data, with the
outputs without waves, less `tsnk`, `Qs`, `zo` and `gust`, and those of
the cool skin. Further inputs: `lw_dn`
(downwelling longwave flux, W/m²) and `Ss` (salinity); further outputs:
`hsb`, `hlb` (sensible and latent heat fluxes, W/m², positive upward),
`lw_net`, `sw_net` (net longwave and shortwave fluxes, W/m², positive
downward), `Le` (latent heat of vaporization, J/kg), `rhoa` (density of the
air, kg/m³), `dT_skinx` (cooling of the skin, K) and `dz_skin` (its
thickness, m). Changes: the rows and columns were selected, the values
rounded to ten significant digits, and `T_sub` added, the temperature below
the skin, `tsg + dT_warm_to_skin` (°C).

```text
MIT License

Copyright (c) 2022 NOAA/OAR/ESRL Physical Sciences Laboratory

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## SURFRAD, Desert Rock, 14 June 2024

`surfrad_dra_2024-06-14.csv` holds one minute in ten of the daily file
`dra24166.dat` of the SURFRAD network of NOAA's Global Monitoring Laboratory
(<https://gml.noaa.gov/aftp/data/radiation/surfrad/dra/2024/dra24166.dat>,
retrieved on 2026-12-30), whose quality flags are all 0 for these rows.

Columns, averages over the minute that ends at the time given: `hour` and
`minute` (UTC); `zen`, the zenith angle of the Sun at the middle of the
minute (degrees); `direct_n`, the direct beam on a plane normal to it,
`diffuse`, the diffuse solar radiation, `uw_solar`, the solar radiation
reflected, `dw_ir` and `uw_ir`, the longwave radiation downward and upward,
`totalnet`, the net radiation (W/m²); `temp`, the air temperature (°C); `rh`,
the relative humidity (%); `pressure` (hPa). Changes: the rows and columns
were selected.

NOAA dedicates these data to the public domain (CC0 1.0 Universal). To cite
them: Augustine, J. A., DeLuisi, J. J., and Long, C. N. (2000), Bulletin of
the American Meteorological Society, 81, 2341-2357; Augustine, J. A.,
Hodges, G. B., Cornwall, C. R., Michalsky, J. J., and Medina, C. I. (2005),
Journal of Atmospheric and Oceanic Technology, 22, 1460-1472.

## Sounding of Norman, 4 May 1999

`norman_1999-05-04.csv` holds 30 levels of the sounding of Norman (Oklahoma,
station 72357), 4 May 1999, 00 UTC, from `may4_sounding.txt` of MetPy 1.7.1
(<https://github.com/Unidata/MetPy>, directory `staticdata`), which took it
from the archive of the University of Wyoming.

Columns: `p`, the pressure (hPa); `T`, the temperature, and `T_d`, the dew
point (°C). Changes: the columns were selected, and the level without a
temperature removed.

MetPy is distributed under the BSD 3-Clause License:

```text
BSD 3-Clause License

Copyright (c) 2008-2025, MetPy Developers
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## Argo float 6901032, November 2012 and January 2013

`argo_6901032.csv` holds the ascending profiles of the cycles 7 (30 November
2012, 43.38° N, 7.72° E) and 20 (22 January 2013, 42.53° N, 6.40° E) of the
file `dac/coriolis/6901032/6901032_prof.nc` of the Argo Global Data Assembly
Centre (<https://doi.org/10.17882/42182>), retrieved on 2027-01-01.

Columns: `cycle`; the adjusted values, in delayed mode and of quality flag 1,
of the pressure (dbar), the temperature (°C) and the Practical Salinity.
Changes: the columns were selected, one level in four kept below 200 dbar,
the values rounded.

Licence: Creative Commons Attribution 4.0 International
(<https://creativecommons.org/licenses/by/4.0/>). These data were collected
and made freely available by the International Argo Program and the national
programs that contribute to it (<https://argo.ucsd.edu>,
<https://www.ocean-ops.org>). The Argo Program is part of the Global Ocean
Observing System.

## Sounding of Trappes, 20 June 2026

`trappes_2026-06-20.csv` holds the 53 levels from the ground to 120.6 hPa of
the sounding of Trappes (France, station FRM00007145), 20 June 2026, 12 UTC,
from the derived parameters of IGRA 2.2, file
`derived-por/FRM00007145-drvd.txt.zip`, retrieved on 2027-01-01.

Columns: `p`, the pressure (hPa); `T`, the temperature (K); `e`, the vapour
pressure (hPa); `u` and `v`, the eastward and northward wind (m/s). Changes:
the levels and the columns were selected, and the units changed.

To cite them: Durre, I., Yin, X., Vose, R. S., Applequist, S., Arnfield, J.,
Korzeniewski, B., and Hundermark, B. (2016), Integrated Global Radiosonde
Archive (IGRA), Version 2, NOAA National Centers for Environmental
Information, <https://doi.org/10.7289/V5X63K0Q>. NOAA gives these data
without any warranty.

## Profile of ARPEGE, 20 June 2026

`arpege_trappes_2026-06-20.csv` holds the profile of the model ARPEGE Europe
of Météo-France at 48.80° N, 2.00° E, 20 June 2026, 12 UTC, from the
historical forecasts of Open-Meteo (<https://open-meteo.com>), retrieved on
2027-01-01.

Columns: `p`, the pressure (hPa); `T`, the temperature (°C); `RH`, the
relative humidity (%). The first row is the pressure at the ground, with the
temperature and the humidity at 2 m. Changes: the columns were selected, and
the level 1000 hPa, at the height of the ground, removed.

Licence: Creative Commons Attribution 4.0 International
(<https://creativecommons.org/licenses/by/4.0/>), weather data by
Open-Meteo.com, from the open data of Météo-France.
