# A rain of ten years, by several formulas

Which rain falls in one hour, on average once in ten years? Every country has
its own relation between the **intensity** of the rain, its **duration** and
its **return period** (an IDF relation). This page computes the same rain with
seven of them, then says why the numbers are not directly comparable.

![Intensity of the rain of ten years by duration, then the same curves divided by their value at 24 hours](images/extreme-rainfall.png)

| Relation | Key | 1 h | 6 h | 24 h | 1 h over 24 h |
|---|---|---|---|---|---|
| India (Kothyari et al. 1990) | `kothyari1990_intensity_india_without_depth` | 63.6 | 18.1 | 6.9 | 9.3 |
| Northern India (Ram Babu et al. 2006) | `ram_babu2006_intensity_northern_india` | 53.9 | 13.1 | 3.7 | 14.4 |
| Western India (Ram Babu et al. 2006) | `ram_babu2006_intensity_western_india` | 59.7 | 15.1 | 4.2 | 14.1 |
| Southern India (Ram Babu et al. 2006) | `ram_babu2006_intensity_southern_india` | 65.5 | 15.6 | 3.9 | 16.9 |
| Sweden (Dahlström 2010) | `dahlstrom2010_intensity_sweden` | 25.7 | 6.9 | 2.7 | 9.6 |
| Sweden (Dahlström 2021) | `dahlstrom2021_depth_sweden` | 26.8 | 7.3 | 2.5 | 10.8 |
| London (Dahlström 2021) | `dahlstrom2021_depth_london` | 26.4 | 7.2 | 2.4 | 10.8 |

Mean intensities over the duration, in mm/h. Those of Dahlström (2021) are
depths, divided here by the duration (`astee2017_mean_rainfall_intensity`).

## The level, then the shape

The first three columns tell **how much** it rains: that is the climate of the
place, and no relation holds in the country of another. The last one tells
**how fast the intensity falls** when the rain lasts: that is the shape of the
curve. The Spanish norm 5.2-IC gives the shape alone
(`norma_5_2_ic_intensity_factor`), from an index read on a map: the intensity
of one hour over that of the day. For an index of 10, one hour rains 8.8 times
as hard as 24 hours.

For the same country, India, the two studies give close intensities at one
hour and differ by a factor of 1.6 to 1.8 at 24 hours.

## What "the rain of 24 hours" means

| Source | Its rain of 24 hours, or of the day |
|---|---|
| Kothyari et al. (1990) | the input `P_24` of its other relations: the 24-hour rain of return period **2 years**, whatever the return period asked |
| Spanish norm 5.2-IC | the intensity of the **day** of the return period asked; its factor is 1 at 28 hours, not at 24 |
| Al Mamun et al. (2018), one-third rule | the rain of a **day** of the calendar |
| Hershfield (1961) | tells both apart: the largest rain of any 24 hours is 1.13 times that of a fixed day, on average |

Two kinds keep them apart: `MaximumRainfallDepth`, for a duration placed where
the rain is largest, and `MaximumDailyRainfallDepth`, for a day that begins at
a fixed hour. For a rain of the day of 100 mm, `hershfield1961_24_hour_depth_from_day`
gives 113 mm in 24 hours, and `al_mamun2018_depth_one_third_rule` 34.7 mm in
one hour.

## What "ten years" means

A return period counts either the years whose **largest** rain exceeds a value
(`ReturnPeriod`), or **every** rain that exceeds it, several a year if need be
(`PartialSeriesReturnPeriod`). The relations of Chow (1953) lead from one to
the other:

| Largest rain of each year | Every rain |
|---|---|
| 2 years | 1.44 years |
| 5 years | 4.48 years |
| 10 years | 9.49 years |
| 50 years | 49.50 years |

Beyond ten years, the difference no longer counts. Below, it does: a rain that
comes back every year, counting every rain, is the largest of its year once in
1.58 years. Kothyari et al. count the largest rains; Ram Babu et al. and
Dahlström do not say.

## Where a relation stops

- That of Kothyari et al. holds from 1 to 24 hours and from 2 to 100 years:
  outside, nomogram gives no value.
- For southern India, the depth of Ram Babu et al. stops growing: 95.1 mm at
  10.4 hours, 93.2 mm at 24. A longer rain cannot bring less water: past that
  duration, the relation no longer describes a depth.
- All of them give the rain at a point. Over a catchment, the mean is smaller:
  `ArealReductionFactor` lists the formulas of this reduction.

The script [docs/examples/extreme_rainfall.py](examples/extreme_rainfall.py)
computes the values of this page and draws the figure.

## References

- Al Mamun, A., bin Salleh, M. N., and Noor, H. M. (2018): Estimation of
  short-duration rainfall intensity from daily rainfall values in Klang
  Valley, Malaysia. *Applied Water Science*, 8, 203.
- Chow, V. T. (1953): *Frequency Analysis of Hydrologic Data with Special
  Application to Rainfall Intensities*. University of Illinois Engineering
  Experiment Station, Bulletin 414.
- Dahlström, B. (2010): *Regnintensitet: en molnfysikalisk betraktelse*.
  Svenskt Vatten Utveckling, report 2010-05.
- Dahlström, B. (2021): Cloud Physical and Climatological Factors for the
  Determination of Rain Intensity. *Water*, 13, 2292.
- Hershfield, D. M. (1961): *Rainfall Frequency Atlas of the United States*.
  U.S. Weather Bureau, Technical Paper 40.
- Kothyari, U. C., Verma, S. K., and Garde, R. J. (1990): Rainfall intensity
  duration frequency analysis. *MAUSAM*, 41, 3.
- Ministerio de Fomento (2016): *Norma 5.2-IC, drenaje superficial*. BOE 60,
  10 March 2016.
- Ram Babu, Dhyani, B. L., and Kumar, N. (2006): Development of Rainfall
  Intensity-Duration-Return Period Equations and Nomographs of India. *14th
  International Soil Conservation Organization Conference*, Marrakech.
