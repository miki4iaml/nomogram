# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Family `radiation`: the black body. The Planck law by wavelength, in
  radiance and in exitance, with its Wien and Rayleigh-Jeans
  approximations; the Stefan-Boltzmann law; the Wien displacement law by
  wavelength, frequency and wavenumber; the brightness temperature, and
  its Rayleigh-Jeans form, used by part of microwave radiometry, a kind of
  its own.
- Family `sun-moon-geometry`: the position of the Sun by the approximate
  formulae of the Astronomical Almanac that WMO-No. 8 gives, by the series
  of Spencer (1971) and by those of FAO-56; equation of time, hour angle,
  sunset, zenith angle, refraction, air mass; the flux at the top of the
  atmosphere, at an instant and over a day.
- Family `surface-radiation`: the shortwave, longwave and net fluxes at
  the surface and their balances; the solar radiation from the sunshine
  duration (Angstrom) and the net radiation of FAO-56; the longwave
  radiation of the sky, clear or cloudy (Anderson 1954, König-Langlo and
  Augstein 1994); the albedo of the sea; the net longwave flux over it.
- Family `geodesy`: the geocentric latitude from the geodetic one and back,
  and the geocentric Cartesian coordinates of a point (EPSG method 9602), on
  the ellipsoid WGS 84. `docs/rosetta.md` tells the geodetic, geocentric,
  astronomical and geographic latitudes and longitudes apart.
- The radiation balance at the top of the atmosphere: outgoing shortwave
  and longwave fluxes, planetary albedo, net fluxes; and what the
  atmosphere absorbs between the top and the surface.
- A guide, `docs/radiation-day.md`: a clear day of a SURFRAD station, the
  position of the Sun, the solar and longwave radiation of a clear sky by
  sixteen formulas and the radiation balance, against the measurements.
- `docs/rosetta.md` gathers the origins, directions and signs of the angles
  and of the fluxes, with the conversions from other conventions.
- The solar radiation on a tilted surface: the angle of incidence of the
  Sun, from its hour angle or from its azimuth, the direct beam projected
  on the surface, the diffuse light of the sky (isotropic, or by the models
  of Hay, Davies, Klucher and Reindl and of Perez et al., 1990), the light
  the ground reflects, and their sum. A system gives the five steps of the
  model of Perez in one call.
- The azimuth of the Sun or of another celestial body, clockwise from
  north, and its elevation, negative below the horizon. A search for
  "altitude" or "elevation" tells this angle from the lengths of the same
  names.
- The diffuse fraction of the solar radiation, from the clearness index
  alone or with the air mass (Ruiz-Arias et al. 2010), and a system that
  splits a global flux into its direct and diffuse parts.
- The direct flux of the Sun from the transmittance of the atmosphere, 0
  with the Sun below the horizon, where the transmittance has no value; the
  global flux is then the diffuse one.
- The part of the solar disk hidden by an eclipse (IFS CY50R1), from the
  angular radii of the Sun and of the Moon and the angle between them.
- A piecewise definition may compare several inputs
  ([the guide](docs/catalog.md#piecewise-definitions)): the first condition
  that holds gives the value.
- The evaporation duct height of the Paulus-Jeske model in a calm: 0 below
  0.01 knot, where its bulk Richardson number has no value.
- A physical domain may exclude an end of its bounds (`excluded`,
  `ValidityDomain.excluded`), where the formula divides by zero: the
  horizon, for the formulas divided by the cosine of the zenith angle.
- Family `atmospheric-optics`: the Beer-Lambert law; the optical depth,
  single scattering albedo and asymmetry factor of aerosols and of their
  mixtures, and their delta scaling; the Henyey-Greenstein phase function;
  the Angstrom law; two Rayleigh optical depths (Hansen and Travis 1974,
  Bodhaine et al. 1999); the optical depth and the longwave emissivity of
  a water cloud, from its liquid water path (Stephens 1978).
- The Moon, in the family `sun-moon-geometry`: its position and distance by
  the leading terms of Van Flandern and Pulkkinen (1979), its phase angle
  and illuminated fraction.
- Family `moonlight`: the illuminance of the Moon, the luminance of the
  moonlit sky (Krisciunas and Schaefer 1991), the reflectance and the
  irradiance of its disk.
- Family `sky-radiation`: the longwave and the solar radiation of a clear
  sky by nineteen formulas, from Angstrom (1918) to Robledo and Soler
  (2000), and the effect of the clouds on both; the photosynthetically
  active radiation; other formulas of the net longwave flux and of the
  albedo of the sea.
  They are read in reviews and in the code of other tools: their original
  references are marked `to-confirm`.
- Six air masses down to the horizon, Kasten and Young (1989) among them,
  for the true or for the apparent zenith angle; the declination of
  Cooper (1969).
- Family `multispectral`: the calibration of Landsat and Sentinel-2
  images, from the digital number to a radiance, a reflectance or a
  brightness temperature; the reflectance factor of Nicodemus et al.
  (1977); seventeen spectral indices of vegetation, water, snow and fire,
  the NDVI among them, each kind of index a kind of its own.
- Family `land-surface-temperature`: the temperature of the land from
  thermal images, by inversion of the radiative transfer, by single-channel
  and mono-window algorithms and by split windows for Landsat 8 and GOES-R;
  the emissivity of a surface and its vegetation area fraction from the
  NDVI. The unit g/cm2 for a mass per area.
- An input can name its spectral band (`Variable.band`, key `band` in the
  catalog), by the common names of STAC
  (`nomogram.semantics.SPECTRAL_BANDS`): the red and the near infrared of
  an index are told apart by the search, the detection of duplicates,
  compositions, calls, systems and `compare`, which takes a value by kind
  and band (`"ReflectanceFactor:red"`).
- Family `clouds`: the humidity at which clouds and cirrus form, the number
  and the size of droplets and ice particles, the overlap of the clouds of
  two layers, the extinction of air, cloud, rain and snow, from which, with
  that of the aerosol, `ecmwf_ifs_visibility` gives the visibility (IFS
  CY50R1); the optical
  depth of a contrail (Schumann 2012); the infrared emissivity and optical
  depth of a cloud seen by a satellite (NOAA). Some references are marked
  `to-confirm`.
- The relative humidity over ice from the one over water, and back; the
  relative humidity of the IFS, over water, ice or both by the temperature,
  a kind of its own. The units m-3, cm-3 and ug/m3.
- The energy of the phase changes in the IFS: the latent heat, the
  saturation specific humidity and its slope over water, ice or both; the
  temperature and the condensate after the saturation adjustment; the moist
  static energy, for a closed and for an open system, and the form the
  model conserves; the specific heat and the virtual temperature of air with
  cloud and precipitation; the enthalpy flux at the surface.
- Family `rain`: the number of raindrops by diameter in the distributions of
  Marshall and Palmer (1948), Joss et al. (1968), Moumouni et al. (2021,
  Benin) and Kelkar (1961), and their mean diameters;
  the fall speed and the axis ratio of a drop; the radar equation, the
  height, the range and the velocity limits of a radar beam; ten relations
  between the reflectivity factor and the rate of rain, snow or hail (FMH-11);
  the rain rate from a polarimetric radar (JPOLE); the attenuation of radio
  waves by rain (ITU-R P.838-3); the start of the rain in a cloud
  (Khairoutdinov and Kogan 2000; Kessler 1995); its kinetic energy (RUSLE2). Some references are marked
  `to-confirm`. The units mm, mm-1, mm/h, mm6/m3, degree/km, s-1, W, J/m3,
  kg/(m3 s), g/(m3 s) and MJ/(ha mm).
- Tropical and monsoon rain: the reflectivity factor over the equatorial
  oceans (Thompson et al. 2015) and at New Delhi (Srivastava and Kapoor
  1961); the shape and the slope of the size distributions of the Western
  Ghats (Murali Krishna et al. 2021) and of Gadanki (Abhijeet et al. 2023);
  the median diameter of Kelkar (1961).
- The exponential size distribution of the raindrops from their water
  content and their reflectivity factor (Waldvogel 1974).
- The axis ratio of raindrops of Thurai et al. (2007); the ground distance
  of a radar target; the vertically integrated liquid of a layer.
- The Earth rotation angle and the Greenwich mean sidereal time, and the
  zenith hydrostatic delay of radio waves, of the IERS Conventions (2010).
- The roughness Reynolds numbers for heat and humidity of the LKB model of
  the sea surface (Liu, Katsaros and Businger 1979).
- The extinction of fog from its water, by Kunkel (1982).
- Family `visibility`: the meteorological optical range, from the extinction
  coefficient, a transmissometer or a light (WMO-No. 8), a kind of its own
  beside the visibility for a contrast of 0.02; the contrast of a distant
  object; the visual range of a light (Allard's law); the runway visual
  range and the illuminance threshold of the eye, of WMO and of the FAA;
  the visibility for aeronautical purposes, in one direction;
  the intensity of ships' lights (33 CFR 84.14); the attenuation of optical
  links by fog, haze and rain (ITU-R P.1814-1). The units cd and nautical
  mile.
- Family `visibility`, continued: the visibility factor of a grey object
  against the sky and of a mark on the ground, its apparent contrast, and
  the errors of the visual ranges that a transmissometer gives (Douglas and
  Booker 1977); the effective intensity of a flashing light (Blondel and
  Rey); the attenuation of optical links by wet and dry snow (ITU-R
  F.2106-1); the extinction by haze from its particles (IMPROVE, original
  equation) and the deciview index (40 CFR 51.301). The units Mm-1, m2/g
  and m3/kg, and the QUDT kind of the specific volume.
- Family `visibility`: the snowfall rate from the visibility, for dry or wet
  snowflakes, and the visual range by day from that of a light at night, for
  the same air (Rasmussen et al. 1999).
- The units and the QUDT kinds of hydrology: the year (365.25 days), the
  depths of water per day, year or hour, areas and discharges, the
  L/(s ha) of the drainage of rain, the tonne per hectare; links to the CF
  standard names of the water of the soil, the snow, the runoff and the
  evaporation. The month is left out: its length varies.
- The units and the QUDT kinds of the sea: the period, the wavenumber and
  the spectrum of waves (m2/Hz), their power per metre of crest (kW/m), the
  speed of a tide (degrees per hour), the bar and the decibar, the heat
  content (J/m2), the dissipation of turbulence (W/kg), the strength of ice
  (N/m) and its degree-days (K d); links to the CF standard names of the
  waves, the tides, sea water and sea ice.
- Logarithmic units: a reflectivity factor is taken and written in dBZ as
  well as in mm6/m3, a differential reflectivity in dB as well as a ratio;
  attenuations are in dB/km. `ureg` knows `dBZ`, defined as in MetPy.
- Named assumptions: an assumption that several formulations share has an
  entry in the section `assumptions` of the catalogue, with a definition,
  its sources and the assumptions it implies (ideal gas, hydrostatic equilibrium,
  constant flux layer...). `search(assumption="ideal_gas")` finds the
  formulations under it, whatever the words of their sources; the legend
  gives them, and `stats` counts the formulations that declare some
  (`Catalog.assumptions`, `NamedAssumption`).
- Named assumptions for a neutral stratification, a kinematic wave and
  independent events; the steady state now covers the water, the ice and
  the ground as well as the air, and the layer of Ekman, a steady and
  uniform flow and a sea limited by the fetch imply it.
- The assumptions of the formulas of water vapour, moist air, the
  atmosphere, contrails, radio refractivity and sea water, read in their
  sources: ideal gas, dry air, hydrostatic equilibrium... Three more are named:
  isentropic transformation, gravity as the inverse square of the distance,
  saturation over liquid water in the plume of an aircraft.
- The assumptions of the formulas of the boundary layer and of the
  evaporation duct, read in their sources. Eight more are named: Monin-Obukhov
  similarity with the steady state and the horizontal homogeneity it implies,
  constant latent heat, specific heat of dry air, buoyancy flux of dry air,
  air saturated at the surface, constant roughness length.
- The assumptions of the formulas of radiation, the Sun and the Moon,
  moonlight, the optics of the atmosphere and the radiation of the sky and of
  the surface, read in their sources. Eleven more are named, among them the
  black body, the plane-parallel atmosphere, straight rays, clear sky and
  values near the ground taken for the whole air column.
- The assumptions of the spectral indices and of the land surface temperature,
  read in their sources: among them, whether the reflectances are those of the
  surface or at the top of the atmosphere. Two more are named: the Lambertian
  reflection and the view near the nadir.
- The assumptions of the formulas of clouds, rain and weather radar, with
  names for the scattering (Rayleigh, spherical particles, none), the drops
  (no truncation of their sizes, fall speed as a power of the diameter,
  equilibrium shape, one size distribution for each rain rate) and the
  spherical Earth.
- Family `precipitation-frequency`: the rainfall intensity by duration and
  return period (IDF). The general form and those of Koutsoyiannis et al.
  (2024) and Ulrich et al. (2020), whose parameters the user gives;
  relations fitted in India (Kothyari et al. 1990, Ram Babu et al. 2006),
  Sweden and London (Dahlström 2010, 2021); the intensity factor of the
  Spanish norm 5.2-IC. Each says where its data come from. With them, the
  laws of Gumbel and of extreme values, the frequency factor, plotting
  positions, the risk over several years, and the form of Montana.
- From the rain of a day to that of a shorter duration, from a fixed day to
  any 24 hours, and from a point to an area (Leclerc and Schaake 1972,
  Koutsoyiannis and Xanthopoulos 1999, Spanish norm 5.2-IC); the probable
  maximum precipitation by the statistical method of Hershfield.
- Family `runoff`: from the rain to the peak discharge of a small
  catchment. The curve number method of the NRCS; times of concentration and
  lag (SCS, sheet flow, type of Kirpich, Spanish norm 5.2-IC, Caquot); the
  peak discharge by the rational method, by the Spanish norm, by the method
  of Caquot and by the triangular hydrograph of the SCS. Four systems chain
  them; two solve the loop between the rain and the time of concentration.
- Response of a catchment, in the same family: times of concentration of
  Kerby, Giandotti, Passini and Bransby-Williams; the time of the wave and
  that of the water down a plane (Beven 2020); the linear reservoir, its
  recession, the cascade of Nash and the routing step of Muskingum; the
  compactness of Gravelius, the topographic index and the deficits of
  TOPMODEL; the volume of a retention basin (ASTEE 2017). A named
  assumption, `linear_reservoir`.
- Family `soil-water`: the water a soil holds at a suction and how it lets
  it flow (Brooks and Corey 1964, Clapp and Hornberger 1978, van Genuchten
  1980); the infiltration of the rain by Horton, Green and Ampt and Philip,
  with the time to ponding; the flux of Darcy, the infiltration and the
  surface runoff of a grid box in the IFS CY50R1. A system gives the
  infiltration of a constant rain after ponding. Five named assumptions,
  among them `sharp_wetting_front` and `no_retention_hysteresis`.
- Family `evapotranspiration`: the reference evapotranspiration of FAO-56 in
  its revision of 2025, with a system that starts from the weather of a day;
  that of a tall crop (ASCE 2005); the evaporation of open water (Penman 1948
  and 1956); the formulas of Priestley and Taylor, Makkink, Turc, Hargreaves
  and Samani, Thornthwaite and Hamon. Two named assumptions,
  `well_watered_surface` and `no_advected_energy`.
- What a catchment evaporates over many years, from its precipitation and the
  potential evapotranspiration: the formulas of Schreiber, Ol'dekop, Budyko,
  Turc and Mezentsev, Tixeront and Fu, and Zhang; the runoff that is left, and
  the aridity index of the UNEP. A named assumption,
  `no_change_in_stored_water`.
- Family `ocean-waves`: the heights of a sea state, H1/3 and Hm0 kept apart,
  the highest tenth and the most probable highest wave; length, phase speed
  and group speed of waves at any depth; steepness; speed and length of the
  waves at the peak of a spectrum. Three named assumptions, `linear_waves`,
  `deep_water` and `rayleigh_wave_heights`.
- The sea state in the family `boundary-layer`: two wave ages, the wind sea
  and the swell of the ECMWF, and the roughness of the sea from its waves, by
  Edson et al. (2013), COARE 3.6, Taylor and Yelland (2001) and the wave
  model of the ECMWF. The system `coare36_surface_layer_waves` solves the
  loop of COARE 3.6 over a known sea state, as its code does.
- Family `sea-surface-temperature`: the cool skin of the sea, its thickness,
  its heat loss and its temperature, the sunlight it absorbs, and the
  temperature within the layer the sun warms (Kang et al. 2024, the IFS,
  COARE 3.6). The system `coare36_surface_layer_cool_skin` solves the loop of
  COARE 3.6 from the temperature below the skin, as its code does by default.
- Guide [The evaporation duct over a young sea, a developed sea and a
  swell](docs/duct-sea-state.md): what the waves and the cool skin change to
  the height of the duct, by four laws of the roughness and three ways to
  the height.
- Family `tides`: the mean longitudes of the Moon, of the Sun, of their
  perigees and of the lunar node (IERS Conventions 2010), the argument of a
  constituent from its Doodson multipliers, its height at a port, the nodal
  corrections of M2, the equilibrium tide of the Moon and of the Sun, and
  the tidal coefficient. Not for navigation.
- Family `sea-water-state`: the density of sea water under pressure (EOS-80),
  its freezing temperature, the speed of sound (Chen and Millero 1977), the
  change of temperature with the pressure, the depth from the pressure, and the
  square of the buoyancy frequency between two levels (TEOS-10).
- Family `wind-sea`: the spectra of Pierson and Moskowitz (1964) and of
  JONSWAP, the growth of the waves with the fetch and the duration of the
  wind, the energy flux of a sea and the height above which a wave breaks.
- Family `hydrography`: the reduction of a sounding to the datum, and the
  uncertainties of depths and positions, those of a survey and those the
  standard S-44 of the IHO accepts.
- Family `ocean-dynamics`: the Coriolis parameter, the geostrophic currents
  from the slope of the sea or between two stations, the thermal wind, the
  heat content of a layer, the steric change of the global sea level, the
  speed of the internal waves and the radius of deformation.
- In `ocean-dynamics`, the current the wind drives, by Ekman's theory, and
  the volume it carries; in `ocean-waves`, the velocity of the water
  under a wave, the part of its pressure a depth receives, and the Stokes
  drift with the depth.
- Family `ocean-models`: simplified equations of state of sea water, the
  vertical mixing from the Richardson number, the friction on the bottom
  and the effect of the current on the stress of the wind.
- Family `ocean-profiles`: the speed of sound in the profile of Munk, its
  gradient and its critical depth, the curvature of a sound ray, the
  cutoff of the sound ducts, the deep thermocline, the deepening by
  convection, and the mixing and the dissipation of the turbulence.
- Family `ocean-optics`: the part of the sunlight that reaches a depth of
  the sea, its attenuation from the chlorophyll or from the absorption
  and the backscattering, the euphotic depth and the Secchi depth.
- Family `ocean-numerics`: the vertical coordinates of the models of the
  ocean (z*, ROMS, ORCA2) and their stretching, the viscosity of
  Smagorinsky and the limits of stability; and the linear friction on
  the bottom, in `ocean-models`.
- Family `sea-ice`: the thickness of the ice from the freezing degree
  days, its conductivity, its strength, its albedo with and without
  snow, and the level of the sea without its weight.
- Two provisional kinds, each with its pull request to QUDT:
  `TransferResistance` (qudt/qudt-public-repo#1655), in s/m, and
  `PsychrometricConstant` (#1656), in kPa/K. QUDT's `RadiusOfCurvature`
  joins the bundled subset, with fifteen CF standard names of the sea and
  of the resistances to evaporation.
- Family `hydrology`, an aggregate of the extreme rainfall, the water in the
  soil, the runoff and the evapotranspiration.
- Family `snow`: the snow in the precipitation of a month, the probability
  that the precipitation is snow (Jennings and Molotch 2019), the density of the
  fresh snow (Crocus), the snow water equivalent from the density or from the
  depth (Hill et al. 2019), the snowmelt by the degree-day method and during
  rain (US Army Corps of Engineers). A named assumption, `melting_snowpack`.
- Family `open-channel-flow`: the speed and the discharge of a river or a canal
  (Manning, Chézy, Darcy and Weisbach) and the links between their friction
  coefficients, the equation of Colebrook, the Froude number, the critical
  depth and the least energy, the discharge over a weir, and the rating curve
  of a gauging station. A system gives the velocity in a pipe or a channel from
  its slope. Two named assumptions, `steady_uniform_flow` and
  `rectangular_channel`.
- Family `groundwater`: the flow through an aquifer (Darcy), its transmissivity
  and storage coefficient, the hydraulic conductivity from the permeability or
  from the grains (Kozeny and Carman), and the wells: pumping tests at steady
  state (Dupuit and Thiem, with the correction of Jacob), the drawdown in time (Theis, Cooper and Jacob), the
  well function (Kumbhakar and Singh 2024). Two named assumptions,
  `uniform_aquifer` and `fully_penetrating_well`.
- Family `crop-water`: the evapotranspiration of a crop, with enough water or
  not, its coefficients for the climate, the water that a soil holds for the
  roots and for the evaporation, the reduction of both when it dries (FAO-56
  Rev. 1), and the rain that saturates a canopy (Gash).
- Family `surface-resistance`: the resistances of the air, of a canopy and of
  a bare soil to the evaporation (FAO-56 Rev. 1, IFS CY50R1, ISBA, Sellers
  1992, dry layer of Martí et al. 2026), the effect of the light, the soil
  water, the dryness and the temperature of the air on the stomata, the water
  that the leaves hold, the evaporation through the resistances, the
  Penman-Monteith equation, the psychrometric constant and the hourly
  reference evapotranspiration.
- Family `soil-heat`: the heat flux into the soil, from the change of its
  temperature, over a month or an hour (FAO-56 Rev. 1) and under
  vegetation (Choudhury), and the thermal conductivity of a soil, dry, wet
  or frozen (Johansen 1975).
- The conduction of heat elsewhere: the thermal conductivity of the snow
  (Sturm et al. 1997, Yen 1981, Jordan 1991, IFS), the thickness of the ice
  that grows under snow, and the thermal expansion, the viscosity and the
  thermal conductivity of sea water (COARE 3.6, IFS, Sharqawy et al. 2010,
  Castelli et al.).
- The convection in the sea: the buoyancy it loses with its heat, its
  Obukhov length and its convective velocity scale; the Bowen ratio of a
  wet surface.
- Family `convection`: the lapse rates of saturated air, the height of the
  condensation level, the temperature of a saturated parcel that rises, its
  buoyancy, the energy it gains across a layer and the upper bound of the
  updraught; the K, Vertical, Cross and Total Totals, Showalter and lifted
  indices; the precipitable water of a layer; the Deardorff velocity and the
  entrainment at the top of the mixed layer.
- A guide, `docs/sounding-column.md`: the precipitable water, the CAPE and the
  CIN of a sounding, summed over its layers.
- A guide, `docs/thermodynamic-diagrams.md`: a radiosonde sounding and the
  profile of a model on four diagrams (emagram, skewed emagram, tephigram,
  Stüve), what the step of the saturated ascent changes in the CAPE, and the
  hodograph.
- In `convection`, the lifting condensation level and the lifting deposition
  level of Romps (2017): temperature, pressure and height, from equations
  with constant specific heats, solved numerically; the system
  `romps2017_lifting_levels` gives them from the pressure, the temperature
  and the relative humidity. In `water-vapour`, the saturation vapour
  pressures over water and over ice that they use.
- In `convection`, the temperature of an unsaturated parcel that rises, the
  temperature on a pseudoadiabat at a pressure, the difference of two winds
  that forecasters call shear, the bulk Richardson number of a thunderstorm
  and its shear term, and a kind for the convective inhibition.
- In `atmosphere`, the components of the wind from its speed and direction.
- Family `ocean-acoustics`: the speed of sound from the depth (Coppens 1981,
  Medwin 1975); the angle of a ray, its distance through a layer and its skip
  distance; the limiting ray, the transition range and the number of modes of
  a duct; the critical angle of the sea bed; the range of the convergence
  zone; the absorption of sea water (Thorp, Mellen, Ainslie and McColm), the
  loss per bounce in a surface duct and the transmission loss.
- In `radio`, the longest wavelength a radio duct traps (Purves 1974).
- A kind from QUDT, `Acidity`, for the pH of sea water.
- A guide, `docs/sound-ducts.md`: the ducts of two profiles of an Argo float.
- In `moist-air`, the formulas of Bolton (1980): the temperature of the
  condensation level, the potential temperature of moist air, the
  pseudo-equivalent potential temperature, a kind of its own, and the
  wet-bulb potential temperature.
- Family `sediment`: the shear stress that moves the grains of a river bed
  (Shields) and the scour of a contracted channel, the bedload (Meyer-Peter and
  Müller, Wong and Parker), the width, depth and velocity of a river from its
  discharge (Leopold and Maddock), and the soil loss of a slope (universal soil
  loss equation, slope factors of RUSLE2).
- The extreme rainfall of western India (Kothyari et al. 1990) and of its
  central and eastern zones (Ram Babu et al. 1979), and the travel time of a
  flow over land of the Federal Aviation Administration.
- The return period of the annual maximum and the one that counts every
  event are two kinds, with the relations of Chow (1953) between them.
  Neither is the duration of the rain.
- Kinds for the depth of precipitation and of rain, linked to their CF
  names.
- The assumptions of the formulas of visibility, with names for the uniform
  extinction along the path, the scattered light lost and the gamma size
  distribution of the drops.
- A guide, `docs/extreme-rainfall.md`: the rain of ten years by seven
  relations, what each calls the rain of 24 hours and which return period it
  counts.
- A guide, `docs/ecmwf-variables.md`: the quantity kind, the sign and the
  accumulation of variables of ERA5 and ERA5-Land, by `paramId`; two formulas
  from a mass of precipitation to its depth and from a mass flux to a rate.
- `search(assumption="regional_fit")` lists the formulas fitted on the
  measurements of one place or region; each names it, in the assumptions
  its legend shows.
- The solar radiation averaged over a day, under any sky or a clear one, has
  its own two kinds: a formula made for an instant no longer passes for one
  of a day.
- The largest of several values, `max(a, b, ...)`, in the expressions of
  the catalog.
- `docs/rosetta.md` tells how to read the angles, the cloud cover and the
  scales of images described in STAC. Links to the CF standard names
  `sensor_zenith_angle`, `sensor_azimuth_angle`, `barometric_altitude` and
  `visibility_in_air`.
- General equations ([the guide](docs/catalog.md#general-equations)): the
  relations written with derivatives that formulas come from, in a section
  of their own (`general_equations`, `nomogram.general`), displayed and
  searched, never evaluated. Sixteen to begin with: hydrostatic,
  Clausius-Clapeyron, the gradients of wind and of potential temperature in
  the surface layer, radiative transfer, attenuation of a beam, conduction
  of heat (Fourier), law of Darcy, radial flow to a well, infiltration,
  balance of the water stored, adiabatic change of temperature, buoyancy
  frequency, curvature of rays, geostrophic balance, Ekman balance. 140
  formulations say which one they come from, under which conditions and
  whether exactly (`special_case_of`), each link checked by a computation.
  `Catalog.special_cases_of` and `Catalog.formulations_supposing` tell the
  formulas that come from an equation from those that suppose it; the
  search field `general_equation` finds the former.
- `nomogram.sensitivity`: the effect on a result of changes the caller gives
  for its inputs, one at a time or together, for a formulation, a
  composition, a numerical inverse or a system. A change is added, relative
  or a factor (`Change`); the result is computed again, never approximated,
  and remarks say where a side leaves a domain or has no solution. A
  coefficient changes when named by its formulation
  (`"sonntag1990_magnus.A"`), wherever the target uses it, and so do the
  constants that are properties of matter; those of the SI and the
  conventions stay fixed. The derivatives are exact, through compositions,
  numerical inverses and systems, and a remark says where an effect is far
  from the derivative times the change. Over a range (`over`), it gives the
  lowest and the highest result and where they are. Guide: `docs/sensitivity.md`.
- `nomogram.uncertainty`: the uncertainty budget of a result whose inputs carry
  an uncertainty (`propagate`), by the law of propagation of the GUM, with
  correlations, effective degrees of freedom and the correlations of the outputs
  of a system, or by a Monte Carlo method. The first order is checked against
  the formula each time. An `Uncertainty` says what it is: standard, expanded,
  an interval or limits. Guide: `docs/uncertainty.md`.
- `nomogram.sobol.sobol_indices`: the share of the variance of a result that
  each input explains, alone and with the others, over ranges where two to six
  inputs or coefficients vary together.

### Changed

- The temperature of the lifting condensation level of the IFS
  (`ecmwf_ifs_lcl_temperature`) has no value for a dew point above the
  temperature.
- The osmotic coefficient of sea water (`dickson2007_osmotic_coefficient`)
  states its domain in molality, 0.52 to 1.334 mol/kg, and gives NaN outside
  by default.
- Two formulas of the saturation vapour pressure state their domain, and give
  NaN outside by default: `bolton1980`, from -35 to 35 degC, and
  `schumann2012_saturation_vapour_pressure_liquid`, from -100 to 100 degC.
  `basis="physical"` still computes beyond.
- **Breaking:** `Citation.assumptions` holds `Assumption` objects, as
  `Formulation.assumptions` does, and no longer texts: read their `text`.
  In `Formulation.assumptions`, a deduced assumption may have names and no
  text, which is then `None`. A catalog that writes them as texts loads as
  before.
- **Breaking:** the physical validity domains of a formulation (an air mass
  only with the Sun above the horizon) always apply. `basis` is now
  `"all"`, the default, or `"physical"`, which leaves aside the domains the
  sources state; `"stated"`, the former default, is refused with a message.
  `outside="ignore"` still computes everywhere.
- **Breaking:** a division by zero or an overflow gives NaN, no longer an infinity, in a
  formulation as in a chain. So does a division by 0, or the logarithm of 0,
  inside the expression, even where the arithmetic gives a number:
  `exp(-1 / x)` at 0. `outside="ignore"` still gives what the arithmetic does.
  The Obukhov length keeps its infinite value, that of a neutral atmosphere
  (`KindBounds.infinite`).
- A value outside a validity domain counts only where it is used. In a
  composition and in a system, a piece of a piecewise definition that does
  without it stands, instead of NaN; a system gives NaN for the variables
  that use the equation outside its domain, no longer for all of them. An
  input that the active piece does not use is no longer checked either.
- A system without a loop solves its implicit equations in turn: the
  maximum threshold temperature of contrail formation is given where the
  threshold temperature has no solution, instead of NaN for both.
- An enhancement factor, an emissivity, and the general kinds of radiant and
  luminous fluxes are bounded by their definition.
- What an entry takes as input, where it is used and what it is fitted on are
  told in its notes, no longer among its assumptions. The criterion of
  saturation in the plume and a constant specific heat of the gas are
  approximations, an isentropic transformation an idealization.
- The terrain-following coordinate of the ocean models is linked to the CF
  standard names of the sigma and s coordinates.

### Fixed

- A search by symbol finds the two ways one source writes a variable, in two
  of its equations: only the last one was found.
- The inference of the units of the coefficients accepts a piecewise
  definition with a branch 0 and an unknown coefficient in the others.
- A closed-form inverse and a derived profile function keep all the
  assumptions of their source: those noted on it, or on its parts, were lost.
- Newton's method no longer gives up on a system where a variable without a
  value is used only by an inactive piece of a piecewise definition.
- The surface layer of COARE 3.6 is solved in dry air and in an exactly
  neutral atmosphere, where Newton's method gave NaN; the Obukhov length of
  the IFS from the bulk Richardson number is infinite at 0, and the heights
  of the evaporation duct no longer depend on the sign of an infinite
  length.
- The evaporation duct height of the Paulus-Jeske model in unstable
  conditions is 0 where the potential refractivity does not decrease from the
  sea surface, as its FORTRAN listing sets it.
- The background Charnock coefficient of the ECMWF wave model takes the
  0.0065 of its operational physics; it had the 0.0060 of a former option.
- The stable evaporation duct height of the Paulus-Jeske model is outside its
  domain above the length L', where the model takes the limited height.
- The simplified roughness lengths of the IFS for heat and humidity over the
  sea state how far they are from the full ones.
- The stability regime of a gradient or profile function is stated once, by
  its validity domain, and no longer as an assumption too.
- The masked values of a numpy array are NaN: they were read as if they had
  no mask.
- An infinite input is taken by a system as by a formulation alone.
- A system no longer takes for a neutral atmosphere a flux that is 0 through
  the logarithm of a roughness length of 0, and it warns of a loop it does
  not solve even where an input the loop does not read is NaN.
- A condition that compares the same two values twice (`a < b < a`) is
  refused when the catalog is loaded.
- A quantity equation whose expression gives a unit that no factor brings
  into that of its output (degC for an output in K, mm⁶/m³ for one in dBZ)
  is refused when the catalog is loaded; its values were converted as if
  the units had one zero. No formulation of the catalog was in this case.
- Newton's method follows a variable that an equation takes in a
  logarithmic unit (dBZ) and another holds in a linear one.
- A condition with two bounds (`a <= x < b`) accepts an array for one bound
  and a number for the other.
- The units of a formulation that holds the root of a square, which SymPy
  writes as an absolute value, are checked and inferred: the absolute value
  was taken for a pure number.
- A formulation of a personal catalog may call another of its catalog that
  has coefficients: it did not load.
- The derivative of an absolute value raises `DerivationError`, which says
  what is not differentiated.
- A temperature difference given in degrees Celsius (`Q_(2, "degC")`) is
  refused, for `K` or `delta_degC`: it was read as a temperature, 275.15 K.
- The units of an exponent, of the sums and functions in the conditions of a
  piecewise definition and of those passed to a formulation called are
  checked when the catalog is loaded: percents, or hPa beside Pa, could give
  a wrong number. No formulation of the catalog was in these cases.
- `fixed_units` takes `true` or `false` only: the text `"false"` counted as
  true.
- `catalog(extra=...)` reads a file again once it is edited, accepts the byte
  order mark some editors write, and names a file that is not in UTF-8.
- `compose` refuses two inputs of one name and different quantities, such as
  a latitude and an elevation both called `phi`: both took one value.
- A closed-form inverse is kept only if it has a value wherever the source
  has one: that of a cube gave NaN below zero.
- A function that jumps while its simplified slope keeps one sign, such as
  `atan(sin(x) / cos(x))`, is no longer proven monotonic.
- The inverse of a sum of sines is searched numerically at once: the search
  for a closed form did not end.
- The legend of a quantity equation shows a coefficient without a declared
  unit as the pure number it is: that of the psychrometric constant read
  0.622 J/MJ.
- A search ignores the punctuation around a word and takes typographic dashes
  as hyphens: "Bolton (1980)" finds what "Bolton 1980" does.
- Piecewise definitions that combine into more than 256 cases are refused;
  checking them took a time that doubled with each.

## [0.12.0] - 2026-12-28

Every solution of an inverse or of an implicit equation, or a plain
statement that there is not exactly one. Three results:

- An inverse gives the set of solutions of a target
  (`NumericalInverse.solutions()`): a point, an interval, two points or
  none. The liquid fraction of the IFS is 0 at every temperature below
  250.16 K: `solutions()` gives that interval, where version 0.11 gave
  one of its ends.
- An implicit equation with two roots gives the one its source means, by
  the direction in which the residual crosses zero there: the plume of a
  contrail reaches saturation at one temperature and leaves it at a
  lower one, over liquid water (equation 13 of Schumann, 1996) and over
  ice (equation 14). Where that root
  does not exist, the answer is NaN, never the other root.
- A formulation given by its source for one regime answers in that
  regime only: 33 formulations, stable or unstable, give NaN in the
  other one.

Six changes are **incompatible**, marked below.

### Added

- `NumericalInverse.solutions()` gives the set of solutions of each
  target, a `SolutionSet`: a point, an interval (on a constant branch),
  two points (across a small step back) or none.
- An implicit equation may select its root by the direction in which the
  residual crosses zero, `root = { crossing = "rising" }` or `"falling"`
  (`Formulation.root_crossing`,
  [the guide](docs/catalog.md#implicit-equations)).
- Equations 13 and 14 of Schumann (1996): the temperatures at which the
  plume of a contrail reaches and leaves saturation, over liquid water
  and over ice (`schumann1996_plume_water_saturation_onset_temperature`
  and three others).
- `monotonicity` says whether the monotonicity proven is strict
  (`strict`), and lists the constant branches (`plateaus`) and the jumps
  between branches (`jumps`).
- A workflow, monthly or on demand, tests Python 3.14 and 3.15 too; the
  versions supported remain 3.12 and 3.13.

### Changed

- **Incompatible**: `NumericalInverse.evaluate` gives NaN and a
  `RootWarning` where the solutions form an interval, no longer one of
  its ends; `solutions()` gives the interval. This concerns any source
  with a constant branch, such as the mixed-phase fraction of the IFS,
  the isothermal layers of the standard atmospheres, and roughness
  lengths and Charnock coefficients of COARE.
- **Incompatible**: `monotonicity` says `"proven"` for a function with
  constant branches too; `strict` tells the difference.
- **Incompatible**: `invert` refuses an empty or reversed search
  interval.
- **Incompatible**: 33 formulations given by their sources for one
  regime, stable or unstable, give NaN in the other one: 28 functions of
  z/L, the gradient functions of Fleagle and Businger (1980) and Long
  (1984), and the evaporation duct heights of Paulus (1989).
  `outside="ignore"` still computes the explicit ones.
- **Incompatible**: an implicit equation finds two roots closer than the
  step of its grid, and gives NaN and a `RootWarning`, "several roots",
  where it gave one of them or said "no root" (the threshold temperature
  of Schumann (1996) at saturation, for a T_LM that does not match the
  slope G). Its evaluation takes two to three times as long.
- **Incompatible**: `invert` follows the domains of its source, those of
  several citations and of the formulations it calls included. The
  inverse of `dyer_hicks1970_richardson_number_unstable` is now
  numerical, with no closed form, and stops at z/L = -1; that of
  `iso2533_temperature`, not monotonic with height, raises an error
  without a `search` interval, where it covered -2 to 2 km only.
- The gradient functions of Dyer and Hicks (1970) hold from z/L = -1 to
  0, no longer to -0.01, the first value of their table.
- QUDT 3.5.5 and the CF standard name table 96 replace 3.5.4 and 95.
  `MixingLineSlope` and `SaturationVapourPressureSlope`, provisional until
  now, are QUDT's; no provisional kind is left.

### Fixed

- `invert` keeps a closed form only if the source is strictly monotonic
  over the values its domains admit: a dome, such as the density of fresh
  water around 4 °C, gave NaN without a warning for values with two
  solutions.
- The inverse of `goff1957_ice` covers its whole domain, 173.15 to
  273.16 K; that of `schumann1996_maximum_threshold_temperature_fit` no
  longer answers beyond its own.
- `invert` no longer searches without end for some closed forms (the
  thermal conductivity of ISO 2533, the stable gradient function of
  Grachev et al. 2007): their inverses are numerical.
- `NumericalInverse.evaluate` gave a wrong value, or NaN, for some targets
  at a junction between branches or within a gap, and for solutions far
  smaller than the search interval. `invert` missed a step back at a
  junction where the proof of monotonicity does not conclude.
- An implicit equation finds a double root, where its residual touches
  zero without crossing it: the threshold temperature of Schumann (1996)
  at saturation is exactly T_LM. It no longer loses a root next to a fixed
  junction.
- A `System` no longer converges where two solutions have just vanished,
  nor beyond a relative bound of its unknown (T_LC ≤ T_LM).
- `monotonicity` no longer proves monotonic some functions that are not: a
  jump across a pole, a branch that holds at one point only, a root of an
  implicit equation that passes to another. Its verdict no longer depends
  on the scale of the units.

## [0.11.0] - 2026-12-01

The graphs of the catalog, for the drawings of protee, and a fuller
software bill of materials. Three results:

- The graph of a system holds the sources its equations cite and, for a
  loop, the driver that iterates it: the thirteen equations of the loop
  of COARE 3.6 cite five sources, with the number of the equation for two
  of the citations, and its driver gives the 10 passes of the code and the
  Newton method of nomogram ([the guide](docs/graphs.md)).
- The documents follow the format `protee-node-link/0`, checked against
  its JSON schema for the tree of the 175 kinds and for the four systems
  of the catalog: nomogram's own keys prefixed, the edges of a system
  mapped to P-Plan, each node IRI of a known vocabulary under a declared
  prefix. Four of them are published as examples, and protee draws the
  figures of the documentation from them.
- The software bill of materials attested with each release covers the
  `viz` extra: the ten components that only this extra installs have the
  CycloneDX scope `optional`.

### Added

- **The sources and the driver of a system, in its graph**:
  `system_graph` adds the sources the equations cite, as nodes of type
  `nomogram:reference` (labelled as a text cites them, with their title,
  the address of their DOI as `iri` and an address to follow as `url`), and
  an edge `cito:cites` from an equation to each source, with the number of
  the equation in that source as `locator` when the catalog gives it; a
  system with a loop starts with its driver, `nomogram:driver` (the passes
  of the source and Newton's method), with an edge `nomogram:iterates` to
  each unknown. The declared types `nomogram:gives` and `nomogram:reads`
  say which terms of P-Plan they correspond to (`mappings`, in the form of
  SSSOM), and each node IRI from a vocabulary nomogram knows has that
  vocabulary declared among the prefixes (`quantitykind` and `si-quantity`
  as QUDT declares them, `wd`, `cf-standard-name`, `doi`)
  ([the guide](docs/graphs.md)).
- `nomogram.graph.system_references`: the sources of a system in the order
  a text numbers them; `Reference.author_year` and
  `nomogram.model.cited_authors`: the label they are cited by, the same in
  the legends of plots and in the graphs.
- `Reference.doi_address`: the address of a DOI, encoded so that a link
  or an IRI can hold it (`<` becomes `%3C`); the search finds a reference
  by this address as by the bare one.
- The rosetta maps the graphs to P-Plan, PROV, SSSOM, XDSM and the N²
  matrix, with their false friends (`prov:specializationOf` is not
  `qudt:specializationOf`) ([the rosetta](docs/rosetta.md)).
- The documents the graph figures of the documentation are drawn from,
  published in `docs/examples/data/graphs/` by `graph_documents.py`:
  examples of the format `protee-node-link/0`; a test checks that they
  follow the catalog.

### Changed

- **Incompatible**: in the documents of `nomogram.graph`, nomogram's own
  keys take its prefix: `rank`, `formulation`, `outside`, `kind`, `unit`,
  `unit_symbol`, `verified` and `pending`, and `reference` in `graph`,
  become `nomogram:rank` and so on, so that a key without prefix is
  always one of the format `protee-node-link/0` or an attribute the
  document declares. The reference of a system is written only when the
  catalog holds it, as a node of the graph. A drawing ordered by rank
  passes `order_by="nomogram:rank"`.
- A provisional kind, in the graphs, is described as admitted while its
  pull request to QUDT is open, or merged and awaiting a QUDT release.
- The graph figures of the documentation are drawn by protee 0.5.0
  through its own functions (each equation contracted with the variable it
  gives, themes, legend, logo below the figure), by a command outside
  nomogram's lock; the driver of the loop of COARE 3.6 is linked to the
  unknowns it iterates. protee and pygraphviz are no longer development
  dependencies: the tests check the documents of `nomogram.graph` against a
  copy of the JSON schema of the format.
- The software bill of materials attested with each release also covers
  the `viz` extra: matplotlib and its own dependencies, which only this
  extra installs, have the CycloneDX scope `optional`.

### Fixed

- Authors listed with commas and "and" (19 references of the catalog, such
  as Edson et al. 2013, Large and Yeager 2004, or Grachev et al. 2007,
  whose "Andreas, E. L" has an initial without a period) were cited by
  their first surname alone in the legends of plots; they are now cited as
  a text cites them.
- Six links of the bibliography of the guide to the evaporation duct were
  broken: the DOIs of the American Meteorological Society hold `<` and
  `>`, now encoded in their address.
- In the graphs of kinds, the declared description of the origin
  `nomogram` admits a kind that specializes a provisional one; the rosetta
  gives the roles of a system's graph with their prefix.

## [0.10.0] - 2026-11-25

Contrail formation from aircraft exhaust, and what the model needed for
it. Three results:

- The criterion of Schmidt and Appleman, from the fits of Schumann (1996,
  2012) and Gierens (2021) to the implicit equations they approximate,
  solved as systems over liquid water and over ice, with the criterion of
  Appleman (1953) beside it. Table 3 of Schumann (1996), the case of the
  ATTAS aircraft and Tables I and II of Appleman (1953) are reproduced by
  the tests ([the guide](docs/contrails.md)).
- A formulation may be the derivative of another, at any order: SymPy
  gives its closed form and its LaTeX, and its unit follows from the
  source's. The maximum threshold temperature is written as it is
  defined, the slope of a saturation vapour pressure curve of the catalog
  equal to that of the mixing line.
- A validity domain may bound a variable by another: the threshold
  temperature stays below its maximum (T_LC ≤ T_LM), which leaves out the
  second root of its equation without inventing a numerical bound;
  compositions and closed-form inverses carry such bounds.

### Added

- **Derivatives of formulations**: a catalog entry may be the derivative
  of an explicit formulation with respect to one of its inputs, at any
  order (`derivative = { of, with_respect_to, order }`), and
  `nomogram.differentiation.derivative` gives one on demand. The
  expression is the closed form of SymPy's `diff`, with its LaTeX; the
  inputs are the source's, and the coefficients and constants its
  expression still uses; the source is its part, so that its domains and
  the bounds of its kinds apply; the unit
  of a derivative of a formulation in fixed units is that of the source's
  output divided by that of the input, nothing being converted. A
  derivative can be called by other entries, an implicit equation
  included: the maximum threshold temperature of contrail formation sets
  the slope of a saturation vapour pressure curve equal to that of a
  mixing line ([the catalog guide](docs/catalog.md#derivatives)). The
  Markdown display names the source and the input ("Derivative of X with
  respect to Y."). `Derivation` gains `with_respect_to` and `order`; the
  coefficients of a derivative keep the units inferred in its source.
- **Contrail formation from aircraft exhaust** (family `contrail`), the
  explicit formulas of the criterion of Schmidt and Appleman: the overall
  propulsion efficiency and the emission index of water vapour (Schumann
  1996), the slope of the mixing line (Schumann 1996, 2000 and 2012,
  Gierens 2021), the contrail factor (Schumann 2000), the fits of the
  maximum threshold temperature (Schumann 1996; Gierens 2021, his two
  fits joined at 2 Pa/K as he prescribes) and of the threshold
  temperature (Schumann 2012). Their oracles are the values the sources
  print (efficiency, emission indices and slopes of the mixing line of a
  B747, the factors of Peters); the deviations of the fits from the exact
  solutions are measured and noted beside the accuracy each source
  states; the fit of the maximum threshold temperature is cross-checked
  against pycontrails 0.66.1. "Contrail factor" is a trade term with two
  meanings, C in K-1 and G in Pa/K.
- **Exact threshold temperatures of contrail formation**, implicit
  equations of Schumann (1996) with the saturation vapour pressures of
  Schumann (2012): the maximum threshold temperatures over liquid water
  and over ice (equation 10), the threshold temperatures over liquid
  water and over ice (equations 11 and 12), each below its maximum by a
  relative bound that leaves out the second root; the fit of the maximum
  over ice (equation 32); the critical relative humidity of Schumann
  (2012, equation 12, after Ponater et al. 2002), signed, applied below
  T_LM as Ponater et al. state; three systems without a loop, exact over
  water and over ice, and by the fits as Schumann (2012) does. The fit of
  the threshold temperature calls the saturation vapour pressure at T_LM.
  The threshold temperatures are points at which a saturation vapour
  pressure is evaluated, as a dew point is: they feed a temperature input
  of a formulation called or composed. Their oracles are Table 3 of
  Schumann (1996) and the case of the ATTAS aircraft. "Critical
  temperature" (Appleman's, then the threshold temperature) and
  "threshold temperature" (T_LC for Schumann, T_LM for Gierens) are trade
  terms with two meanings each.
- **The criterion of Appleman (1953)**: the moisture the exhaust makes
  available per degree of temperature rise, 0.0336 g kg-1 less what
  saturates the ambient air (Table II), and the critical temperature for
  a given mixing, where it equals what a saturated mixture needs (Table
  I), an implicit equation on IPTS-48, inferred from the date, with the
  Goff-Gratch equation the tables imply. Their oracles are Tables I and
  II, the inset of Figure 1, Figure 4 and the example of a flight at
  200 mb. The family `contrail` requires `moist-air`.
- The unit g/(kg·K), `GM-PER-KiloGM-K`, which QUDT 3.5.4 does not have,
  declared by nomogram for `InverseTemperature`.
- **A guide to contrails** ([docs/contrails.md](docs/contrails.md)): the
  criterion in brief, the diagram of Schmidt and Appleman, the threshold
  along the standard atmosphere (Figure 4a of Schumann 1996), where
  contrails persist, Figure 4 of Appleman (1953) computed again against
  the tangent criterion, the fits side by side, the chain of formulations
  and the graph of the kinds of the family.
- The saturation vapour pressures of Sonntag (1994) in pascals as
  Schumann (2012) writes them (A1, A2), proved equivalent to `sonntag1990`
  and `sonntag1990_ice`, and their derivatives, the slopes of saturation
  over water and over ice, cross-checked against pycontrails 0.66.1.
- The quantity kinds and units of the criterion: from QUDT, `Efficiency`,
  `HeatingValue`, `Thrust` and `MassFlowRate` (with `Force` and
  `MassPerTime`), the newton, the kilonewton, kg/s, MJ/kg and g/mol; two
  provisional kinds, `MixingLineSlope` and `SaturationVapourPressureSlope`,
  in Pa/K, hPa/K and kPa/K, until QUDT releases them: the first is merged
  (qudt/qudt-public-repo#1621), the second pending (#1622). A provisional
  kind whose pull request is merged stays until the QUDT release that
  holds it (AGENTS.md, CONTRIBUTING).
- A table of differences may lead to another scale (`base`,
  `ConventionalScale.base`), which leads to the reference scale
  ([the catalog guide](docs/catalog.md#conventional-scales)).
- **Relative bounds**: a validity domain may bound a variable by another
  variable of the formulation, `at_most = { T_LC = "T_LM" }` or
  `at_least` (`ValidityDomain.at_most`, `at_least`), in the same unit and on the same scale, closed and applied
  value by value; a bound involving the output is written on it. A
  physical one on the output of an implicit equation ends the interval
  its root is sought in, value by value, whatever the basis of the
  evaluation, and a root on that end without a change of sign (a double
  root, T_LC = T_LM at U = 1) is taken inside the interval searched.
  Compositions keep them under the composed names, closed-form inverses
  on their output; the table of formulations shows them, T_LC ≤ T_LM
  ([the catalog guide](docs/catalog.md#formulations)).
- **Systems without a loop**: a chain of equations in which no equation
  reads a variable before the one giving it is a system, with no unknown
  and no first guess, solved in order, an implicit equation by the search
  of its root; a set of values an equation gives no finite value for is
  undefined. A system holds two equations at least, each sharing a
  variable with the others.

### Changed

- MJ/kg, which QUDT declares for `SpecificEnergy`, applies to it and to
  its specializations; Force and the newton bring two more links to the SI
  Digital Framework (25).
- The scale `ipts48` converts by Table 4 of Douglas (1969), IPTS-48 to
  IPTS-68, from 90.188 K to the steam point, the low temperatures of the
  free atmosphere included (t90 - t48 is +0.032 K at -40 degC); the
  oceanographic conversion of Fofonoff and Bryden (1975), from -2 to
  30 degC, within 0.5 mK of it, becomes the scale
  `ipts48_fofonoff_bryden1975`. Weiss and Price (1980) take the table of
  Douglas: their values change by less than 0.5 mK of temperature below
  30 degC, and they have values up to 40 degC, their stated domain, where
  they gave NaN. A catalog naming `ipts48` gets the general conversion.
- The input temperatures of the forms of Schumann (2012) are on ITS-90
  inferred from their numbers, those of Sonntag (1994), no longer from
  their date.

### Fixed

- In the inference of the units of coefficients, a branch 0 of a
  piecewise definition no longer makes the other branches pure numbers:
  zero has every dimension.
- The units of a formulation calling others are checked as written, each
  call in the unit of the output called, the coefficients of the
  formulation called in the units inferred where it is written: a call of
  a formulation in fixed units whose exponential holds the unit (Sonntag,
  in Pa) no longer reads as a pure number beside coefficients, which
  refused an equation equating the slope of a saturation curve to an
  input. The units inferred in the catalog and their origins are
  unchanged; the reason of a coefficient of a formulation called names
  it.

## [0.9.0] - 2026-11-25

The catalog drawn as graphs, on a vocabulary QUDT now holds whole. Three
results:

- A system of the catalog is drawn from itself: the loop of COARE 3.6,
  its equations numbered as in the table of
  [its guide](docs/coare-system.md), the reads that close the loop
  dashed and the driver that iterates it, in a light and a dark variant;
  the tree of quantity kinds a search finds is drawn the same way
  ([the guide](docs/graphs.md)).
- QUDT 3.5.4 holds thirteen pull requests from nomogram: the extraction
  script declares no kind and no unit of its own any more, the
  provisional kind included, and 23 kinds and units of the bundled
  subset carry an exact match to the SI Digital Framework of the BIPM.
- The pressure altitude, the geopotential height of the standard
  atmosphere at a pressure, is found and compared as a geopotential
  height but feeds none of its inputs, although QUDT 3.5.4 makes it a
  specialization of it: compositions and systems do not take a standard
  height for an actual one.

### Added

- **Graphs of the catalog** (`nomogram.graph`), as node-link documents
  of NetworkX to exchange and draw, with the conventions
  `protee-node-link/0` agreed with protee
  ([the guide](docs/graphs.md)). `kind_graph` gives the tree of quantity
  kinds a search finds, with the kinds they specialize and their matches
  in CF, Wikidata and the SI Digital Framework of the BIPM; `system_graph` gives the equations and variables of
  a system, each variable with its role (input, unknown, intermediate),
  and the reads that close its loops.
  No new dependency: the documents are plain `dict`s, ready for
  `json.dumps`. The guide and the page on the loop of COARE 3.6 draw
  them, in a light and a dark variant: the loop with its equations
  numbered as in the page's table, the reads that close it dashed and the
  driver that iterates it
  ([`graph_figures.py`](docs/examples/graph_figures.py)).
- **Development dependencies** `protee[viz]` and `jsonschema`: the
  tests check the documents of `nomogram.graph` with protee's own check,
  its JSON schema and its reading and writing back. Neither is a
  dependency of the package.
- `QuantityKind.organized_under`: the kind under which QUDT organizes a
  kind (`qudt:organizedUnder`) without making it a specialization, such
  as the gradient of radio refractivity under `InverseLength`. A search
  by kind follows it (`search(kind="InverseLength")`); feeding an input
  does not, the two kinds not being commensurable.
- Exact matches to the SI Digital Framework of the BIPM, imported from
  QUDT's `siExactMatch`, on 23 of the bundled kinds and units.
- `QuantityKind.never_feeds`: the kinds a kind specializes in QUDT whose
  inputs its values do not feed, a departure declared in the extraction
  script. The pressure altitude, the geopotential height of the standard
  atmosphere at a pressure, which QUDT makes a specialization of the
  geopotential height, feeds no geopotential height input in compositions,
  those of a catalog included, and in systems: such an input may be of an
  actual atmosphere. It is still found under it by a search, and compared
  as one by `compare(kind=...)`.

### Changed

- **QUDT 3.5.4** (23 November 2026) replaces 3.5.3 in the bundled
  subset; the CF standard name table stays at 95, its latest version.
  The release holds thirteen pull requests from nomogram, and its kinds
  and units now replace those nomogram declared:
  - `KinematicHeatFlux`, provisional until now, and `LapseRate`,
    `DensityOfDryAir`, `DensityOfMoistAir`, `SpecificLatentHeat`,
    `Geopotential`, `GeopotentialHeight` and `PressureAltitude`, local
    kinds of nomogram, are QUDT's, under the same names; no provisional
    kind is left;
  - `VerticalRadioRefractivityGradient` becomes QUDT's
    `RefractivityGradient`, organized under `InverseLength`: a personal
    catalog that names the former needs the new name;
  - the unit `PPM-PER-M` is QUDT's;
  - the surface downward flux of water vapour specializes
    `MassFluxDensity`, which QUDT now labels in English, instead of
    `MassPerAreaTime`;
  - the units nomogram added are dropped where QUDT now declares them:
    the per mille, g/kg and kg/kg for `MassFraction`, g/kg and kg/kg for
    the humidity mixing ratio, the percent for `RelativePartialPressure`;
  - the links imported from QUDT are dated 25 November 2026, the date
    they were read in 3.5.4; the Wikidata link of `SpecificLatentHeat`,
    now imported from QUDT, is a close match; `KinematicViscosity` now
    matches Q12793663, no longer Q15106259, and `SpecificHumidity` gains
    Q2253551, as QUDT 3.5.4 gives them;
  - `MassPerAreaTime` leaves the bundled subset, no kind of the catalog
    specializing it any more: a personal catalog that names it needs
    another parent, such as `MassFluxDensity`;
  - `RefractivityGradient` takes the N-units per metre only (`PPM-PER-M`):
    QUDT organizes it under `InverseLength` without making it a
    specialization, so the reciprocal metre and kilometre no longer apply
    to it.

### Fixed

- The Wikidata link of the per mille is the per mille's (Q181011), no
  longer the percent's, which QUDT 3.5.3 had copied onto it.
- `CFStandardName.pint` is a pint unit for the CF names whose canonical
  unit is 1e-3, the per mille (`permille`), so that a conversion keeps the
  factor of 1000; it was the number itself.
- A kind of a catalog under a temperature in degrees Celsius may carry a
  CF standard name: loading no longer stops on a pint error about offset
  units.

## [0.8.0] - 2026-11-21

Numerical results that nomogram proves and that can be reproduced. Three
of them:

- The loop of the COARE 3.6 bulk algorithm, written as a system of
  formulations of the catalog and solved by Newton's method, gives back
  the outputs of the code to 5.6 × 10⁻⁷ for the friction velocity,
  7.4 × 10⁻⁶ for the Obukhov length and 5.3 × 10⁻⁵ for the temperature
  scale ([the guide](docs/coare-system.md)).
- The monotonicity of a formulation is proven by interval arithmetic, and
  the junctions of a piecewise definition are measured: the layers of the
  standard atmosphere of ITU-R P.835 step back by 8.9 × 10⁻⁶ of the
  pressure at 11 km, 5.6 cm of altitude, which its numerical inverse
  accepts knowingly.
- Profile functions are derived from gradient functions in closed form:
  the mean profile function Fairall et al. (1978) print departs from the
  integral of their own gradient functions by −18 % at ζ = −1.

### Added

- **A tolerance at the ends of a stated validity domain**: how far
  beyond an end a value is still inside, the maximum deviation of that
  variable the source states, never a standard deviation nor a guess from
  the printed digits (`tolerance` in a citation's domain, one number or
  `[low, high]`; `ValidityDomain.tolerance`). It changes no value
  computed: it only decides, at the ends, between a value and NaN. A
  physical domain takes none; an inversion carries it with the bound of
  its variable. The fits of Hardy (1998) and Sonntag (1994) state theirs:
  Hardy's frost point at the triple point, 12 uK beyond 273.16 K, and
  Sonntag's dew point at 100 degC, 0.96 mK beyond, were NaN by default;
  they are now given, within 0.1 mK and 0.01 K.
- **Monotonicity proven by interval arithmetic** (`nomogram.monotonicity`):
  `monotonicity(formulation, input, over)` says whether the output of a
  formulation varies in one direction with one input over a box the
  caller chooses: proven, refuted with a counterexample, or unproven,
  with its method. The derivative is bounded by mpmath's interval
  arithmetic, whose bounds are rigorous; a piecewise definition is proven
  branch by branch, and the steps back at its junctions are measured,
  relative to the value and by their width on the input (the step divided
  by the slope there: two solutions for a target within it); for
  an implicit equation, the derivative of its output is bounded over the
  unknown too. KEYPS is proven increasing in zeta over -1000 <= zeta <= 0
  (Phi_M from 1e-3 to 1e3). A property nomogram computes, never a
  validity domain.
- **Systems of equations** (`nomogram.systems`): a `System` of equations,
  each given by a formulation of the catalog (`Equation`), listed in the
  order the source computes them, solved together for its unknowns, the
  variables read before they are given: a multivariate measurement model
  (JCGM 102:2011, 3.8). `System.evaluate` takes pint quantities and
  returns a `Solution`, every variable in its unit with a status for
  each set of values. Newton's method by default, damped by a line search
  and vectorised, with a Jacobian assembled by the chain rule from the
  exact partial derivatives of each formulation and of the conversions of
  units (the slope of a conversion between conventional scales is a
  central difference), started again from a few passes of the fixed point
  where a residual is undefined at the first guess; or the passes of the
  fixed point the source iterates (`method="fixed-point"`), whose residual
  is reported, not tested. Without convergence, with a singular Jacobian
  or a residual undefined, the values are NaN and a `ConvergenceWarning`
  counts them; the unknown of an implicit equation stays where its root is
  sought. An input of the system taken by several equations is taken as
  kinds of one lineage, in units of one dimension. The domains of every equation apply to the inputs before
  solving (not solved there) and to every value once solved, as `outside`
  says, or as the source's practice for an equation says.
- **Profile functions derived from gradient functions**
  (`nomogram.similarity`): `profile_function` integrates a gradient
  function of Monin-Obukhov similarity, psi(zeta) = integral from 0 to
  zeta of (1 - phi(x))/x dx, in closed form with SymPy (branch by branch
  for a piecewise definition, checked against a quadrature, refused
  without a closed form in the syntax of expressions), and
  `gradient_function` differentiates back, phi = 1 - zeta dpsi/dzeta:
  ordinary formulations, derived by nomogram (`Derivation` methods
  `"integration"`, `"differentiation"`). The integral of Businger-Dyer is
  the form of Paulson the IFS takes; the stable gradient functions of the
  IFS are not those its profile functions integrate (+78 % for heat at
  zeta = 0.1).
- A guide, `docs/coare-system.md`: the loop of COARE 3.6 as a system of
  equations of the catalog, solved, and compared with the outputs of the
  code variable by variable, with its script and its figure.
- **The gustiness velocity of the bulk formulas** (`GustinessVelocity`),
  w_g, added in quadrature to the mean wind vector, S^2 = U^2 + w_g^2:
  "a gustiness velocity" (Fairall et al. 1996), not a gust in the sense
  of WMO and CF, the peak wind. A sibling kind of the convective velocity
  scale W_*, which feeds it only through `fairall1996_gustiness_velocity`
  (equation 16, w_g = beta W_*, beta = 1.25). The trade term "gustiness"
  gives its meaning against WMO's, and docs/rosetta.md the meanings of
  gust, gust factor, gustiness factor and gustiness parameter by author.
- Fairall et al. (1978): equation 21, the first estimate of the
  stability parameter from the bulk differences
  (`fairall1978_bulk_stability_parameter`), equation 20, the stability
  parameter from it, the profile functions as inputs
  (`fairall1978_stability_parameter`), solved as a system with the
  derived profile functions; and the mean profile function of their
  appendix B as printed (`fairall1978_profile_function_momentum`,
  `_heat`), which departs from the integrals of their gradient functions
  (-18 % at zeta = -1 for the wind). Their C_TN, the coefficient of the
  temperature scale (T_* = C_TN^(1/2) dT), is not the neutral Stanton
  number: a sibling kind, `NeutralTemperatureScaleCoefficient`, and the
  trade term "neutral drag coefficient" gives both meanings of their C_XN.
  Their first estimate xi_0 is not the stability parameter, which their
  equation 20 makes of it: a sibling kind too,
  `BulkEstimateOfStabilityParameter`.
- **Systems in the catalog**: a `[systems.<key>]` section (format
  unchanged), `Catalog.systems` and `Catalog.systems_of(kind)`; a system
  is found by its names and by the kinds it gives, and linked to its
  formulations and its reference. The loop of COARE 3.6,
  `coare36_surface_layer`: its formulations in the order of the code, with
  `coare36_wind_speed_with_gust`, the wind with the convective gustiness
  (equation 15 of Fairall et al. 1996). Given the inputs the code
  computes, it gives back the outputs of the code to about 1e-6 (u\*, q\*,
  z_0, gustiness), 1e-5 for L and 5e-5 for theta\*, the value nearest 0,
  in four Newton steps at most; its ten passes equal a loop over its
  formulations to 1e-12. Air and surface alike (first guess of the scales
  0), Newton's method starts from a few passes of the code's loop. The evaporation duct guide calls it instead of its loop: the
  chain runs as fast, once the derivatives are compiled (about 1 s the
  first time in a process; measured on 2026-11-21).

### Changed

- A numerical inverse is built only where its source is monotonic over
  the interval searched, proven by interval arithmetic or found so on
  samples where no proof concludes, or steps back only at junctions, by
  no more than a tolerance (below); within an accepted step, a target has
  two solutions, at most `widths` apart. Its source must be defined at
  the ends of the interval and, on samples, at each sample. The verdict
  goes with it
  (`NumericalInverse.monotonicity`), and the bisection follows the
  direction proven. It is refused (`InversionError`) where the derivative
  changes sign, and where a piecewise definition steps back at a junction
  by more than `STEP_BACK_TOLERANCE`, 1e-4 of the value, or, with
  `step_back=`, by more than that width on the solved variable, in its
  unit: the layers of the standard atmosphere of ITU-R P.835 step back by
  3e-6 to 2e-5 of the pressure, 2.5 to 10.3 cm of altitude, and its
  pressure altitude stays an inverse. Samples are the grid of the solver
  of implicit equations and 2001 evenly spaced points. A search interval
  must be finite and increasing. The branches of a piecewise closed form
  are proven strictly monotonic the same way, before samples.
- mpmath, which SymPy requires, is a direct dependency (`mpmath>=1.3.0`),
  for its interval arithmetic.
- `feeds` takes the quantity kinds to check against (`kinds=`), those of
  the bundled catalog by default, loaded only for two different kinds.
- The gustiness of COARE 3.6 (`coare36_convective_gust`, beta = 1.2 and
  0.2 m/s where the buoyancy flux is not upward) is a `GustinessVelocity`,
  which `coare36_wind_speed_with_gust` takes, no longer a
  `ConvectiveVelocityScale`: the free convection velocity scale of the IFS
  no longer feeds it directly.
- `EvaporationDuctHeight`: without a duct there is no height, NaN, as the
  formulations give it, and not 0.
- The solver of implicit equations narrows each bracket of a root by
  Chandrupatla's method (1997): inverse quadratic interpolation where it
  is safe, halving in the order of floats otherwise, down to adjacent
  floats as before, and only the brackets still open evaluated. About 6
  to 16 evaluations per root instead of 54 beyond the grid (6 on equation
  3.25 of the IFS in the chain of the evaporation duct guide, 16 on KEYPS,
  measured on 2026-11-21); the same roots, to
  the noise of the residual (median 4e-16 relative); the chain of the
  evaporation duct guide runs 14 % faster (measured on 2026-11-21). The
  residuals at the ends of a bracket are taken from the grid.

### Fixed

- A numerical inverse gives NaN for a target within a gap of its image,
  where its source jumps forward at a junction, with a `RootWarning` that
  counts them, as its docstring says and as the symbolic inverse by
  branches does (without the warning): it gave the junction, where
  the source does not take that value (the profile coefficient of Paulus,
  1989, inverted between 0.06452 and 0.06496). Its documentation states
  which end of a plateau of its source it gives.
- The skin temperature of the COARE 3.6 test data of the evaporation
  duct guide (`docs/examples/data/coare36_test.csv`) is built from the
  sea temperature the code took, `tsg`, not `tsnk`: it was up to 0.087 K
  off (0.007 K in median). The guide's theta\* now departs from the code
  by 0.01 % in median instead of 0.9 %, L by 0.5 % instead of 0.6 %.
- An implicit equation whose residual turns to noise near a pole, as
  equation 3.25 of the IFS does as L tends to 0, no longer gives NaN for
  a root found elsewhere: the solver seeks the edge of a region where the
  residual is undefined only to the resolution of its grids (10^-12 times
  the scale), not down to that noise. The evaporation duct guide no longer
  needs `search=` to keep to the side of Ri_b.

## [0.7.0] - 2026-11-08

### Added

- The inverses of Sonntag (1994): the dew point and the frost point from
  the vapour pressure (equations 9 to 13), which give back his formulations
  over water and ice within 0.011 to 0.065 K, as the notes say against the
  ranges he states, and those of his Magnus forms (equations 15 and 17);
  Sonntag (1994) cited for those forms (equations 14 and 16). Goff (1957)
  over ice, as Murphy and Koop (2005) give it, beside the form WMO-No. 49
  (2012) prints, whose third term the note compares.

- Free convection in the surface layer: the virtual temperature flux,
  the free convection velocity scale w* and the wind speed of the lowest
  model level of the IFS (CY49R1, equations 3.10, 3.20, 3.19), and the
  virtual temperature flux, the convective gustiness and the kinematic
  viscosity of air of the code of COARE 3.6, whose gust its test data
  give back to 1e-5; new kind `ConvectiveVelocityScale`, under `Speed`.
  The fluxes are of the provisional kind `KinematicHeatFlux`.

- **Provisional quantity kinds**: a kind with no QUDT kind to specialize
  is admitted only while a pull request adding it to QUDT is open, and
  records it (`QuantityKind.pending`, `PendingPullRequest`, origin
  `provisional`); each minor version checks its state. The first is
  `KinematicHeatFlux` (K m/s), pending qudt/qudt-public-repo#1612. QUDT
  may adopt such a kind under another name: a personal catalog naming it
  then needs the new name, which the changelog gives. The search finds
  them by their origin and the number of their pull request, and the
  indicators of the design goals count them.

- Guide [The evaporation duct](docs/evaporation-duct.md): the catalog
  chained from shipboard measurements (the test data of COARE 3.6, an
  extract under its MIT licence) to the height of the duct, through the
  surface layer of COARE 3.6, which the chain gives back, and of the IFS,
  with equation 3.25 solved at each iteration; the duct height as the
  minimum of M of ITU-R P.453, by Fairall et al. (1978), Frederickson et
  al. (1994) and Paulus-Jeske, compared; its references are those the
  catalog links to the formulations of the chain.

- **An implicit equation may call formulations**, and pass its unknown
  in their arguments: the root is sought on the equation with each call
  developed, and the domains of a formulation called apply to the
  argument computed from the root. `Formulation.written_members` gives
  the two members with each call kept as written, as rendered. A
  formulation calling others may note assumptions (`assumptions`).
- The evaporation duct heights of Fairall et al. (1978, equation 25) and
  Frederickson et al. (1994, equation 3), implicit equations in z\*/L,
  checked against 26 rows of table II-C of Fairall et al.; and the
  Obukhov length from the bulk Richardson number of the lowest model
  level of the IFS (equation 3.25), solved for L.

- `evaporation-duct` family: the evaporation duct height of the
  Paulus-Jeske model (NOSC TD 1596, Paulus 1989), one formulation per
  step of its algorithm: the saturation vapour pressure and the potential
  refractivity of the air and of the sea surface, Jeske's bulk Richardson
  number (wind in knots), profile coefficient and Monin-Obukhov length,
  the universal function of unstable conditions, and the height in
  stable, limited and unstable conditions. The 37 test cases of the
  source are computed again from the catalog. New kinds
  `EvaporationDuctHeight`, `PotentialRadioRefractivity`,
  `PotentialRadioRefractivityDifference`,
  `SurfaceLayerProfileCoefficient` and
  `BulkRichardsonNumberOverProfileCoefficient`; the trade term "bulk
  Richardson number" tells Jeske's number from that of the IFS.
  `search("evaporation duct")` finds them.
- The knot (`KN`), for `Speed` as well as `Velocity`, to which QUDT
  restricts it.
- In the `evaporation-duct` family, now also requiring `radio`, the
  explicit formulas of the evaporation duct model of the Naval
  Postgraduate School: the gradient functions of Fairall et al. (1978)
  and the scalar gradient function of Frederickson et al. (1994), their
  Monin-Obukhov lengths, the two-term radio refractivity, the linear
  mixing ratio 0.625 e and the vertical gradient of refractivity of
  Fairall et al. (1978). New kinds `VerticalRadioRefractivityGradient`,
  under QUDT's `InverseLength`, now extracted, and four surface-layer
  scales defined by the profile, whose sign is opposite to the IFS's
  scales defined by the flux; the unit `PPM-PER-M` (N-units per
  metre), which QUDT lacks. The gradient function for heat is now
  described as 1 in neutral conditions, which the `phi_h` of Businger
  et al. (1971) is not.

- Validity domains may bound the output of a formulation, where its
  source or physics does, with their criterion: a result outside is NaN
  by default, as an input outside is, and the bounds of each part of a
  composition or of a formulation by branches apply to the value it
  gives. One end of a domain may be open (`[0, inf]`). The evaporation
  duct height of Paulus-Jeske is bounded from 0 to 40 m, as Table 1 of
  NOSC TD 1596 states; the limit of its algorithm stays a step of it.

- The values a quantity kind admits by its definition, with their
  criterion (`KindBounds`, `QuantityKind.bounds`, `Catalog.bounds_of`):
  no temperature below 0 K, no negative vapour pressure, density, mass
  ratio or speed, mass and mole fractions from 0 to 1, a geodetic
  latitude from -90 to 90 degrees... Declared in the extraction script
  for QUDT's kinds, which state none, and in `bounds` for the catalog's
  own; inherited, narrowed never widened, never by a kind of
  differences, and converted to the unit of each variable
  (`Variable.kind_bounds`, `Variable.bounds_in_unit`). A kind of the
  catalog may take units besides those of its parent (`units`), and links
  to them: `search(unit="g/kg", section="kinds")` finds it.

- Implicit equations, the measurement model h(Y, X) = 0 of the VIM
  (2.48): an expression may be an equation, `left == right`, which
  nomogram solves numerically for its output, the root sought where the
  physical domains on the output and the bounds of its kind allow,
  narrowed by `evaluate(search=...)`. Without exactly one root there,
  the value is NaN and a `RootWarning` says why
  (`Formulation.implicit`, `Formulation.equation_members`). A member may
  be 0; members in units with an offset between them (K and degC) are
  refused. An implicit equation is not inverted and is no part of a
  composition, a call or a branch; two entries of one equation are
  refused as duplicates. The KEYPS formula of Businger et al. (1971,
  equation 7) is the first, for unstable conditions, its root chosen by
  φm ≥ 0; `search(implicit=True)` finds it, and the indicators count the
  implicit equations whose unknown objective bounds select.

- Dyer and Hicks (1970) cited, read on the page images, for the two
  unstable gradient functions of the IFS, with the domain they state, z/L
  from -1 to -0.01 where the forms approximate their Table 1 to within a
  few per cent; their equation 3, the gradient Richardson number
  z/L Phi_H / Phi_M^2, as an identity, and its composition with the two
  forms, z/L exactly. New kind `GradientRichardsonNumber`.
- The GUST relations of Long (1984, NMC Office Note 302) as implicit
  equations in eta = -gamma z/L: the KEYPS quartic and the cubic of
  Helfand, each with its positive root, as the source states; their
  Table 1 is computed again. New kind `ScaledStabilityParameter`. Also
  the normalized gradient function for heat of Businger et al. (1971,
  equation 12) and the form of Carl et al. (1973) as Long quotes it.
  `search(keyword="GUST")`, `search(source="dyer_hicks1970")`.

- Stability functions of the surface layer from more sources, side by
  side with those of the IFS: the SHEBA functions of Grachev et al.
  (2007); those of Cheng and Brutsaert (2005), with the ranges they were
  fitted on; the gradient functions of Holtslag and De Bruin (1988) and
  of Beljaars and Holtslag (1991) as Andreas (2002) gives them; the
  log-linear forms of Webb (1970, as Beljaars 1992 quotes it) and of
  Businger (1985); the profile functions of COARE 3.6 as its code writes
  them, checked against that code (`cross_checks.coare36_psi`). Relations
  between z/L and the Richardson numbers: Ri = z/L / (1 + 4.7 z/L) and
  the gradient function from Ri of Businger (1985), z/L from Ri of Kramm
  et al. (2013), and the bulk Richardson number of the lowest model
  level from z/L of Beljaars (1992). Beljaars (1992), Businger (1985) and
  Kramm et al. (2013) are cited for the forms already in the catalog.
  `search(keyword="SHEBA")`, `search(keyword="COARE")`,
  `search(source="beljaars1992")`.

- The roughness of the sea surface: Charnock's relation, with its
  coefficient given (AMS Glossary, Businger 1985, Edson et al. 2013) or
  0.015 within the range of rough flow Businger (1985) states; the
  Charnock coefficient from the equivalent neutral wind at 10 m of COARE
  3.5 (Edson et al. 2013, with its corrigendum and the range it was
  fitted on), of the code of COARE 3.6 and of COARE 3.0 (Fairall et al.
  2003); the roughness length of Edson et al. (2013); the roughness
  Reynolds number by its definition; the scalar roughness lengths of
  COARE 3.0 and of the code of COARE 3.6, of Beljaars (1992), and those
  of the IFS with the sea state (equations 3.30 to 3.32) and their
  approximation (3.34); the background roughness of gravity-capillary
  waves of the wave model of the IFS until CY49R1 (part VII, 3.11) and
  its coefficient from the wind at 10 m (3.15). New kinds
  `CharnockCoefficient`, `RoughnessReynoldsNumber`,
  `EquivalentNeutralWindSpeed`, `BackgroundRoughnessLength` and
  `BackgroundCharnockCoefficient`; the trade term "Charnock parameter".
  `search(keyword="Charnock")`, `search("Charnock parameter")`.

- The neutral transfer coefficients of the sea surface: those of Large
  and Yeager (2004, the CORE forcing) from the equivalent neutral wind at
  10 m; from the roughness lengths by the logarithmic profile, of
  Beljaars (1992, equations 107 to 109) and of the code of COARE 3.6;
  those of Edson et al. (2013) for a fully rough sea, above 8.5 m/s, and
  of Hersbach (2011), as Edson et al. quote it; the drag coefficient by
  its definition (Businger 1985); the neutral drag coefficient at 10 m
  from the wind, the fixed point of the loop of COARE 3.6, gustiness
  included as the code writes it, and that of the roughness length of the
  IFS, as implicit equations whose physical
  domain keeps the root of a logarithmic profile above the roughness
  length; the stability factors of Louis et al. (1982), as Beljaars
  (1992) quotes them. New kinds `NeutralSurfaceDragCoefficientForMomentum`,
  `NeutralSurfaceDragCoefficientForHeat`,
  `NeutralSurfaceDragCoefficientForHumidity`,
  `TransferStabilityFactorForMomentum` and
  `TransferStabilityFactorForHeat`, siblings of the coefficients they
  cannot replace. `Catalog.formulations_of`, `search(keyword="Louis")`.

- The hat accent, `\hat`, in notations and in the rendering of
  identifiers (`xhat` reads x̂), checked in the lists of MathJax, KaTeX
  and mathtext: the coefficient of the background roughness of the wave
  model of the IFS is written as its source writes it.

- A formulation calling another may pass it an expression of its
  inputs, coefficients and constants, as sources write a profile
  function of z/L: `psi_H(zeta=z_t / L)`. The expression has exactly the
  unit of the input it feeds, in fixed units too (a kilometre does not
  feed a metre, nor a kelvin a degree Celsius), and the units of its
  coefficients are inferred from it; the domains of the formulation
  called apply to its value, a condition of that formulation may bound
  it, and the display shows the call as written, ψ_H(z_t/L). An input
  written in it feeds the scale of the input it is passed to; an input
  on a scale other than the reference still takes an input of the
  caller. A number alone, a condition or a call is refused as an
  argument. `Part.arguments` holds the expressions passed. The guide
  says when to compose and when to call ("Composing or calling").

- The marks authors put on symbols, in notations and in the rendering of
  identifiers: the bar of a mean and the overline of a mean of a
  product, which sources of turbulence write to tell a mean from a
  fluctuation, a calligraphic letter and the bold of a vector (`\bar`,
  `\overline`, `\mathcal`, `\mathbf`, checked in the lists of MathJax,
  KaTeX and mathtext; `ubar` reads ū, `Lcal` 𝓛). The drag coefficient of
  Businger (1985) is written with his mean wind, (ū − u_s), the Obukhov
  length of the IFS is 𝓛, the bulk Richardson number of Beljaars (1992)
  has his |**U**₁|, and citations without a notation now carry that of
  their source (the IFS CY50R1, Beljaars equations 71 and 98, the AMS
  Glossary). The guide says how a note writes these marks in plain text.

- The transfer coefficient for humidity of the IFS, C_Q (equation 3.18,
  Ψ_Q being Ψ_H), and the kind `SurfaceDragCoefficientForHumidity`, the
  Dalton number, beside those for momentum and heat.
  `Catalog.formulations_of("SurfaceDragCoefficientForHumidity")`.

- Flux-profile relations of the surface layer from two bulk algorithms,
  as their sources print them. From the code of COARE 3.6: the friction
  velocity, gustiness included, and the scales of potential temperature
  and specific humidity from the air-sea differences, the Obukhov
  length, the equivalent neutral wind at 10 m of its loop, and the wind,
  temperature and humidity at a reference height; all checked against
  the test data of COARE 3.6 (u*, t*, L, U10, T10, U10N), the profile
  functions called at z/L. From Large and Yeager (2004): their profile
  functions (Paulson, −5ζ), the stability parameter, the scales from the
  transfer coefficients, the neutral wind at 10 m, the temperature and
  humidity brought to the height of the wind, and the transfer
  coefficients at that height and stability; their friction velocity is
  that of the IFS from the drag, which now cites them.
  `search(keyword="COARE")`, `search(keyword="CORE")`.

- Flux-profile relations with the profile function as an input, for the
  sources that leave it to others: the bulk method of Fairall et al.
  (1978, equations 11 and 16: the wind, the potential temperature and
  the mixing ratio at a height from their scales, and the scales from
  the air-sea differences, with alpha = 1.35 and kappa = 0.35), the
  scales of Frederickson et al. (1994, equation 1: friction velocity,
  temperature, specific humidity), in the `evaporation-duct` family with
  their other formulas; and the mean wind and potential temperature of
  Businger (1985, equations 43 and 44), written ū and θ̄.

- Surface fluxes, positive downward as their sources write them: the
  magnitude of the stress, the flux of dry static energy and the flux of
  water vapour of the IFS (equation 3.15), the last two also those of
  Large and Yeager (2004, equations 4d and 4a, now cited), and their
  sensible and latent heat fluxes (4c, 4b). New kinds
  `SurfaceDownwardSensibleHeatFlux`, `SurfaceDownwardLatentHeatFlux`,
  `SurfaceDownwardWaterVapourFlux` and `MagnitudeOfSurfaceDownwardStress`,
  linked to the CF standard names of the downward fluxes; the frozen
  subset of QUDT 3.5.3 gains `HeatFluxDensity`, `MassPerAreaTime` and
  `Stress`, with their units W/m² and kg m⁻² s⁻¹ (`docs/rosetta.md`,
  item 25).

### Changed

- The notation of Large and Yeager (2004) writes the wind difference as
  they do, |ΔU⃗|, with the arrow of a vector, `\vec`, now admitted (in
  the lists of MathJax, KaTeX and mathtext).

- Loading the catalog and searching it are faster: unit inference builds
  the text of a constraint only for a message, numerical functions are
  cached, and so are the folded words of a search. Measured on
  2026-11-08 for the bundled catalog: a first load from about 5.9 s to
  4.7 s, a later one in the same process from 4.9 s to 1.9 s, and
  searches twice as fast.

- The formulations of the IFS that took a stability parameter per height
  take the Obukhov length instead, and call the profile functions at
  (z + z_0)/L and z_0/L, as the IFS writes them: the transfer
  coefficients for momentum and heat (3.16, 3.17), the friction velocity
  and the wind at 10 m from the blending height (3.108, 3.106), the dry
  static energy and the specific humidity at 2 m (3.98 to 3.103). Their
  inputs `zeta_n`, `zeta_0M`, `zeta_0H`, `zeta_0Q`, `zeta_2`, `zeta_10`,
  `zeta_blend` and `zeta_0` give way to `L`; the notations write it 𝓛.

- A symbol of a notation that adds or subtracts is written in
  parentheses (`\left(\bar{u} - u_s\right)`): printed as given, it would
  be misread in a product or under a power. The catalog refuses it
  otherwise.

- The log-linear gradient function 1 + 5 z/L of the IFS for stable
  conditions, bounded by the range Beljaars (1992) states, 0 to 0.5, is
  NaN beyond by default. The family `boundary-layer` now requires
  `sea-water`, for the COARE 3.6 code it cites.
- The prefilter of duplicates takes a value that is not real at its
  probe points as NaN, instead of its real part, without a warning.
- The unstable gradient functions of the IFS, now bounded by the domain
  Dyer and Hicks (1970) state, are NaN by default for z/L below -1 or
  above -0.01; `outside="ignore"` computes them there.
- `basis`, `outside`, `scale` and `search`, options of `evaluate`, are
  refused as identifiers of variables.

- **A value beyond the bounds of its kind is NaN by default**, whatever
  the domains selected, as a value outside a domain is (`outside="warn"`
  or `"ignore"` computes it); the warning says so.
- The three scales of specific humidity of the surface layer, signed,
  now specialize `DimensionlessRatio`, with g/kg and kg/kg, not
  `MassRatio`, whose values are never negative.
- The dew and frost points of WMO-No. 8, Vaisala (2013) and Hardy (1998)
  are bounded by the range their sources state for them, as those of
  Sonntag (1994) are, where their notes kept it: NaN beyond by default
  (`outside="ignore"` computes them there).
- `UnitDefinition.iri` is `None` for a unit QUDT does not have, which
  nomogram declares until QUDT does.
- `ValidityDomain.bounds` may bound the output, and
  `Formulation.outside_mask` takes the output's values among its
  `values`, where every input is required: a missing or misspelt input
  is a `KeyError`, whether a domain bounds it or not. A formulation
  inverted in closed form now carries the domain
  of the input it solves for onto its output, beside its image onto the
  new input; a domain open on one side is no search interval for a
  numerical inversion.

### Fixed

- The reference of Goff (1957), written from memory, now as Murphy and
  Koop (2005) list it: "Saturation pressure of water on the new Kelvin
  scale", Transactions of the American Society of Heating and
  Air-Conditioning Engineers, 63, 347-354.
- A condition comparing an input with 0, such as `Q_0v > 0` for a flux in
  K m/s, no longer asks 0 for the unit of the input: 0 has every unit, as
  a member 0 of an implicit equation does.
- A quantity equation whose sum adds terms in two units of one
  dimension is refused when the catalog loads: the numbers were added,
  and 1500 Pa plus 15 hPa gave 1515 Pa. No formulation of the catalog
  did so.
- Likewise, a quantity equation whose function (exp, ln, log10, sin,
  cos, atan, tanh) takes a pure number in units that leave a factor is
  refused: the numeric function took the function of the numbers, and
  ln(1000 hPa / 100000 Pa) gave −4.6, not 0. No formulation of the
  catalog did so (297 arguments checked).
- Equation numbers and pages read again on the sources: the evaporation
  duct height of Paulus (1989) in unstable conditions is his equation
  A-14, not A-15, with B from A-15 and ψ from A-16, and A-14 writes
  4a/L′ where step 5, which nomogram follows, writes 4β/L′; equations
  3.11, 3.15 and 3.23 to 3.25 of part VII of the IFS documentation
  (CY50R1) are on pages 15, 16 and 19.
- `docs/security-and-compliance.md`: the attestations PyPI shows are
  those of version 0.6.0, checked after its publication.
- The stable profile functions of the ECMWF IFS (equation 3.24) carry the
  constants of Beljaars and Holtslag (1991), a = 1 and b = 2/3, where
  Holtslag and De Bruin (1988), to whom the IFS attributes the form, have
  0.7 and 0.75 (Andreas 2002, read): their labels, notes and citations say
  so, and `search("Beljaars")` finds them. The smooth-surface roughness
  lengths for heat and humidity over sea are labelled "before CY49R1".
- The anonymity check (`scripts/check_anonymity.py`) no longer stops on a
  PDF string where a backslash precedes 8 or 9, which is not an octal
  escape.

## [0.6.0] - 2026-11-04

### Added

- `nomogram.comparison.compare(..., kind=...)` compares formulations of
  sibling kinds when asked: every formulation, the reference included,
  computes the kind given or one that specializes it, as saturation over
  ice against saturation over water, both a `SaturationVapourPressure`. By
  default, every formulation still computes the reference's kind.
- Catalog family `boundary-layer`: the surface layer of the ECMWF IFS
  (CY49R1 and CY50R1, Part IV, section 3.2), after Monin-Obukhov
  similarity: the Obukhov length from the surface-layer scales, the
  gradient functions (Dyer and Hicks, Hogstrom) and profile functions
  (Paulson; Holtslag and De Bruin) of stability, joined by branches at
  neutral, the explicit bulk Richardson numbers, the roughness lengths
  over sea (smooth surface and Charnock) and over sea ice, the transfer
  coefficients for momentum and heat, which call the profile functions at
  two heights, and the friction velocity. Quantity kinds for the Obukhov
  length, the friction velocity, the roughness lengths, the stability
  parameter, the gradient and profile functions, the bulk Richardson
  number, the surface drag coefficients and the sea ice area fraction,
  with their CF standard names; the trade term "drag coefficient". The
  sources the IFS cites are recorded as to-confirm.
- Water and ice in pairs, checked source by source: the formulation of
  Murphy and Koop (2005) over liquid water, supercooled included, which
  meets theirs over ice at the triple point; MetPy 1.7.1 over ice
  (Ambaum's equation 17 with MetPy's constants) and its choice of phase
  at the triple point (`phase='auto'`); the mixed phase of the ECMWF IFS,
  over ice below 250.16 K, over water from 273.16 K and weighted by the
  liquid fraction of the condensate in between, with a quantity kind
  `MixedPhaseLiquidFraction` (under QUDT's `MassFraction`). The IFS
  formulations over water and ice cite Buck (1981) and the AERKi formula
  of Alduchov and Eskridge (1996), which the IFS names.
- The hyperbolic tangent, `tanh`, in the expressions of the catalog.
- The rules of WMO behind the dew point of a radiosonde: the Manual on
  Codes (WMO-No. 306, Volume I.2, 2025), whose Regulation B/C25.7.2.7.1
  derives it from the function of the Technical Regulations or a near
  equivalent, and the Technical Regulations (WMO-No. 49, Volume I), which
  refer formulas to the guides. The formulations WMO-No. 8 (12.4.1) names
  for radiosondes say so in their notes, found by `search("12.4.1")`.
  Sonntag (1994) and Murphy and Koop (2005), now read, give the ranges
  the authors state: -100 to 100 °C over water for Sonntag, above 0 °C
  over water for Hyland and Wexler (1983), and those of Murphy and Koop;
  these formulations invert without a search interval. The 2011 edition
  of the Technical Regulations, updated in 2012, gives Goff (1957) its
  range, -50 to 100 °C, and the rule that Members use it.
- The lifting condensation level of the ECMWF IFS (6.74): its temperature
  by the empirical formula of Davies-Jones (1983), and its pressure from
  the potential temperature of the departure level, whose reference
  pressure, which the IFS does not give, is an input and cancels; their
  composition from the temperature and the dew point.
- The diagnostics of the ECMWF IFS near the surface (CY49R1 3.9, CY50R1
  3.10, cited in both): the dry static energy and the specific humidity
  at 2 m, interpolated with the profile functions and the arctangent
  weight of CY49R1; the wind speed at 10 m from a blending height, with
  the rule choosing it in the note; the friction velocity of the
  diagnostics; the visibility by Koschmieder's law, with a quantity kind
  `Visibility` and the extinction coefficient as QUDT's
  `AttenuationCoefficient`, in m-1.
- Wikidata links of the surface layer: the Monin-Obukhov length (narrow,
  the atmosphere's), the friction velocity, the roughness length (narrow,
  the wind's), the bulk Richardson number and the sea ice concentration;
  and the first references linked, Hogstrom (1988) and Holtslag and De
  Bruin (1988), found by their DOI.
- The arctangent of one argument, `atan`, in the expressions of the
  catalog, written `\arctan`; `atan2` is not allowed.
- `docs/security-and-compliance.md`: an assessment file for those who
  approve the use of nomogram on a laboratory network, offline in
  particular: run-time behaviour, the checks of development and
  publication with their evidence, offline installation, licences and
  rights of sources, regulatory landmarks (GDPR, Cyber Resilience Act,
  text and data mining), known limits, and a checklist mapped onto the
  DevSecOps cycle and the NIST SSDF. Linked from the README.
- `docs/shared-vocabularies.md`: how nomogram builds on QUDT, CF and
  Wikidata and contributes to them in return, and, technically, the chain
  a contribution to QUDT goes through, from the issue to a release (the
  manual pre-test and QUDT's CI in the fork, SHACL inference and
  validation), with how nomogram follows QUDT offline. Linked from the
  README.
- `nomogram.plot.plot_deviation_profile`: the relative deviations from
  the reference along a vertical coordinate, a height upwards, a pressure
  downwards on a logarithmic axis, with reference levels as vertical
  lines (`references`) and off-scale curves as in `plot_deviations`.
- `docs/humidity-aloft.md`: why the lineage of data should cite the
  formulations that made them; the formulas of WMO and its rule for the
  dew point in BUFR messages; the formulations a user may take against
  Sonntag (1994), which WMO names for radiosondes, along the
  reference atmosphere, the false round trip through the dew point,
  which widens the gap aloft (-10.1 % on the vapour pressure with Tetens
  at 11 km for a relative humidity of 50 %, -1.3 %RH on the relative
  humidity recomputed from it), the saturation over ice or in mixed phase
  against that over water, which the relative humidity of a radiosonde,
  of MetPy or of the IFS takes below 0 °C (-42.6 % at 11 km), and WMO's
  OSCAR requirements in %RH; with its figure and script
  (`docs/examples/humidity_aloft.py`).
- The saturation vapour pressure formulations of radiosonde humidity
  producers: Vaisala's conversion formulas (2013), a simplified base-10
  form over water (-20 to 50 °C) and over ice (-70 to 0 °C), its equation
  over ice, its dew point and its absolute humidity; Hardy's ITS-90
  refit of Wexler's formulations (1998), over water and over ice, with
  his dew and frost point inverses, the formulation of Vaisala's RS41.
  Vaisala's stated fits, 0.083 % against Wagner and Pruss and 0.052 %
  over ice, are relations nomogram verifies (reproduced).
- The WMO report on the 2022 upper-air instrument intercomparison (IOM
  No. 143) names the formulation of each radiosonde: those of the
  catalog carry it in their note and the keyword `radiosonde`.
- Simple formulas of the ECMWF IFS (CY49R1, the same numbers in CY50R1):
  the square of the Brunt–Väisälä frequency (equation 5.2; a new kind,
  `SquareOfBruntVaisalaFrequency`, CF
  `square_of_brunt_vaisala_frequency_in_air`), also against the lapse
  rate through its definition; the dry static energy (12.36 and 3.5; a
  new kind, `DryStaticEnergy`), beside Bechtold's form; the geopotential
  at a constant gravity, Φ = g z (12.2), whose geopotential height is the
  geometric altitude, 16 m from ERA5's conversion at 10 km; the pressure
  of the half and full model levels (Part III, 2.11). The radius of its
  Earth and the N₀² of its stability tropopause are constants.
- The critical lapse rate of the stability tropopause of the IFS,
  g/c_p − T N₀²/g, written by nomogram from its criterion 6.79 and
  equation 5.2: from 3.6 to 4.7 K/km between 240 and 200 K.
- The specific humidity from the vapour pressure (12.4), the virtual
  temperature without condensates (12.7) and the density of moist air
  (12.6) with the constants of the IFS, and the density from the
  pressure, the temperature and the specific humidity, as its physics
  computes it.
- Notations may use `\partial`, which MathJax, KaTeX and mathtext all
  render.
- The CF standard name `square_of_brunt_vaisala_frequency_in_air` joins
  the frozen CF subset, for the static stability of the IFS.
- The profiles of the ISO standard atmosphere (ISO 2533): the temperature
  against the geopotential altitude, from −2 to 80 km in the standard and
  from −5 km in its Addendum 2, two citations whose domains add up; the
  temperature and the pressure of one layer (equations 11 to 13), with
  the gas constant of the standard; the pressure against the pressure
  altitude (Addendum 1), the inverse of `iso2533_pressure_altitude`
  within a few millimetres.
- A kind `DensityOfDryAir`, sibling of `DensityOfMoistAir`: the density
  of air without water vapour, such as that of the ISO standard
  atmosphere. Neither feeds an input of the other.
- The physical characteristics of the ISO standard atmosphere (ISO 2533):
  the acceleration of free fall against the geometric altitude, the air
  density, the pressure scale height (a new kind, `PressureScaleHeight`),
  the speed of sound, the dynamic viscosity of Sutherland, the kinematic
  viscosity and the thermal conductivity, with the constants of the
  standard (`R_iso2533`, `kappa_iso2533`); at mean sea level they give the
  values of its Table 3. ISO 2533 is cited for Lambert's normal gravity
  and for the geopotential altitude, a new trade term.
- `docs/rosetta.md` gains a glossary of physical assumptions (adiabatic,
  isentropic, dry adiabatic, moist adiabatic, pseudoadiabatic, ideal
  gas, hydrostatic, isothermal, lapse rate and vertical gradient), after
  the AMS Glossary of Meteorology and the IUPAC Gold Book. The catalog
  and the documentation write one form of each; a test refuses the
  variants left to citations (`perfect gas`, `dry-adiabatic`...).
- The lapse rate and the vertical gradient of air temperature, two
  sibling kinds, are defined from each other, Γ = −dT/dz as CF defines
  `air_temperature_lapse_rate` (`lapse_rate_definition`,
  `vertical_temperature_gradient_definition`): one feeds an input of the
  other only through a definition, in a composition. The dry adiabatic
  lapse rate g/c_pd comes so from Bechtold's equation 38, which prints
  dT/dz (`bechtold2015_dry_adiabatic_lapse_rate`).
- Quantity kinds `SpeedOfSound` (with the CF standard name
  `speed_of_sound_in_air`, narrower), `DynamicViscosity`,
  `KinematicViscosity`, `ThermalConductivity` and `InverseSquareTime`,
  and units Pa·s, m²/s, W/(m·K) and s⁻² (QUDT writes /s²), from QUDT
  3.5.2: the standard atmosphere and the IFS need them.
- Pre-commit hook `check-integrity`, replayed by CI on the whole
  repository: it refuses hidden characters (format, private use and
  unassigned code points, variation selectors, control characters other
  than tab and line ends), files that stay local (`_priv/`, `.claude/`,
  `CLAUDE.md`, `CLAUDE.local.md`, `.mcp.json`), an AGENTS.md outside the
  root, and the instruction files of other coding agents. The messages
  name the file, the line and the code point, never the text.
- `.github/CODEOWNERS`: AGENTS.md and the instruction files of coding
  agents at any depth, `.github/`, `.vscode/`, `.pre-commit-config.yaml`
  and `scripts/` need the maintainer's review. AGENTS.md and the
  contributing guide say how a pull request from someone else is read.
- An equivalence or a proportionality that simplification leaves open is
  simplified again with the inputs taken positive when every bound of
  the relation is above zero, as identities of logarithms and of
  fractional powers need (`log10(x*y)` and `log10(x) + log10(y)`); the
  verdict's method says so.
- A ruff rule (`TID251`) refuses SymPy's parsers (`sympify`,
  `parse_expr`) in the package and its tests: a formula is read only by
  `parse_expression`, against its whitelist.
- `docs/rosetta.md` maps nomogram's mathematical terms to SymPy's: the
  same concept under two names, the same name for another concept,
  identifiers read as typography, and the three senses of equality. Two
  of its entries are corrected: SymPy's physical constant is
  `sympy.physics.units.quantities.PhysicalConstant`, and a composition
  substitutes as `xreplace` does, not `subs`.

### Changed

- `docs/security-and-compliance.md` as of 4 November 2026: the data
  nomogram reads, plain TOML and JSON read by the standard library, and
  the only file it writes; two-factor authentication; the alerts raised
  and handled; randomized tests of the expression parser, now in the
  tests (`tests/test_expression_fuzz.py`). The rules on the rights of
  sources are written in CONTRIBUTING (checklist item 13, done), and
  bringing this page up to date is a step of releasing.
- The bundled QUDT subset is extracted from release 3.5.3 (20 October
  2026), the latest, rather than 3.5.2: the kinds, units and CF links
  nomogram bundles are unchanged, and no new QUDT kind replaces a local
  one. The CF standard name table stays at version 95, still the
  current one.
- The formulation over ice of Sonntag takes the constant of the original,
  24.7219, where Vömel prints 24.721994 (0.0094 % more); the note keeps
  both.
- MetPy's saturation vapour pressure over water takes its reference point
  from two named constants, as MetPy does (`sat_pressure_0c`, 6.112 hPa,
  and `T0`, 273.16 K), shared with its form over ice.
- Quantity kinds are neutral as to the medium, as QUDT's are, unless the
  medium is part of the quantity; a CF name that names a medium is then a
  narrow match: `air_potential_temperature` for `PotentialTemperature`
  and `mole_fraction_of_water_vapor_in_air` for
  `MoleFractionOfWaterVapour`, no longer exact ones, whose descriptions
  name a fluid and a gas mixture rather than air. The rule is in the
  catalog guide, and the kinds added in this version follow it.
- The Wikidata item "density of air" (Q1511415), the density of the
  atmosphere moist or dry, is a broad match of `DensityOfMoistAir`, no
  longer a close one, and of `DensityOfDryAir`.
- `nomogram.comparison.compose` lets a temperature feed one in the other
  unit (kelvins and degrees Celsius, as `compare` does) and a dew or frost
  point feed the temperature of the formula evaluated at it, as calls in
  the catalog already allow.
- The axis of deviations names the reference once when it cites nothing,
  such as a composition, rather than repeating its label below.
- The build backend `uv_build` is accepted up to 0.13 (below 0.14).
- The square of the first eccentricity in `wmo_normal_gravity_wgs84` is
  named `e__2`, written e², no longer `e2`, written e₂: the WMO Guide
  prints only its value.
- Numeric functions compute their common subexpressions once
  (`lambdify(cse=True)`): about 5 times faster on the longest
  compositions, to a relative 2e-14.
- SymPy 1.14 or later is required (was 1.13). SymPy 1.13.0 dates from
  July 2024 and 1.13.3, its last release, from September 2024: more
  than two years, the delay after which SPEC 0 drops a core package.
  SymPy 1.14 is the version the CI tests. Only environments pinned to
  torch 2.6 (`sympy==1.13.1`) are left out; torch 2.7 and later require
  `sympy>=1.13.3`.

### Fixed

- The check of the registry of verdicts compares the place of a maximum
  to 10⁻⁶ of the domain: on a plateau inside it, the rounding of numpy's
  vectorised functions moves it by about 10⁻⁷ from one processor to
  another, which failed the check on some machines.
- No identifier changes a numeric result any more by taking a name of
  the code `lambdify` generates: `e * exp(1)` gave 4 at e = 2 instead of
  2e, and an identifier `nan` replaced the NaN of a piecewise definition
  where no condition holds. The samples of relation verdicts are
  computed the same way.
- Inversion: a solver recursing without end (the dew point of
  `metpy171_dew_point`) no longer crashes; the numerical inverse takes
  over, as it does for the inverse of a scale conversion. A closed form
  holding Euler's number is no longer discarded, and the Celsius offset
  of a closed form no longer takes the name of a coefficient.
- Reading an expression: a number computed exactly with too many digits
  is refused even when it is not written as two numbers
  (`sqrt(3) ** 30000000`, `exp(ln(3) * 30000000)`), and so are a complex
  number (`(-1.0) ** 0.5`, `(-8) ** (1/3)`), an infinity (`0 ** -1`)
  and a number beyond the largest float, with an `ExpressionError`
  instead of an `OverflowError` or a NaN at evaluation.
  `compile_numeric` refuses repeated arguments.
- The dimensional analysis takes a decimal exponent at its exact decimal
  value, where `nsimplify` could guess a nearby number (`sqrt(2)` for
  1.4142135623730951).
- The equation of a composition whose part calls other formulations
  writes their renamed coefficients and constants as their owner does
  (T₀), no longer with the owner's key as a superscript
  (`T_{0,saturation,vapour,pressure}^{metpy171}` in six compositions,
  such as `metpy171_relative_humidity_dew_point_pressure`).
- A relation involving a derived formulation is no longer simplified,
  whatever its length, as 0.5.0 stated: two compositions of 1 875
  characters did not simplify in 280 s. Whether the object of a
  proportionality is proportional to a power of an input with a
  conventional scale is tested on the samples, no longer simplified
  (more than 150 s for a composition). No verdict of the catalog
  changes.

### Security

- CI and the release workflow use uv 0.13.5, which no longer trusts the
  eMudhra/emSign root whose intermediates were compromised
  ([GHSA-hq85-5cpj-mr62](https://github.com/astral-sh/uv/security/advisories/GHSA-hq85-5cpj-mr62)).

## [0.5.0] - 2026-10-31

### Added

- Family `atmosphere`: the vertical coordinates, each a quantity kind
  defined after a text in force (CF standard names, WMO-No. 8 2024, the
  IFS documentation, and for aviation the SERA regulation, which takes
  over the ICAO definitions). Geopotential, geopotential height and the
  thickness of a layer, pressure altitude, ellipsoidal and geoid heights,
  the lapse rate (-dT/dz) and the vertical temperature gradient (dT/dz)
  as siblings, surface and mean-sea-level pressures, QNH and QFE, and the
  altitude and height of aviation, altimetric rather than geometric
  (SERA's guidance material). Kinds that differ by metres never feed
  each other: a geopotential height never feeds an altitude, and a
  pressure altitude, a sibling of the geopotential height as in QUDT,
  feeds neither. Trade terms give what each community means by
  geopotential, altitude, height, elevation, pressure altitude and
  flight level. The surface altitude and the height above the surface
  move to this family, which `radio` now requires. Guide
  `docs/vertical.md`.
- The standard acceleration of free fall, g_n = 9.80665 m s-2 (3rd CGPM,
  1901), a conventional constant.
- From one vertical coordinate to another: the geopotential height from
  the geopotential (WMO-No. 8, 12.12); between geometric altitude and
  geopotential height with the radius of the U.S. Standard Atmosphere
  (ITU-R P.835-7, 1a and 1b) and with the spherical Earth of the IFS
  (ERA5); for a GPS radiosonde, from the geometric height and the
  latitude on WGS 84 (WMO-No. 8, 12.15 and 12.16), composed of a normal
  gravity, an effective radius and the generic form of 12.13 and 12.15;
  the normal gravity of the Smithsonian tables (12.14). Kind
  `GeodeticLatitude` (CF `latitude`, broader).
- The hydrostatic atmosphere: the hypsometric equation with the mean
  virtual temperature of the layer, in the pressure form of WMO-No. 8
  (12.17) and the geopotential form of the IFS (Part III, 2.20); the
  pressure in a layer of constant temperature gradient and in an
  isothermal layer (U.S. Standard Atmosphere 1976, 33a and 33b, with its
  constants R* and M0); the reduction of a station pressure to sea level
  in the two forms of WMO-No. 8 (3.2 and 3.1), with the gas constant of
  dry air it gives; the dry adiabatic gradient (Bechtold 2015, 38, with
  its g = 9.81 m s-2). The assumptions each source states are recorded.
- The reference atmosphere of ITU-R P.835-7, temperature (2a-2g) and
  pressure (3a-3g) against the geopotential height up to 84.852 km'; each
  pressure layer written as the general form of the U.S. Standard
  Atmosphere with its values as coefficients. The pressure altitude by
  inversion of that pressure (numerical: the source's layers meet with
  small jumps), and the NWS formula in feet.
- Interpolation between two levels, each scheme a formulation cited by
  every source that uses it: the wind linear in ln p (FULL-POS, MetPy,
  earthkit-meteo); the temperature linear in ln p (MetPy,
  earthkit-meteo, NMC after Ziv and Alpert 1994, and between the
  significant levels of a radiosonde report, WMO-No. 306), linear in p
  (FULL-POS, ECMWF option) and linear in altitude; the specific humidity and the relative humidity linear in p
  (FULL-POS); the geopotential height linear in ln p. `docs/vertical.md`
  compares them on the ITU-R reference atmosphere.
- The water vapour of the ITU-R reference atmosphere (P.835-7, 6 and 8),
  against the geometric height.
- The Celsius temperature from the thermodynamic temperature, t = T - T0
  (SI Brochure, 2.3.1), with the exact constant T0 = 273.15 K: in a
  composition, it lets a temperature in kelvins feed an input in degrees
  Celsius.
- Extrapolation below the surface, as ECMWF post-processes ERA5 (FULL-POS;
  Trenberth et al. 1993, NCAR TN-396): the surface temperature from a
  model level through the standard lapse rate; the temperature, the
  geopotential and the mean sea level pressure of a dry column of uniform
  lapse rate, in their exact forms and in the third-order expansions the
  operational code uses. The FULL-POS documentation prints an inverted
  logarithm in two of these equations; the citations record it and the
  corrected form, given by Trenberth et al.
- `nomogram.plot.plot_profile`: a vertical profile, the values of each
  formulation along x against the vertical coordinate along y; a pressure
  goes downwards on a logarithmic axis labelled with plain numbers, a
  height upwards. With the option sets, as the other plots.
  `nomogram.plot.plot_profiles` draws several side by side, one panel per
  quantity, on a shared vertical coordinate in the unit of the first; the
  figure widens until every legend and x-axis label fits in its panel,
  and the signature takes a band of its own below them. Each tick of a
  pressure axis is labelled on its own, 0.1 hPa included.
- Composed formulations: `bind` may rename the inputs of one part only,
  so that one formulation computes two inputs at different arguments (a
  potential temperature at two levels). A part on no conventional scale,
  such as an interpolation or a definition, feeds an input on the
  reference scale, where nothing is converted: its temperatures take that
  scale. An input of a part that another part computes is refused, as a
  bind to its name is.
- The thermodynamics of MetPy 1.7.1 that its vertical tools use, with its
  constants: the potential temperature and its inverse, the vapour
  pressure from the mixing ratio and the mixing ratio from the vapour
  pressure, the saturation mixing ratio, the dew point (Bolton's
  coefficients), the virtual temperature, the density of moist air, and
  the relative humidity from the mixing ratio, the specific humidity or
  the dew point. Each names the printed equation it takes the form of,
  and agrees with the values MetPy prints in its docstrings and tests,
  evaluated as MetPy codes it: with `scale="ignore"` for the dew point,
  whose IPTS-68 coefficients nomogram otherwise brings onto ITS-90, a
  few millikelvins.
- The density of moist air from the pressure and the virtual
  temperature (Bechtold 2015, 23).
- Humidity between two levels as MetPy practises it, each scheme a
  formulation citing the code that applies it: the dew point linear in
  ln p (its layers; what a Skew-T draws) and in p (its stability
  indices), the specific humidity and the mixing ratio linear in ln p, the
  mixing ratio linear in p (Galvez-Davison index), the potential
  temperature linear in ln p (its mixed parcel), the specific humidity
  linear in the potential temperature (its isentropic analysis). The
  potential temperature between two levels whose temperature is linear in
  ln p, on which MetPy places an isentropic surface (after Ziv and Alpert
  1994). The relative humidity between two levels by each of these
  practices, composed from them: `docs/vertical.md` compares them on the
  ITU-R reference atmosphere, in a figure, and reproduces MetPy's mixed
  parcel from the formulations.
- The specific humidity between two levels, its logarithm linear in that
  of the pressure, a scheme nomogram writes without a source, and the
  relative humidity that follows: within 0.03 point of the reference
  atmosphere's at 700 hPa, by compensation (q 2.5 % too humid, the
  temperature in ln p 0.3 K too warm), where the chords in q are 12.2
  and 13.4 points too humid.
- The pressure of an isentropic level between two pressure levels, in
  closed form, by four of the relations between temperature and pressure
  Ziv and Alpert (1994) compare: the potential temperature linear in p or
  in p^kappa, the temperature linear in height or in p^kappa; the fifth,
  the temperature linear in ln p, is MetPy's potential temperature between
  two levels. A misprint of their equation 15 is recorded and corrected.
- The pressure altitude of the ISO standard atmosphere in closed form,
  layer by layer from -1 450 to 47 000 m (ISO 2533, Addendum 1, 1985),
  checked against its printed hypsometrical tables. ISO 2533 (1975) cited
  on the conversions between geopotential and geometric altitudes.
- `nomogram.comparison.partial` fixes some inputs of a formulation, as
  `functools.partial` fixes arguments: the two levels of an
  interpolation scheme, so that schemes compare along the target
  pressure. `compose` and `partial` take a `label`, for the legends of
  plots. `partial` checks that each value is a quantity of the dimension
  of its input.
- Display option `grid`: a light grid behind the curves of a plot, drawn
  by the preset `DisplayOptions.DOCUMENTATION`, so that the figures of
  the documentation no longer set it themselves.
- Functions `sin` and `cos` in expressions. An angle in their argument
  is in radians: a variable in degrees there is refused, pint counting
  the degree as a pure number.
- From QUDT 3.5.2: the kinds `Length`, `AccelerationOfGravity`,
  `TemperatureGradient`, `Velocity` and `Speed` (with the CF names of the
  wind) and `PlaneAngle`, and the units m s-2, m2 s-2 (added to
  `SpecificEnergy`, CF's unit of the geopotential), K m-1, ft, rad and
  degree.
- The catalog guide states one rule for kinds and trade terms: a kind
  specializes another only when its values can feed every input of the
  other, a look-alike gets a sibling kind, and each meaning of a trade
  term points to the quantity its source defines.

### Changed

- `compare` refuses a value that would feed several inputs of one
  formulation, such as the target pressure and the two levels of an
  interpolation scheme, and points to `partial` to fix all but one; it
  gave them all the same value.
- An inversion no longer waits for SymPy to check the closed forms it
  finds, which nomogram checks numerically anyway: the dew point of
  MetPy's saturation vapour pressure is found in 4 s rather than 24 s.
- Loading the catalog compares the canonical forms of two formulations,
  to refuse duplicates, only where cheaper fingerprints meet, within
  rounding: the bundled catalog loads in about 1.2 s rather than 3 s.
- An expression nomogram derives from others (a composition, branches,
  calls) is no longer bounded in length as a written one is: its parts
  bound it: `nomogram.expression.parse_expression` takes `limit`
  (`MAX_SOURCE_LENGTH` by default, `None` for none). A relation that
  involves one is decided on samples, SymPy's simplification having no
  bound on its cost. A factor that SymPy
  simplifies away between two calls of a part of a composition stays
  declared.

### Fixed

- On PyPI, the links and images of the README lead to the files of the
  release; relative, they led nowhere. The release workflow makes them
  absolute, at the release's tag, before building, and checks the built
  description (`scripts/absolute_links.py`), links whose text is code
  included; the README of the repository
  keeps its relative links, its figure included.

## [0.4.0] - 2026-10-28

### Added

- Pre-commit hook `check-image-metadata`: an image carries no metadata
  (text, EXIF and its geolocation, XMP, IPTC, comments, timestamps,
  colour profiles), PNG, JPEG, GIF, WebP and SVG read, other formats
  refused as not checked. The anonymity hook searches the metadata of
  PDF files, decompressed when compressed, which keep their authors.
- README section "Data sources": the QUDT, CF and UCUM material bundled
  in the package, with its versions and licenses. `CITATION.cff` and
  `.zenodo.json` reference QUDT and the CF standard name table.
- The data notice credits the UCUM codes of the units (Regenstrief
  Institute, UCUM License 1.1), which QUDT identifies as third-party
  material.
- Search by unit: `Catalog.search(unit=...)` finds what works in a unit,
  named by its QUDT name, symbol, UCUM code, label or pint expression
  (`unit="hPa"` is `unit="HectoPA"`). Formulations link to the units of
  their variables, constants and declared coefficients, constants and
  scales to theirs, so `uses` and `used_by` reach units.
- The URL of a reference or a cross-check can be searched, whole or with
  wildcards (`*archive.org*`).
- Formulations link to their Wikidata items, with their SKOS relation and
  the date they were checked: the Goff-Gratch equations over water and
  ice (Q3433288, broader), the five Buck correlations (Q4787919, the
  group, broader) and Tetens (1930) (Q28231917, close). A search by item
  finds them (`search("Q4787919")`).
- Design goals, stated in AGENTS.md: alternatives side by side; validity,
  scale and sources stated, never invented; open, machine-readable data;
  one source for every output; links to shared vocabularies. `python -m
  nomogram.catalog stats` (and `nomogram.catalog.stats`) prints the
  indicators of how far the catalog covers them, such as formulations
  with a validity domain or quantity kinds with a CF standard name.
- The constant `pi` may be written in expressions (Planck's law, the
  Stefan-Boltzmann constant, the Coriolis parameter need it). It is
  rendered `\pi`, and `pi` is a reserved name that no identifier may take.
- Piecewise definitions in expressions, `piecewise((expression,
  condition), ...)`: each condition is an interval of one input (a
  comparison, or two chained in one direction), the same input for every
  branch, and the formulation gives NaN where none holds. Loading checks
  the intervals (one input, no overlap, none empty) and the units: bounds
  take the unit of their input, and a quantity equation is checked by
  pint branch by branch. The formula is rendered on one line in a left
  brace, one string for LaTeX, Markdown and mathtext. A power or a
  quotient applies to the whole definition, whose conditions stay as
  written (1 / e_s, for a saturation pressure by branches). It is
  inverted branch by branch when each branch is strictly monotonic on its
  interval, the inverse taking the images of the intervals as conditions,
  numerically otherwise (a constant branch, for one). An equivalence between piecewise definitions is proved
  branch by branch when their conditions agree, and checked on samples
  otherwise; in a composition, conditions bound inputs of the composed
  formulation.
- Formulations by branches: a catalog entry with `branches = [{
  formulation, where }, ...]` takes the pieces of its piecewise definition
  from formulations of the catalog, which keep their own sources and
  domains. Its expression, inputs, coefficients and constants come from
  the branches; the domains of each branch apply where its condition
  holds, unless a source of the formulation states its own. `uses` and
  `used_by` link the formulation and its branches, and the legend of a
  single formula lists them (`nomogram.model.Branch`, `Formulation.branches`,
  derivation method `"branches"`).
- Quantity kind `SaturationVapourPressure` (Wikidata Q2387102, close):
  over water or over ice, as a formulation states, or over each on one
  side of a temperature. Formulation `psychrolib_saturation_pressure`, the
  saturation pressure of PsychroLib: Hyland and Wexler over ice up to the
  triple point, over water above, by branches. Unlike ASHRAE, which
  switches at the freezing point and leaves a step of 0.06 Pa, the two
  branches meet. A cross-check reproduces PsychroLib on six temperatures
  around the switch.
- Units of physical constants, from QUDT 3.5.2: J/K, J·s, m/s, mol⁻¹,
  J/(mol·K), W/(m²·K⁴), kg/mol and J/kg. QUDT writes `/mol`; nomogram
  writes mol⁻¹, as the SI Brochure does.
- A logo, drawn by code (`scripts/make_logo.py`): NOMO, whose N is a
  working nomogram, then a sphere of linked nodes, M and a globe. Light
  and dark variants, a banner with the word "nomogram", an icon and a
  favicon ([docs/logo.md](docs/logo.md)).
- The figures that `plot_values` and `plot_deviations` create are
  signed with the logo, at the right edge, on the line of the x-axis
  label (`signature=False` leaves it out). A figure given through `ax` is
  never signed. `nomogram.plot.sign` signs any figure; the signature is a
  vector artist, which `remove()` takes off.
- Quantity kind `SpecificEnergy` (QUDT, Wikidata Q3023293), in J/kg.
- A formulation may call others in its expression, each at its own
  arguments, as sources write them: `expression = "100 * e_w(p=p, t=t_d) /
  e_w(p=p, t=t)"` with `calls = { e_w = "..." }`. Arguments are named and
  checked (kind, unit, scale); the domains of each formulation called
  apply to each call; coefficients, and constants in conflict, are
  renamed for the computation, so that two formulations never meet, and
  found by the name they are written with. The relative humidity from
  the dew point of WMO-No. 8 (4.B.11) is the first such entry.
- Units of coefficients are inferred through every level of a
  composition of compositions.
- The specific latent heats of vaporization and sublimation of the
  ECMWF IFS, linear in temperature (CY49R1, equations 12.1 and 12.2),
  with the triple point temperature T_0 of the IFS and the quantity kind
  `SpecificLatentHeat` (that of QUDT, ahead of its release), specialized
  for vaporization and sublimation.
- The other formulas of WMO-No. 8, Annex 4.A that need no solver: the
  mixing ratio, specific humidity and vapour concentration from masses
  and a volume (4.A.1 to 4.A.3), the mole fraction of water vapour from
  amounts of substance and from the mixing ratio (4.A.4, 4.A.5), the
  vapour pressure from the mole fraction (4.A.6, proven equivalent to its
  form in the mixing ratio), the saturation vapour pressures of moist air
  from the saturation mixing ratios (4.A.9, 4.A.10), and the relative
  humidity from the mixing ratios (4.A.16), which is not 100 r / r_w. The
  WMO's bound of 0.5 % on e'_w = e_w (4.A.11) is an assumption stated by
  another source where e = RH e_s. The QUDT quantity kinds Mass, Volume,
  AmountOfSubstance and MoleFraction, and the local ones
  MoleFractionOfWaterVapour, SaturationMixingRatioOverWater and
  SaturationMixingRatioOverIce.
- Three definitions of WMO-No. 8, Annex 4.A: the vapour pressure of
  moist air e' = r p / (0.62198 + r) (4.A.6), and the relative humidities
  with respect to water and to ice (4.A.15, 4.A.17), with their conditions;
  the quantity kind `RelativeHumidityWithRespectToIce`. A definition may
  be a numerical value equation when its source prints it so.
- Proportionalities: a relation may state that a formulation equals
  another times a constant factor. nomogram proves it, or holds it to the
  printed precision of the coefficients, and says what the factor is the
  ratio of, whether the two are equal to the printed precision, and
  whether a shift or a factor of a temperature or a salinity would explain
  it (a factor is left aside for an input the object is proportional to,
  where it cannot tell). An equivalence or a proportionality without a
  citation is computed by nomogram. A `given` expression may convert a
  unit. Murray (1967) is Tetens (1930) in kelvins, to the printed
  precision.
- Assumptions: a citation lists those its source states; a formulation
  notes the others with their status (stated by another source, deduced,
  suspected). The legend shows them and `search(assumption=...)` finds
  them. First ones: the constant specific heats of the IFS and Ambaum
  latent heats, the ideal gas and the enhancement factor left out where
  e = RH e_s, the 0 degC at 273.16 K of Goff and Gratch and Murray.
- `docs/rosetta.md` maps the terms of nomogram to MathModDB and Wikidata
  (defining formulas, symbols tied to quantities, sources, approximations),
  with only the correspondences checked in MathModDB 2.0.0 and Wikidata.
- Definitions and identities: a formulation may be true by definition
  or an exact consequence of definitions (`nature`), with the conditions
  under which it holds (`conditions`). The latent heat of fusion as that
  of sublimation minus that of vaporization is the first, cited to
  Bechtold (2015, equation 40) and Ambaum (2020).
- Formulations derived by nomogram: a composition, branches or calls
  without a citation of their own are derived (`Formulation.derived`),
  said so in the legend, counted by the indicators, and found by
  `search(provenance="derived")`. The latent heat of fusion of the ECMWF
  IFS, which the IFS does not print, is derived from its latent heats.
- The specific latent heats of vaporization and of melting of Ambaum
  (2020), linear in temperature, with the units and the 0-100 degC
  range the article states, and the quantity kind
  `SpecificLatentHeatOfFusion`.
- Formulations of WMO-No. 8 (2024), Annex 4.B:
  - the enhancement factor f(p) (4.B.5);
  - the saturation vapour pressures over water and over ice in moist air,
    as compositions of f(p) with 4.B.1 and 4.B.3 (4.B.2, 4.B.4);
  - the relative humidity with respect to water (4.B.10);
  - the dew point (4.B.6), with the enhancement factor as an input or
    taken from 4.B.5.
- The submodules are attributes of the package, imported the first time
  they are used (PEP 562): `import nomogram as nomo`, then `nomo.catalog`,
  `nomo.comparison`, `nomo.plot`... `import nomogram` stays light, and type
  checkers see each submodule.
- A dew point may be given in K as well as in degC. QUDT has one kind for
  it, CF writes it in K and empirical formulas in degC, so
  `DewPointTemperature` takes units with and without an offset, an
  exception to the scale rule declared in the extraction script.
- Physical constants state their nature: `exact` (a defining constant of the
  SI, or one derived from them alone), `conventional` (attributed by
  agreement, VIM 2.12) or `measured` (VIM 2.10), with an optional standard
  uncertainty and the conditions the value holds in. A value may be written
  as decimal text (`"287.0500"`) to keep the digits the source prints.
  `nature` is optional in a catalog file, so files written for 0.3 still
  load; every bundled constant states it. A search finds constants by
  nature and conditions.
- A constant may carry the formula its source defines it by, from other
  constants (`definition`, `constants`). The value used stays the one
  printed; loading checks it in exact arithmetic, against the formula
  computed from the printed and from the unrounded values of its
  components: within the uncertainty given, as a truncation for an exact
  constant, else to half a unit of its last digit, or within a
  `tolerance` explained in a `note` when the source departs from its own
  formula. `uses` and `used_by` link a constant to its components.
- Physical constants of the SI and of the ECMWF IFS, each linked to
  Wikidata where an item exists:
  - in `core`, the defining constants c, h, k and N_A (SI Brochure, 9th
    edition, table 1), and the molar gas constant R = N_A k and the
    Stefan-Boltzmann constant derived from them (CODATA 2022);
  - in `moist-air`, the constants of the IFS (CY49R1, Part IV, chapter
    12): c, h, k and N (the CODATA 1986 values), sigma, R = N k, the molar
    masses and gas constants of dry air and water vapour, the specific
    heats of dry air, water vapour, liquid water and ice, and the latent
    heats of vaporisation and sublimation at the triple point, each
    derived constant with its definition.
- Atmospheric thermodynamics of Bechtold (2015), the ECMWF training
  notes: the virtual temperature, defined from the density of moist air
  (23) and computed from the specific humidity or the mixing ratio (25,
  the two forms proven equivalent) or with the coefficient 0.608, equal to
  (1 - epsilon) / epsilon to the printed precision; the potential
  temperature of dry air (28) and of moist air (35), the virtual potential
  temperature (36, printed with p and p0 swapped) and the reversible
  equivalent potential temperature (46), with their stated and deduced
  assumptions; the specific humidity and the mixing ratio from the vapour
  pressure (Table 1) and the mixing ratio from the specific humidity (22);
  the saturation vapour pressure over water from Clausius-Clapeyron with a
  constant latent heat (53), and the Magnus form in kelvins (54), Buck
  (1981) with C = 6.112 hPa, proven proportional to it. The local quantity
  kinds VirtualTemperature, PotentialTemperature,
  VirtualPotentialTemperature, EquivalentPotentialTemperature,
  DensityOfMoistAir and MassRatioOfTotalWaterToDryGas, linked to Wikidata
  where an item exists, and the QUDT kinds Density and MassRatio. The
  conversion q = r / (1 + r) is marked as an identity.
- A quantity kind declared by the catalog may carry CF standard names,
  from the frozen CF subset, like a conventional scale; a search by the
  name finds it and its formulations. The virtual, potential and
  equivalent potential temperatures and the density of moist air carry
  theirs (`virtual_temperature`, `air_potential_temperature`,
  `air_equivalent_potential_temperature`, `air_density`), as do the mole
  fraction of water vapour, sea water salinity and the surface altitude
  (`mole_fraction_of_water_vapor_in_air`, `sea_water_salinity`,
  `surface_altitude`). `Altitude` also carries the close name
  `height_above_mean_sea_level`, mean sea level being what the geoid
  approximates.
- The end of WMO-No. 8, Annex 4.B: the frost point (4.B.7), with the
  enhancement factor as an input or from 4.B.5, and the Assmann
  psychrometer with a wet or an ice bulb (4.B.8, 4.B.9), with its
  condition. The relative humidity with respect to ice from the frost
  point, which the guide gives over water only (4.B.11), is derived by
  nomogram from 4.B.4. The QUDT kinds Temperature and WetBulbTemperature
  (CF `wet_bulb_temperature`), and the local kinds FrostPointTemperature
  and IceBulbTemperature, siblings of the dew point and of the wet bulb
  rather than specializations: a frost point never feeds a dew point
  input. A frost point, a wet- or an ice-bulb temperature may be the point
  at which a called formulation is evaluated, as a dew point may. A
  formulation calling others may state its conditions.
- The trade term "relative humidity" and its three meanings: the ratio of
  mole fractions (CCT, WMO-No. 8 4.A.15), the ratio of the partial
  pressure to the saturation vapour pressure of pure water (IUPAC,
  textbooks), both of kind `RelativeHumidity`, and the ratio of the mixing
  ratio to its saturation value, of the QUDT kind
  `RelativeMassRatioOfVapour` (ISO 80000), which TEOS-10 calls the WMO
  definition (3.40.2) and which WMO-No. 8 (2024) does not use. That ratio
  is a formulation of its own, distinct from the WMO relative humidity in
  mixing ratios (4.A.16).
- The general psychrometric formulae of WMO-No. 8 (4.1, 4.2), for a
  given psychrometer coefficient and the saturation vapour pressure at the
  bulb temperature; and the air temperature from the thermodynamic
  wet-bulb and ice-bulb temperatures, for ideal gases with constant
  specific heats (4.A.19, 4.A.21, whose printed c_p is read as c_pa). The
  QUDT kinds InverseTemperature and SpecificHeatCapacityAtConstantPressure,
  the unit K⁻¹, and the local kind PsychrometerCoefficient.
- The saturation vapour pressure of Ambaum (2020), the Clausius-Clapeyron
  equation integrated with a latent heat linear in temperature: over water
  (equation 13, with the latent heat of equation 15), over ice (equation
  17), and its constant latent heat approximation (equation 16). Ambaum
  prints no latent heat of sublimation at the triple point: it is his
  L_0 + L_m0, borne out by the IAPWS sublimation curve to 0.1 % from -40
  to 0 degC. The reference moves to `core`, shared by two families.
- Two implementations as formulations, each cross-checked against it:
  - MetPy 1.7.1: its saturation vapour pressure over water, the form of
    Ambaum (2020) equation 13 with MetPy's constants rather than those
    Ambaum recommends, and its psychrometric vapour pressure, with the
    constants of MetPy; cross-checked with its doctests;
  - ASHRAE (2017), through PsychroLib: the mixing ratio from a wet bulb
    above freezing (equation 33) and below, covered with ice (equation
    35); cross-checked with PsychroLib. Equation 33 is WMO-No. 8 4.A.19
    solved for the mixing ratio.

  The units kJ/kg and kJ/(kg·K), which specific energies now take too.
- The saturation vapour pressures of the ECMWF IFS over water and over
  ice (CY49R1, Part IV, equations 12.9 and 12.10), cross-checked with
  earthkit-meteo 1.2.1, and the Magnus form of Bechtold (2015) over ice
  (equation 54). Computed by nomogram and proven: the IFS formula over
  water is Buck (1981) in kelvins, 0 degC written 273.16 K, and the Magnus
  forms of Bechtold round its e_0 (6.112 hPa rather than 611.21 Pa).
- `plot_deviations` and `plot_values` take properties of the axes as
  keyword arguments (`ylim=(-1, 1)`, `title`...), set once the curves are
  drawn; limits given to `plot_deviations` make the curves beyond them off
  scale, each legend entry saying how far it goes. The example of the
  README zooms in on 0 to 60 degC and 1 %.
- The display options `axis_detail` and `legend_detail` set,
  independently, how much the axes and the legend of a plot say:
  `"short"` gives the symbol and unit on an axis, and the first citation
  of each formulation in the legend (`Bechtold (2015), eq. 54`), in two
  columns beyond ten curves; `"standard"` (default) the names and
  labels; `"full"` adds a second line: the scale of an axis, the full
  label of the reference, the first citation of each formulation.
- Option sets for figures: the display option `off_scale_notes` says
  whether the legend entry of a curve off scale tells how far it goes,
  and the preset `DisplayOptions.DOCUMENTATION` (full axes, short legend
  entries, no off-scale notes) gives the figures of nomogram's
  documentation, the README's included. `plot_deviations` and
  `plot_values` take a set for one call (`options=`), as `render` does.
  An x range given to `plot_deviations` (`xlim`) narrows what its y axis
  holds to the points shown.

### Changed

- CF standard names are links like Wikidata items: each carries its SKOS
  relation and the date it was checked, as an `ExternalMatch` in the
  `matches` of a kind or a scale, whose target is the name in the NERC
  Vocabulary Server (`nomogram.semantics.CF_NAMESPACE`).
  `cf_standard_names` still gives the names alone, and `QuantityKind` and
  `ConventionalScale` are built with their links. The catalog writes them
  as tables (`{ name, relation, verified }`); a bare name, as format 2
  writes it, is an exact match. `air_temperature` and `air_pressure` are
  narrow matches of the temperatures and of the pressure (air only),
  `height_above_mean_sea_level` a close match of the altitude, the CF
  salinity names close matches of the salinity scales.
- `plot_deviations` draws off scale a curve whose largest deviation
  exceeds those of all the others by more than three times, so that it
  no longer flattens them: the curve leaves the axis, and its legend
  entry says how far it goes. `off_scale=False` holds every curve. Its
  y axis names the reference by its source (`IAPWS (1992)`) rather than
  by its full label.
- `plot_values` plots on a logarithmic scale values that are all
  positive and span more than two decades; `yscale` chooses.

- A relation between formulations working in different units is verified
  on the expressions brought into the units of the subject by an exact
  factor (a result in Pa against one in hPa, an input in hPa fed by one in
  Pa), instead of being refused when the catalog is loaded. A conversion
  with an offset (degC fed by K) is still stated in `given`: its origin,
  273.15 or 273.16 K, is the source's choice. A proportionality names a
  coefficient of the object in the output unit of the subject.

- A reciprocal unit is written with a negative exponent, as the SI
  Brochure writes it (K⁻¹, K⁻², hPa⁻¹), instead of 1/K.
- A conventional scale applies to the specializations of the kinds it
  lists, never to a difference (`ConventionalScale.applies_to`); the
  temperature scales list `Temperature`, so they apply to every
  temperature point, the frost point included.
- The README opens with the logo and says what nomogram is: formulas as
  data, not as code, each one meaningful, checked and ready to use. Its
  examples use `import nomogram as nomo`.
- `SaturationVapourPressureOverWater` and `SaturationVapourPressureOverIce`
  specialize `SaturationVapourPressure`, itself a vapour pressure: they
  still feed any vapour pressure input, and a search of the new kind with
  its specializations finds every saturation pressure of pure water, over
  water or over ice (those in moist air and over sea water are found
  through `VapourPressure`).
- Practical Salinity is a number, as CF (canonical unit 1) and TEOS-10
  write it: the scale `pss78` and the salinity inputs of COARE 3.6, Weiss
  and Price (1980) and Dickson et al. (2007) are unitless instead of per
  mille (S_P = 35). With the default evaluation nothing changes: the
  Reference Salinity given, in g/kg, per mille or as a fraction, is
  converted. Knudsen and Cox salinities, mass ratios, stay in per mille.
  A value taken as given (`scale="ignore"`) is written as its scale writes
  it, or `ScaleConversionError` is raised: S_P without a unit (in per
  mille or g/kg it would be read a thousand times smaller), a Knudsen or
  Cox salinity with its unit (a bare number would be read as a fraction).
  A comparison taken as given that mixes both kinds of scale therefore
  fails instead of misreading one.
- The data notice credits QUDT in the form its licensing guide suggests.

### Fixed

- Documentation and search:
  - `search(provenance=...)` takes a third value, `uncited`, for the
    formulations nomogram writes without a source (a usual approximation
    or a definition), which neither `cited` nor `derived` reached;
  - the note of a constant is searched;
  - the examples of `Catalog.search` give what they show again, and a
    test runs them;
  - the documentation follows the code on conditions (not on
    compositions nor branches), on relations (`proportional`, a citation
    only required for approximations), on searching by a CF name
    (`input=` for the formulations taking the kind), on the inverses
    tested, and in `docs/rosetta.md` on the saturation vapour pressure
    and the temperature points taking units with and without an offset.
- Catalog, checked against its sources:
  - the relative humidity with respect to ice specialized the relative
    humidity, which QUDT defines with respect to water: it fed the inputs
    paired with the saturation over water (+21 % on e at -20 degC). It is
    now their sibling under the QUDT kind `RelativePartialPressure`
    (p/p_sat over either phase), added to the bundled subset;
  - the readings of a psychrometer, which WMO-No. 8 says are not the
    thermodynamic wet-bulb and ice-bulb temperatures, have kinds of their
    own, `PsychrometerWetBulbTemperature` and
    `PsychrometerIceBulbTemperature` (4.B.8, 4.B.9, 4.1, 4.2 and MetPy);
    `WetBulbTemperature` and `IceBulbTemperature` are the thermodynamic
    ones (4.A.19, 4.A.21, ASHRAE);
  - the effect of the enhancement factor is quoted around 1000 hPa, where
    4.B.5 holds, not at 300 hPa;
  - the unit K of B in the IFS saturation formulas is printed by the IFS
    (a4, section 7.2.1): stated, not added; the unit of Bechtold's 0.608,
    printed bare, is inferred, not stated;
  - the temperatures of Ambaum (2020) are on ITS-90 from the article
    itself (p. 4255), not from its date;
  - page ranges and wordings of notes (WMO-No. 8, Bechtold, the
    triple-point pressure of IAPWS R14-08, saturation over water with
    dissolved air);
  - a formulation built from others holds under the assumptions of its
    parts and branches, which its legend lists and `search(assumption=)`
    finds; the source an assumption refers to is linked and found by
    `search(source=)`;
  - `docs/rosetta.md` lists the meanings of "relative humidity" and of
    "wet-bulb temperature".
- Robustness of the loader and of the expression parser:
  - a short expression such as `9 ** 9 ** 9` made the parser compute a
    number of hundreds of millions of digits: a power of two numbers
    beyond 1000 digits is refused; deep nesting and an infinite literal
    (`1e309`) are refused with an `ExpressionError`;
  - `FUNCTIONS` and `CONSTANTS` of `nomogram.expression` are read-only;
  - a branch condition containing `), (` added a piece no branch gives:
    one condition is expected;
  - a local kind may specialize a kind of the catalog written after it,
    in another family; a cycle of specializations is refused;
  - a CF standard name of a local kind must have a canonical unit of the
    kind's dimension;
  - a constant written as decimal text beyond the float range is
    refused; an expression that calls others may start with a space;
  - the indicator "formulations with a validity domain" counts domains
    reached through parts and branches at any depth (26 of 120, not 22);
  - a unit outside the catalog is written as a product with negative
    exponents (g·K·hPa⁻¹·m⁻³, never a chain of solidi), an exponent that
    is not whole after a caret (‰^1.5).
- Figures:
  - a short legend entry or the deviation axis named a later source when
    the first is personal: the formulation keeps its label; a body keeps
    its whole name (IOC, SCOR and IAPSO, not IOC);
  - the figures `plot_values` and `plot_deviations` create take the
    tight layout, so labels of two lines stay on them;
  - a legend takes two columns only when all its short entries are short
    (none kept on a collision, none off scale);
  - on axes given through `ax`, the off-scale limits and the automatic
    logarithmic scale are left to the caller, who may have drawn there;
  - a curve equal to the reference to rounding no longer sends another
    off scale;
  - a dew point plotted in kelvins is T_d, not t_d;
  - a figure saved with `bbox_inches="tight"` keeps the whole signature;
  - a deviation plot without a curve draws no empty legend.
- Scales and units:
  - an input in per mille on PSS-78, which became a scale of numbers in
    this version, loaded and was read 1000 times too large: a scale of
    numbers now takes inputs without unit (a personal catalog written
    for 0.3 with `unit = "PERMILLE"` on `pss78` writes `UNITLESS`);
  - the relative deviation of values in °C (the WMO dew and frost
    points) depended on the Celsius origin: it is computed in kelvins;
  - a temperature difference no longer feeds a temperature point, though
    QUDT makes it a temperature, and no longer inherits a conventional
    scale;
  - a formulation called with its result on another scale than the
    reference (IPTS-68) makes the caller state that scale, so that the
    result is converted back, instead of returning it unconverted;
  - a bound of a piecewise definition in another unit than its input (Pa
    for hPa, K for °C) is refused, since conditions compare numbers;
    arithmetic on Celsius temperatures in a quantity equation is refused
    with a catalog error;
  - a scale declared on the output of an entry defined by branches must
    be the one its branches give, instead of being dropped;
  - scales follow specializations when a derived scale is checked
    against its reference, and a kind has one reference scale,
    specializations included;
  - `plot_values` never puts temperatures in °C on a logarithmic scale.
- Verification of proportionalities (the method moves to version 3,
  and every recorded verdict is recomputed; the verdicts of the bundled
  catalog keep their status):
  - the rounding of a coefficient is half a unit of its last significant
    digit in any notation: a coefficient below 10⁻⁴ hid 0.5, so that
    formulations far from proportional were held;
  - a ratio is held only when moving one coefficient within its rounding
    takes its variation away, not as soon as that coefficient could move
    the ratio as much; the same holds for equality to the printed
    precision;
  - points where a side is negative are compared by their ratio, instead
    of being dropped, or of failing when all were; a ratio that changes
    sign is refuted, the share of the samples compared is given, and a
    proportionality between outputs in °C is refused;
  - a factor is the ratio of two coefficients only within their printed
    rounding, never of two equal ones; a sampled factor is the median
    of a ratio that varies, not a constant deviation;
  - a shift or a factor of an input is put down to a conventional scale
    only within what the catalog's scales give over the bounds (a shift
    of 0.7 °C was);
  - the signature of a formulation includes the units of its
    coefficients and constants, and the fingerprint of a verdict the
    keys of the formulations, the names of their coefficients and the
    scales applying to the inputs, so that no recorded verdict outlives
    what it was computed for;
  - proofs read the decimal numbers of expressions and of `given` as
    exact rationals (`parse_expression(..., exact=True)`, new): with
    SymPy 1.13, the lowest version supported, 273.15 written in a
    formula and in `given = { t = "T - 273.15" }` did not cancel, and an
    equivalence stayed unproven.
- Ten references had no DOI although they have one: Alduchov and
  Eskridge (1996), Bolton (1980), Buck (1981), Lewis and Perkin (1981),
  Marti and Mauersberger (1993), Murphy and Koop (2005), Murray (1967),
  Wagner and Pruß (1993), Wagner et al. (2011), and the IFS
  documentation CY49R1, Part IV (`10.21957/c731ee1102`, ECMWF). Each was
  checked against Crossref or DataCite and resolved at doi.org.
- The closed-form inverse of a quantity equation in kelvins, asked in
  degC (`dew_point`), subtracted a unitless 273.15 from a result in
  kelvins, which gave wrong values. A quantity equation now keeps the
  unit of the solved variable, which pint converts.
- Murray (1967), over water and over ice, is Tetens (1930) rewritten in
  kelvins, with 0 degC written 273.16 K: its T_0 was described as the
  triple point. Likewise, the 273.16 K of Goff and Gratch over ice is
  their 0 degC, not the triple point.
- `Catalog.uses` and `used_by` failed with an obscure error when given a
  formulation. They now take a formulation of the catalog as well as its
  reference `formulations.<key>` or a search entry, and refuse any other
  object with a clear message.
- A product of units written by pint takes the middle dot of the
  catalog symbols (`Pa·s`, as in `J/(kg·K)`), whatever its version:
  pint writes a dot operator from 0.25 and a middle dot before.
- The closed-form inverse of a formulation in degC, solved in K, writes
  T = t + T0 with T0 = 273.15 K. It wrote t - T0 with T0 = -273.15 K:
  the values were right, the expression misleading.
- The report of `check` took the domains of inputs on a conventional
  scale, stated on that scale, as values of the reference scale on which
  it evaluates. They are now converted to the reference scale first,
  leaving out the values that do not convert: Weiss and Price (1980),
  stated valid up to 313 K on IPTS-48, which converts up to 30 degC only,
  are compared with Dickson et al. (2007) on the whole common domain
  instead of three quarters of it. `ConventionalScale.interval_to_reference`
  carries an interval of a scale to its reference scale.
- `epsilon_ecmwf_ifs` is the value the IFS documentation prints, 0.621981
  (CY49R1, Part IV, section 7.5.2), instead of the ratio R_d / R_v
  computed by nomogram (0.6219808); it carries that ratio as its
  definition.
- The 0.6 % (k = 2) uncertainty of the WMO Magnus form over water was
  attributed to the WMO guide, which states none (WMO-No. 8, 2024,
  Annex 4.B). It is now cited from the WMO ET-QTC training unit that
  states it, beside the guide's own wording. The Magnus form over ice
  cites the guide (4.B.3) and gains its stated domain, -65 to 0 degC.
- `docs/rosetta.md` and two docstrings presented QUDT's `isDeltaQuantity`,
  set on no quantity kind, as a gap. By design it belongs to the quantity
  in its context (`qudt:Quantity`), the unit staying the same.
- A search by the CF name `air_temperature` missed the formulations taking
  a Celsius temperature (Magnus, Tetens, Buck...). CF names a temperature
  by its medium and allows `degC`, so the name is now linked to
  `CelsiusTemperature` too.
- A DOI searched whole found nothing, since it was split at its slashes
  and brackets (`10.1016/0304-4203(80)90024-9`). DOIs are now also kept
  whole, bare or as their `https://doi.org/` address. A word written
  exactly as a search term matches it even when the term holds wildcard
  signs (`[0]` in an address).

## [0.3.0] - 2026-10-21

### Added

- Conventional scales converted by an expression of `x` (`conversion`),
  possibly through another scale (`base`), within `bounds`; scales
  nomogram cannot convert (`convertible = false`, raising
  `ScaleConversionError` unless values are taken as given); CF standard
  names and a note on scales, searchable. A citation may state the scale
  of the output. Compositions check the scales of their pieces; an
  inverse takes its input on the scale of the source's output. A value
  beyond the bounds of a conversion follows `outside=` like a value
  outside a domain (NaN, `OutOfDomainError` with `"raise"`, a warning
  with `"warn"`); `evaluate` refuses an unknown `scale`, `outside` or
  `basis`.
- Guide `docs/sea-water.md`: salinity on conventional scales, the
  vapour pressures of sea water against TEOS-10, and the 2 % at the sea
  surface (the equivalent cooling of Beljaars 1998, found again by
  inversion, and the radio refractivity at the surface).
- In `sea-water`, the vapour pressure of sea water of Dickson et al.
  (2007): the total molality of dissolved species and the osmotic
  coefficient of sea water (QUDT kinds `MolalityOfSolute` and
  `OsmoticCoefficient`, unit mol/kg), composed with IAPWS SR1-86, which
  gains Dickson et al. as a citation. Cross-check of Weiss and Price
  (1980) and Dickson et al. (2007) against pySeaFlux 2.2.1.
- In `sea-water`, the vapour pressure of sea water. Kinds
  `SaturationVapourPressureOverSeaWater`, `RelativeVapourPressureOfSeaWater`
  and `SaturationSpecificHumidityOverSeaWater`, with
  `SaturationSpecificHumidity` in `moist-air`. The relative vapour
  pressure after Witting (1908, through Sverdrup et al. 1942 and Robinson
  1954), Sverdrup et al. (1942, on the Knudsen scale), Robinson (1954),
  Raoult's law (Sharqawy et al. 2010, adopted by the ITTC with Absolute
  Salinity), Nayar et al. (2016) and COARE 3.6; the vapour pressures of
  Millero and Leung (1976) and of Weiss and Price (1980); the ITTC vapour
  pressure, composed with IAPWS SR1-86; the 2 % salinity effect on the
  surface humidity (IFS, Beljaars 1998, Fairall et al. 1996). The family
  now requires `moist-air`.
- Temperature scales of oceanography: IPTS-68 through the linear
  conversion of Saunders (1990), t68 = 1.00024 t90, and IPTS-48 through
  Fofonoff and Bryden (1975).
- Family `sea-water`: kinds `SeaWaterSalinity` and `Chlorinity`, the
  salinity scales (Reference Salinity, PSS-78, Cox, Knudsen, Absolute
  Salinity) with their conversions and CF names (added to the frozen CF
  subset), and the formulations of Knudsen and of JPOTS giving salinity
  from chlorinity. QUDT kind `MassFraction`, units per mille, mmHg and
  atm.
- `Comparison.scale`: how the formulations compared took their inputs;
  after `scale="ignore"`, plot labels mark no conventional scale.
- Axis labels in three styles, display option `axis_labels`: `"si"`
  (default), the quotient of the quantity by its unit with the
  conventional scale as a subscript of the symbol, as the SI Brochure
  writes them (`Celsius temperature t₉₀/°C`); `"explicit"`
  (`Celsius temperature - t [°C] {ITS-90}`); `"simple"`
  (`Celsius temperature t [°C]`). `nomogram.display.axis_label` and
  `reference_scale`; conventional scales gain a short name (`symbol`)
  and a `subscript`, searchable.
- Search (`Catalog.search`, `nomogram.search`): one index of every entry
  of the catalog (formulations, kinds, references, constants, notations,
  trade terms, scales, relations, cross-checks, families, units); terms
  are shell-style wildcards matched against words, without case or
  accents, identifiers split at CamelCase and underscores; symbols in a
  normal form (`\rho_{\mathrm{v}}`, `ρ_v`, `rhô_v` are `rho_v`); field
  filters `key`, `kind` (with its specializations), `output`, `input`,
  `variable`, `symbol` with `notation`, `source` with `equation`,
  `family`, `keyword`; a symbol is found as its notation writes it,
  a unit or a scale by its symbol, the symbols of a citation by its
  reference (`notation="dickson2007"`). Results are `Selection`s, in
  catalog order, searched again or combined with `&`, `|` and `-`,
  displayed as tables in notebooks.
  `Catalog.uses` and `Catalog.used_by` follow the links between entries
  (`Catalog.links`, with the kinds and scales a composed formulation
  takes from its parts), in catalog order. Guide: `docs/search.md`.
- Family `radio` (ITU-R P.453-14, read on the PDF): refractive index
  from the refractivity (eq. 1), radio refractivity (eq. 2), its dry and
  wet terms (eq. 3, 4), the form with the total pressure (eq. 6) with the
  equivalence stated by P.453 and proven by SymPy, the approximate form
  (eq. 7) with its stated domain and criterion, the reference profile
  and the surface refractivity (eq. 11, 12), the modified refractivity
  (eq. 17), and the height above the surface h = z - z_s. Kinds
  `RadioRefractivity`, its dry and wet terms, `ModifiedRadioRefractivity`
  (interval scale), `SurfaceAltitude`.
- In `moist-air`: P.453 equations 8 (vapour pressure from the relative
  humidity in percent and the saturation vapour pressure in moist air)
  and 10 (from the water vapour density); kinds `DryAirPressure` and
  `SaturationVapourPressureInMoistAir`, parent of the saturation vapour
  pressures over water and over ice in moist air.
- Cross-checks against other implementations (catalog section
  `[cross_checks]`, `nomogram.model.CrossCheck` and `CheckCase`): values
  of formulations computed once with outside software, with its version
  and the date of the check; `nomogram.relations.replay` computes them
  again (the tests do it for every case), and
  `python -m nomogram.catalog verify` lists them. First one: ITU-R P.453
  against ITU-Rpy, 16 cases, all agreeing.
- An equivalence between formulations is refused when they do not work
  in the same units, since its proof compares the expressions as written.
  `docs/relation-verdicts.md` works through the equivalence of P.453
  equations 2 and 6.
- QUDT kind `Altitude` (CF `altitude`), on an interval scale with
  multiplicative units: the extraction script gains `offset_units` for
  scales whose zero is a reference surface rather than a unit.
- Composed formulations in the catalog (`composition = { outer, inner,
  bind }`): the inner expressions are substituted into the outer one,
  which gives an ordinary formulation (LaTeX, inversion, units of
  coefficients, signature) with its own citations. Inputs, coefficients
  and constants come from the parts and must agree; cycles and
  duplicates are refused. A composition is never more permissive than
  the chain of its parts: their domains apply to the values each part
  receives, intermediate values included, unless a source of the
  composed formulation states its own domain, which then replaces those
  stated for the parts (physical domains always apply); `check` points
  out a stated domain beyond those of the parts. `Formulation.parts`
  (`Part`) holds the parts; `Derivation` records the method
  `"composition"` and its `parts`; the legend of a single formula says
  what it is composed of.
- ITU-R P.453-14 equation 9 in the `moist-air` family: enhancement
  factors over water and over ice (`itu_r_p453_ef_water`,
  `itu_r_p453_ef_ice`), and the saturation vapour pressures in moist air
  (`itu_r_p453_es_water`, `itu_r_p453_es_ice`) composed from them and
  the Buck (1996) equations, with the domains P.453 states. Kinds
  `EnhancementFactor`, `SaturationVapourPressureOverWaterInMoistAir`,
  `SaturationVapourPressureOverIceInMoistAir`.
- Semantics for radio refractivity: QUDT kinds `RefractiveIndex`,
  `DimensionlessRatio` and `Height` (CF `height`), units `PPM`
  (displayed `ppm`, as ITU-R P.453 writes it), `M` and `KiloM`.
- A kind declared in a catalog may set `scale_type` (`ratio`,
  `interval`); it otherwise takes that of its parent.
- Registry of verdicts (`src/nomogram/data/catalog/verifications.json`,
  generated): each verdict on a relation is filed under a SHA-256
  fingerprint of everything it depends on (relation, signatures of its
  formulations, scales, budget, version of the method `VERIFIER`).
  `nomogram.relations.verdict` reads it when the fingerprint matches;
  `record` and `python -m nomogram.catalog verify --record` compute only
  what is missing and drop stale entries; a test recomputes every
  verdict and compares it with the registry.
- `docs/relation-verdicts.md`: examples of what SymPy proves, leaves
  unproven or refutes, and the registry of verdicts.
- Signatures of formulations (`nomogram.relations.signature`): equal
  for two writings of one formulation (inputs renamed canonically,
  coefficients as exact rationals); the catalog refuses a formulation
  identical to another, naming it so that a citation is added instead.
  `form` leaves coefficients aside (the Magnus forms share one).
- `python -m nomogram.catalog check FILE` (`check`, and
  `nomogram.relations.report`): for each formulation of a file, those of
  the same form and the maximum relative deviation observed against every
  formulation of the same kind on their common domain; numerically
  identical pairs are pointed out, pairs that cannot be compared (a scale
  without conversion, no finite point) are named. Observations, never
  relations.
- Relations between formulations (`nomogram.model.Relation`, catalog
  section `[relations]`): what a source states, equivalence (possibly
  given substitutions between inputs) or approximation (maximum relative
  deviation over a domain, with where it lies), with its citation and
  whether formulas are compared with scale conversion or as given.
  `nomogram.relations.verify` proves equivalences with SymPy (proven,
  refuted with a counterexample, or unproven), results compared in their
  output unit, and checks approximations on a grid refined around its
  best points (reproduced, held or exceeded, the share of the grid where
  both are finite stated), inputs matched by identifier then by kind; a
  claim that cannot be checked as it stands is unverified (an
  equivalence across scales under conversion, an approximation finite
  nowhere);
  `Catalog.relations`. `docs/relation-verdicts.md` says what each verdict
  guarantees: reliable with one to three inputs, an estimate beyond.
- The maximum relative errors of Alduchov and Eskridge (1996, Table III)
  for five Magnus forms against GG46 (triple-point form) and SO90, and
  between GG46 and SO90: ten of twelve reproduced to the third decimal
  with the formulas compared as given; Sonntag's Magnus coefficients
  (SA90) give 0.610 % and 0.315 % where the table gives 0.597 % and
  0.328 %.
- Catalog families (`nomogram.catalog.Family`): each file declares a
  `[catalog]` header (name, format, requires, keywords, `matches`);
  `catalog("water-vapour")` loads one family with those it requires,
  `catalog()` still loads everything; `Catalog.families`;
  `Formulation.family` (from the file) and `Formulation.keywords`.
  Checked when loading: requires known and without cycle, entries
  referring only to their family and its requires, every required family
  used. `python -m nomogram.catalog describe FILE` prints the header a
  file needs. Personal catalogs: `catalog(extra=[path])`, keys prefixed
  with the family name; `load_catalog` accepts paths.
- Citations (`nomogram.model.Citation`): a formulation is written once,
  and each source that gives it is a citation recording what that source
  states (equation number, notation, units of coefficients, validity
  domains, accuracy, temperature scales). `Formulation.citations`;
  `Formulation.references` and `Formulation.domains` are derived from
  them. A citation's notation is the source's own symbols or a
  convention of the catalog. `CoefficientUnit.citation` names the source
  of a stated unit.
- `nomogram.dimensions.infer_units` (and `Formulation.coefficient_units`):
  the unit of each coefficient, declared or inferred by dimensional
  analysis of the expression tree (B of the Magnus form in °C, C in hPa,
  a2 of Sonntag's formulation in 1/K). Local propagation runs first and
  records the part of the expression each unit follows from; linear
  algebra settles the rest. Formulations with fixed units are read as
  numerical value equations where needed (T/K in ln(T)).
- The catalog checks at load that every coefficient has a unit, declared
  or inferred, and that declared units agree with the expression; a
  conflict names the part of the expression where it appears.
- Declared units of coefficients say where they come from
  (`unit_basis`: `"stated"` by the source, or `"added"` when the entry
  was written, with a note); `CoefficientUnit.origin` is `"stated"`,
  `"added"` or `"inferred"`, and the legend of a single formulation reads
  "from the source", "added by nomogram" or "inferred by nomogram". The
  catalog guide states the rule for contributors.
- The Markdown legend of a single formulation gives the unit of every
  coefficient and its origin (from the source, added or inferred by
  nomogram), and the units the
  coefficients of a formulation with fixed units hold for; tables and
  plot labels do not show origins. Renderings and tables have a short
  `repr`.
- `nomogram.display`: `render` displays a formulation as LaTeX, as a
  matplotlib label and as Markdown with the meaning and unit of each
  symbol; `table` puts several formulations side by side (equation,
  validity domains, references); `symbol` labels a variable for a plot.
  Renderings and tables display themselves in Jupyter notebooks
  (`_repr_markdown_`, and `_repr_latex_` for a formulation), without
  importing IPython. Guide: `docs/display.md`.
- Display options (`DisplayOptions`): multiplication sign, decimal
  separator, upright symbols, coefficients as values; set for one call,
  as a reusable set, or for a block (`display_options`, a context
  variable as `numpy.printoptions`).
- `nomogram.expression.LATEX_COMMANDS`: the LaTeX commands nomogram
  emits, common to MathJax, KaTeX and matplotlib's mathtext; every
  formula of the catalog is checked against it, and notation symbols
  outside it are refused when the catalog is loaded.

### Changed

- Compositions: a part reached twice, directly and inside another part,
  is one part, its coefficients counted once; the units of coefficients
  are inferred with each inner part keeping the unit of its output.
- The symbol of the unit one is 1, as in the SI Brochure, rather than
  QUDT's `一` (a deliberate QUDT choice, qudt/qudt-public-repo#712);
  displays still leave it unwritten. Unit symbols follow the SI Brochure,
  departures from QUDT being declared in the extraction script.
- Plot axes and `display.symbol` labels follow `axis_labels` (SI form
  by default, instead of a unit in brackets). A temperature axis names
  the temperature its values are: in °C a Celsius temperature t, in K or
  °R a thermodynamic temperature T, in °F a temperature (it said
  "Thermodynamic Temperature [°C]"). The y axis of `plot_values` gains
  the name of the output kind, the x axis a symbol (in the notation
  given); names are in sentence case, units take the catalog's symbols.
  The deviation axis reads "Relative deviation from ... δ/%".
- `Derivation.solved_for` is optional (`None` for a composition), and
  `Derivation` gains `parts`.
- The bundled catalog is split into families: `core` (conventional
  scales, notations), `water-vapour` (saturation vapour pressure),
  `moist-air` (humidity quantities) and the aggregate `humidity`; no
  value changes.
- Conventional reference scales (VIM 1.29): `TemperatureScale` becomes
  `ConventionalScale`, for any quantity kinds, with one reference scale
  per kind (ITS-90 for temperatures) and a conversion table to it
  (`from_reference`, `to_reference` replace `from_its90`, `to_its90`).
  `Variable.scale` replaces `Variable.temperature_scale` and
  `Catalog.scales` replaces `Catalog.temperature_scales`. Catalog format:
  `[scales.<key>]` with `kinds`, and for a derived scale
  `reference_scale`, `unit` and `differences`; inputs take `scale`
  instead of `temperature_scale`. No value changes.
- Catalog format: `[[formulations.<key>.citations]]` replaces
  `references` and `accuracy`; domains, units of coefficients and
  temperature scales stated by a source move into its citation; the
  formulation keeps physical domains (without `basis`), units added by
  nomogram and scales nomogram infers. `Formulation` takes
  `physical_domains` and `citations` instead of `domains`, `accuracy`
  and `references`. Domains stated by different sources combine by union
  by default (inside if one source says so); within a citation they
  apply together, as do physical domains. The catalog was converted
  without changing any value; the range of the Goff-Gratch equation,
  attributed to Gibbins (1990) without citing it, now comes with that
  citation.
- Catalog: the declared units of coefficients that the expression
  determines were removed (Murray, Goff 1957, Marti and Mauersberger,
  and the reference temperatures of Goff-Gratch), since Vömel, the
  source read, gives these coefficients as bare numbers; they are now
  inferred. The units stated by the IAPWS releases are kept as stated,
  and the two reference pressures of Goff-Gratch, read inside a
  logarithm, as added.
- Default typography of `Formulation.latex()`: every product shows ×
  (RH can no longer be read as R × H), a power of ten always with ×
  whatever the multiplication sign chosen, and descriptive subscripts are
  upright, as in ISO 80000-2 (`e_{\mathrm{s}}` instead of `e_{s}`).
  `DisplayOptions.SYMPY` gives the former rendering.

### Fixed

- Notes of the catalog checked again against their sources: the
  Goff-Gratch equation over water is not the form Alduchov and Eskridge
  (1996) print (their GG45, with the opposite sign in the last exponent,
  which they report more than 5 % from GG46): the disagreement is
  recorded; Buck's (1981) formulas over ice come from Vömel only.

## [0.2.0] - 2026-10-14

### Added

- Saturation vapour pressure over ice (new quantity kind
  `SaturationVapourPressureOverIce`): the IAPWS sublimation equation
  R14-08(2011) as reference, read in the release (range 50 to 273.16 K,
  ITS-90; reproduces its Table 3), and the formulations quoted by Vömel:
  Goff-Gratch, Hyland and Wexler (ITS-90, inferred from numbers), WMO
  Guide Magnus form, Murray, Buck (1981 and 1996), Marti and
  Mauersberger, Murphy and Koop, Sonntag. Their deviations from IAPWS
  are tested, and so is the frost point obtained with `invert`.
- Humidity mixing ratio r = epsilon e / (p - e) and specific humidity
  q = r / (1 + r) (ASHRAE 2017, through PsychroLib), with the constant
  epsilon = 0.621945 and its source (ASHRAE); the values of the ECMWF
  IFS (0.6219808, R_d/R_v) and of MetPy (0.6219569, M_w/M_d) are recorded
  too, each read in its source; composed with any saturation vapour
  pressure formulation they give r and q at saturation, or from (T, RH,
  p). Checked against PsychroLib and against ASHRAE's Table 2 (the ideal
  gas formula stays 0.4 to 0.6 % below it).
- `compose` lets a result feed an input of a more general kind
  (`feeds`): a saturation vapour pressure is a vapour pressure, never the
  reverse.
- `docs/approach.md`, "How nomogram earns trust": sources read and their
  status, checks against published values, comparison with a reference,
  units and temperature scales, objective validity domains, derived
  formulations checked both ways (f^-1(f(t)) = t and f(f^-1(e)) = e), and
  the limits of the tests; linked from both READMEs.
- `nomogram.inversion`: `invert` turns a formulation of one input around;
  SymPy finds the closed form when there is one (after taking
  logarithms: the Magnus form gives the classical dew point formula
  t_d = B ln(e/C) / (A - ln(e/C)), Buck's quadratic forms get their
  right branch picked automatically), otherwise the inverse is solved by
  vectorised bisection. The derived formulation records its origin
  (`Derivation`), carries the validity domains through the function and
  returns temperatures on ITS-90. `dew_point` inverts any saturation
  vapour pressure formulation; with `vapour_pressure_from_relative_humidity`
  (e = RH e_s, new catalog entry) it composes into t_d = f(T, RH).
- Quantity kinds `DewPointTemperature` (interval scale, degC; CF
  `dew_point_temperature`), never matched with the air temperature, and
  `Pressure` (CF `air_pressure`), extracted from QUDT 3.5.2.
- Zenodo DOI (all versions: 10.5281/zenodo.23373134): badge in the README,
  `doi` in `CITATION.cff`.

## [0.1.1] - 2026-10-14

### Fixed

- The dimensional check of quantity equations no longer divides by zero
  when inputs cancel out (p - e): probe values are distinct.
- Archive metadata for Zenodo (`.zenodo.json`): the creator is declared by
  name (the alias), which Zenodo requires; the 0.1.0 release could not be
  archived for lack of it.

## [0.1.0] - 2026-10-14

First release.

### Added

- Core dependencies: sympy, numpy and pint (at least 0.24.4); matplotlib
  in the optional `viz` extra. Works on an offline workstation: no
  online engine at run time.
- License expression `BSD-3-Clause AND CC-BY-4.0 AND CC0-1.0`: the
  package ships QUDT data (CC BY 4.0, attribution in
  `src/nomogram/data/NOTICE.md`) and CF data (CC0 1.0).
- Package skeleton, pure Python, `requires-python >= 3.12`, typed
  (`py.typed`).
- BSD-3-Clause license, declared through SPDX (PEP 639 metadata and
  per-file headers).
- Local checks with pre-commit: formatting and lint (ruff), secrets
  (gitleaks), anonymity, Conventional Commits, strict typing (mypy) and
  tests on push.
- Continuous integration: quality checks, complete blocking test matrix
  (Ubuntu and Windows × Python 3.12 and 3.13), commit signature check
  on pull requests; Dependabot for actions and dependencies.
- Contributor documentation: `AGENTS.md`, contributing guide (English
  and French), security policy, code of conduct, issue and pull request
  templates, citation file.
- Tooling aligned with the Scientific Python development guide:
  spelling check (codespell) and workflow security audit (zizmor) as
  hooks, extra ruff rule families, strict pytest configuration with
  warnings as errors, extra mypy checks, grouped Dependabot updates
  with a 7-day cooldown, manual CI trigger, documented `sp-repo-review`
  exceptions.
- Branch coverage measured with coverage.py, with an 80 % floor
  enforced in every cell of the CI test matrix.
- Anonymity hook: tool-level names, not tied to the project
  (`ANONYMITY_DENY_PATTERNS`, `~/.config/anonymity/deny-patterns.txt`,
  `$XDG_CONFIG_HOME` honored), so that one personal list serves every
  repository; several patterns files allowed (`os.pathsep`), each
  required to exist; guided setup (`--init` creates a commented starter
  patterns file); the patterns file protects itself (refused inside
  the repository, found from any subdirectory, marker line rejected in
  any committed file, even in CI); non-printable characters
  neutralized in displayed names and paths; beginner-friendly
  documentation of its purpose, usage and limits.
- Anonymity hook: project-specific patterns files declared for one
  clone only in `.git/anonymity-deny-patterns` (never committed), with
  the same checks as the other lists.
- `_priv/` folder ignored at the repository root, for each
  contributor's personal material.
- Coverage reports uploaded to Codecov from every CI matrix cell
  (OIDC, no stored token; one flag per OS and Python version),
  informational only; Codecov badge in both README files.
- Release workflow: triggered by a published GitHub release (PyPI,
  after approval of a protected environment) or manually (rehearsal on
  TestPyPI with a unique development version); single build, metadata
  check, SLSA build provenance and CycloneDX SBOM attestations, Trusted
  Publishing with PEP 740 attestations, no stored token.
- `nomogram.units`: nomogram's own pint registry (`ureg`, `Q_`),
  `convert` (also accepts quantities from other pint registries, such as
  MetPy's), `is_offset_unit`, `ScaleType` (ratio or interval scale).
- `nomogram.expression`: formulas written once in restricted Python
  syntax, parsed safely (whitelist, no `eval`) into SymPy expressions;
  LaTeX per notation (`to_latex`, with `\exp` written explicitly since
  `e` denotes the vapour pressure); cached numeric functions vectorised
  with numpy (`compile_numeric`).
- `nomogram.__version__`, read from the package metadata.
- Vocabulary reference (`docs/rosetta.md`): nomogram's concepts mapped
  to QUDT, the SI and VIM, pint, SymPy, CF standard names and OM, with
  ambiguous trade terms (absolute and specific humidity) and the
  inconsistencies found in QUDT 3.5.2.
- `nomogram.semantics`: quantity kinds, unit definitions and CF standard
  names from bundled subsets of QUDT 3.5.2 and the CF standard name
  table 95 (`semantic_catalog`), with scale type and point/difference
  typing of each kind, applicable units checked against pint, and
  links to Wikidata as `ExternalMatch` (SKOS relation, date of last
  verification).
- `scripts/extract_semantics.py`: development tool regenerating the
  bundled subsets (rdflib, development dependency only).
- `nomogram.model`: formulations with their variables (quantity kind and
  unit), empirical coefficients, physical constants, objective validity
  domains (physical or stated by the source, with criterion and
  reference), references with a verification status, notations and
  ambiguous trade terms. `Formulation.evaluate` converts pint inputs to
  the unit and scale of the formula (coefficients are never converted),
  is vectorised, and returns NaN outside the validity domains by default
  (or warns, raises, or ignores them on request).
- `nomogram.catalog`: hand-written TOML catalog, validated when loaded
  (declared and used identifiers, units applicable to kinds, references,
  dimensional homogeneity of quantity equations, unknown keys refused);
  kinds defined by nomogram, such as the saturation vapour pressure over
  water; first entries: Sonntag (1990) and the mass concentration of
  water vapour from the ideal gas law.
- Saturation vapour pressure over water: IAPWS SR1-86(1992) as the
  reference, Sonntag (1990), the Magnus forms of Sonntag (1990), Alduchov
  and Eskridge (1996, AEKR) and Buck (1981), the Buck (1981) equation,
  Tetens (1930) and Hyland and Wexler (1983); each with its references
  and verification status, stated domains and published accuracy.
- `nomogram.comparison`: `compare` (values and relative deviations from a
  reference formulation, vectorised) and `compose` (feeding formulations
  into another, for HA = f(T, RH)); Celsius and thermodynamic
  temperatures match the same input, a temperature difference never
  does.
- Further saturation vapour pressure formulations, as quoted by Vömel's
  review of saturation vapour pressure formulations: Bolton (1980),
  Murray (1967), Buck (1996), the Goff-Gratch equation (Smithsonian
  Tables form, steam point 373.16 K, range -50 to 102 degC) and the
  Goff (1957) triple point form. Conflicting attributions between
  secondary sources are recorded (Sonntag 1990 or 1994; Goff 1957 or
  GG46).
- Temperature scales: each temperature input of a formulation records
  the scale it was fitted on (ITS-90 or IPTS-68) and how it is known:
  stated by the source, inferred from the publication date only (weak:
  new scales took years to be applied), or inferred from numerical
  evidence. `evaluate`,
  `compare` and `compose` take ITS-90 inputs and convert them to that
  scale by default (`scale="convert"`; `"ignore"` to disable), from the
  table of t90 - t68 of the ITS-90 text. Hyland and Wexler's
  coefficients, as given by ASHRAE (2017), behave as ITS-90: scale ITS-90
  inferred from numbers.
- `nomogram.plot` (extra `viz`, matplotlib, imported lazily):
  `plot_deviations` (relative deviation from the reference, in %) and
  `plot_values` (y-axis symbol in a chosen notation); values outside
  validity domains show as gaps. Every formulation of the catalog, in
  every notation, is checked to render in matplotlib's mathtext.
- Ways to contribute (contributing guide, en and fr): reference to
  integrate, information or problem about a catalog entry, formula
  proposal, code; new issue templates for the first two, catalog guide
  `docs/catalog.md` (writing a catalog entry).
- README example: every saturation vapour pressure formulation against
  IAPWS, with its script (`docs/examples/`), run by the tests.
- `Comparison` keeps the formulations compared (labels, output variable).
- Expressions accept `log10`, written `\log_{10}` in LaTeX.
- README: usage example.

[Unreleased]: https://github.com/miki4iaml/nomogram/compare/v0.12.0...develop
[0.12.0]: https://github.com/miki4iaml/nomogram/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/miki4iaml/nomogram/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/miki4iaml/nomogram/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/miki4iaml/nomogram/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/miki4iaml/nomogram/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/miki4iaml/nomogram/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/miki4iaml/nomogram/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/miki4iaml/nomogram/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/miki4iaml/nomogram/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/miki4iaml/nomogram/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/miki4iaml/nomogram/compare/v0.1.1...v0.2.0
[0.1.1]: https://github.com/miki4iaml/nomogram/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/miki4iaml/nomogram/releases/tag/v0.1.0
