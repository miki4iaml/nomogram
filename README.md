<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner-dark.svg">
    <img alt="nomogram" src="docs/images/banner-light.svg" width="480">
  </picture>
</p>

**English** | [Français](README.fr.md)

[![CI](https://github.com/miki4iaml/nomogram/actions/workflows/ci.yml/badge.svg?branch=develop)](https://github.com/miki4iaml/nomogram/actions/workflows/ci.yml)
[![CodeQL](https://github.com/miki4iaml/nomogram/actions/workflows/github-code-scanning/codeql/badge.svg)](https://github.com/miki4iaml/nomogram/actions/workflows/github-code-scanning/codeql)
[![codecov](https://codecov.io/gh/miki4iaml/nomogram/graph/badge.svg?branch=develop)](https://codecov.io/gh/miki4iaml/nomogram)
[![Python](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fmiki4iaml%2Fnomogram%2Fdevelop%2Fpyproject.toml)](pyproject.toml)
[![License](https://img.shields.io/github/license/miki4iaml/nomogram)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23373134.svg)](https://doi.org/10.5281/zenodo.23373134)
[![uv](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/uv/main/assets/badge/v0.json)](https://github.com/astral-sh/uv)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Checked with mypy](https://www.mypy-lang.org/static/mypy_badge.svg)](https://mypy-lang.org/)
[![Conventional Commits](https://img.shields.io/badge/Conventional%20Commits-1.0.0-fe5196)](https://www.conventionalcommits.org/en/v1.0.0/)

**Formulas as data, not as code.**

nomogram does not hard-code functions: it catalogs formulas, each one

- **meaningful**: QUDT quantity kinds and units, links to CF,
  Wikidata and the SI Digital Framework, its source, its validity domain
  and its assumptions when stated;
- **checked**: dimensions and units on loading, equivalences proved
  symbolically, monotonicity proved by interval arithmetic, values
  cross-checked against references;
- **ready to use**: compute, compose, invert (with the set of solutions
  where there is not exactly one), differentiate, solve with others as a
  system of equations, plot, compare with its alternatives, and draw with
  its system as a graph;
- **explained**: the effect of each input on a result, its uncertainty
  budget, and the assumptions a formula makes.

Its 1,370 formulas cover the humidity and the physics of the air,
radiation, clouds and rain, visibility, the surface layer and the
propagation of radio waves, hydrology, and the ocean, its waves and its
sound.

Built for trust, not for speed: to show that a calculation is right, and
where it comes from.

Pure Python, built on SymPy, mpmath, numpy and pint; it works on an
offline workstation (no online engine).

> Early stage project (alpha).

## Installation

```
pip install nomogram          # core
pip install "nomogram[viz]"   # with plots (matplotlib)
```

## Installation from source

```
git clone https://github.com/miki4iaml/nomogram.git
cd nomogram
uv sync
```

Python 3.12 or later. Plots need the `viz` extra (matplotlib):
`uv sync --extra viz`.

## Example

Every saturation vapour pressure formulation of the catalog against the
IAPWS reference, from 0 to 60 °C and within 1 %; curves stop where a formulation leaves its
stated validity domain, and the figure takes the option set of nomogram's
documentation ([script](docs/examples/saturation_vapour_pressure.py)):

```python
import numpy as np
import nomogram as nomo
from nomogram.units import Q_

catalog = nomo.catalog.catalog()
formulations = catalog.formulations_of("SaturationVapourPressureOverWater")
reference = catalog.formulations["iapws_sr1_86"]
temperatures = Q_(np.linspace(-60, 110, 341), "degC")

table = nomo.comparison.compare(
    formulations, reference, {"ThermodynamicTemperature": temperatures}
)
with nomo.display.display_options(nomo.display.DisplayOptions.DOCUMENTATION):
    nomo.plot.plot_deviations(table, xlim=(0, 60), ylim=(-1.0, 1.0))  # extra viz
```

![Deviation of saturation vapour pressure formulations from IAPWS](docs/images/saturation-vapour-pressure.png)

## Usage

The table holds the values and the relative deviations, by formulation;
values outside a formulation's validity domain are NaN unless asked
otherwise (`outside="ignore"`). Formulations also chain, for instance
the absolute humidity from any saturation vapour pressure formulation:

```python
ha = nomo.comparison.compose(
    catalog.formulations["mass_concentration_ideal_gas"], {"e_s": reference}
)
ha.evaluate(RH=Q_(100, "percent"), T=Q_(20, "degC")).to("g/m^3")  # 17.29
```

`compare` gives each value to the input of its quantity kind. A
formulation with several inputs of one kind, such as a scheme
interpolating between two levels (the target pressure p and the
pressures p_1 and p_2 of the levels), compares once all but one of them
are fixed, which `compare` asks for: `partial` fixes inputs as `functools.partial` fixes arguments,
here the two levels, and leaves a function of p alone, evaluated,
compared and plotted like any formulation
([Humidity between two levels](docs/vertical.md#humidity-between-two-levels)).
It also fixes what is known in advance, such as the levels of a sounding,
and names the curve in legends:

```python
levels = {"p_1": Q_(850, "hPa"), "p_2": Q_(500, "hPa"),
          "T_1": Q_(278, "K"), "T_2": Q_(252, "K")}
in_ln_p = nomo.comparison.partial(
    catalog.formulations["log_pressure_interpolation_temperature"],
    label="T linear in ln p", **levels,
)
in_ln_p.evaluate(p=Q_(700, "hPa")).to("K")  # 268.49
```

Formulations are found by words, wildcards and fields, whatever their
notation ([Finding formulations](docs/search.md)):

```python
catalog.search(variable="rho*")                    # ρ in every notation
catalog.search(kind="VapourPressure", source="buck*")
```

Each formulation keeps its units, validity domain, temperature scale and
references. The guides:

| Guide | What it shows |
|---|---|
| **Concepts** | |
| [How nomogram earns trust](docs/approach.md) | what is checked, and how |
| [Finding formulations](docs/search.md) | words, wildcards, fields, links |
| [Rosetta](docs/rosetta.md) | the vocabulary across QUDT, SI, pint, SymPy, CF, OM |
| [Shared vocabularies](docs/shared-vocabularies.md) | QUDT, CF, Wikidata: what nomogram takes and gives back |
| [Displaying formulas](docs/display.md) | notebooks, Markdown, plots |
| [When the inputs change](docs/sensitivity.md) | the effect of chosen changes of the inputs on a result |
| [The uncertainty of a result](docs/uncertainty.md) | uncertainty budgets: first order of the GUM, and Monte Carlo |
| [Graphs of kinds and systems](docs/graphs.md) | the tree of kinds and the equations of a system, with their sources and the driver of a loop, as JSON in the format protee draws |
| **Case studies** | |
| [Sea water](docs/sea-water.md) | salinity scales, the 2 % lowering of vapour pressure, density, speed of sound, stratification |
| [Humidity aloft](docs/humidity-aloft.md) | a radiosonde's formula against its users', along a profile |
| [The evaporation duct](docs/evaporation-duct.md) | from a ship's measurements to the duct height, four ways |
| [The duct and the sea state](docs/duct-sea-state.md) | the same air over a young sea, a developed sea and a swell |
| [COARE 3.6 as a system](docs/coare-system.md) | the loop of the code solved by Newton's method, and drawn |
| [A clear day of a radiation station](docs/radiation-day.md) | the Sun, the sky and the balance computed, against measurements |
| [Contrails](docs/contrails.md) | when an aircraft's exhaust saturates the air: Schumann's thresholds, Appleman's criterion of 1953 |
| [From a sounding to a column](docs/sounding-column.md) | the water, CAPE and CIN of a sounding, summed over its layers |
| [Thermodynamic diagrams](docs/thermodynamic-diagrams.md) | one sounding on an emagram, a skewed emagram, a tephigram and a Stüve diagram, against a model |
| [Sound ducts of the sea](docs/sound-ducts.md) | from a measured profile to what traps the sound: cutoff, rays, convergence zone |
| [A rain of ten years](docs/extreme-rainfall.md) | intensity, duration and return period by the relations of several countries |
| [The variables of the ECMWF](docs/ecmwf-variables.md) | which quantity a variable of ERA5 is, its sign, its duration |
| **Using it in a laboratory** | |
| [Security and compliance](docs/security-and-compliance.md) | how it is developed, checked, published; a checklist |
| [The logo](docs/logo.md) | a working nomogram |

## Contributing

References to integrate, information or corrections about catalog
entries, new formulas and code are all welcome: see the
[ways to contribute](.github/CONTRIBUTING.md#ways-to-contribute) and
the [catalog guide](docs/catalog.md).

## Data sources

nomogram's units come from QUDT, and so do its quantity kinds, except
those QUDT lacks, which nomogram defines as specializations of QUDT
kinds. nomogram links some kinds to CF standard names, which come, with
their canonical units, from the CF standard name table. The package
bundles a subset of each source:

- QUDT — Quantities, Units, Dimensions and Types, by QUDT.org
  (<https://qudt.org>), release 3.5.5, licensed under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/);
- the [CF standard name table](https://cfconventions.org/Data/cf-standard-names/96/build/cf-standard-name-table.html),
  version 96, [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/);
- the UCUM codes of the units, as QUDT gives them: © Regenstrief
  Institute, Inc., [UCUM License](https://ucum.org/license).

What nomogram selects, changes and adds is listed in
[NOTICE.md](src/nomogram/data/NOTICE.md).

## Acknowledgements

nomogram compares its results with those of other open programs. None of
them is needed to run it, and none of their code is copied. Our thanks to
their authors; the last column gives the work to cite for each:

| Program | What it checks | To cite |
|---|---|---|
| [MetPy](https://github.com/Unidata/MetPy) | humidity, vertical interpolation | [May et al.](https://doi.org/10.5065/D6WW7G29) |
| [PsychroLib](https://github.com/psychrometrics/psychrolib) | psychrometrics | [Meyer and Thevenard (2019)](https://doi.org/10.21105/joss.01137) |
| [earthkit-meteo](https://github.com/ecmwf/earthkit-meteo) | humidity | ECMWF |
| [ITU-Rpy](https://github.com/inigodelportillo/ITU-Rpy) | radio refractivity, rain attenuation | [del Portillo (2017)](https://github.com/inigodelportillo/ITU-Rpy/) |
| [lcl.py](https://davidromps.com/papers/pubs-2016-lcl.html) | lifting condensation and deposition levels | [Romps (2017)](https://doi.org/10.1175/JAS-D-17-0102.1) |
| [pycontrails](https://github.com/contrailcirrus/pycontrails) | contrail formation | [Shapiro et al.](https://doi.org/10.5281/zenodo.7775435) |
| [COARE 3.6](https://github.com/NOAA-PSL/COARE-algorithm) | air-sea fluxes | [Fairall et al. (2003)](https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2), [Edson et al. (2013)](https://doi.org/10.1175/JPO-D-12-0173.1) |
| [pySeaFlux](https://github.com/lukegre/pySeaFlux) | vapour pressure of sea water | [Gregor and Humphreys (2021)](https://doi.org/10.5281/zenodo.4045403) |
| [Skyfield](https://github.com/skyfielders/python-skyfield) | positions of the Sun and the Moon | [Rhodes (2019)](https://ui.adsabs.harvard.edu/abs/2019ascl.soft07024R) |
| [ERFA](https://github.com/liberfa/erfa) | positions of the Sun and the Moon | [Tollerud et al.](https://doi.org/10.5281/zenodo.3564896) |
| [pvlib](https://github.com/pvlib/pvlib-python) | position of the Sun, diffuse radiation | [Anderson et al. (2023)](https://doi.org/10.21105/joss.05994) |
| [pyet](https://github.com/pyet-org/pyet) | evapotranspiration | [Vremec et al. (2024)](https://doi.org/10.5194/gmd-17-7083-2024) |
| [pedon](https://github.com/martinvonk/pedon) | soil water | [Vonk and Peche (2026)](https://doi.org/10.21105/joss.10409) |
| [AnaFlow](https://github.com/GeoStat-Framework/AnaFlow) | flow to wells | [Müller](https://doi.org/10.5281/zenodo.1135723) |
| [fluids](https://github.com/CalebBell/fluids) | pipe and channel flow | [Bell and contributors](https://github.com/CalebBell/fluids) |
| [xclim](https://github.com/Ouranosinc/xclim) | snowfall | [Bourgault et al. (2023)](https://doi.org/10.21105/joss.05415) |
| [SciPy](https://github.com/scipy/scipy) | laws of extremes, integration | [Virtanen et al. (2020)](https://doi.org/10.1038/s41592-019-0686-2) |

The versions and the points compared are in the
[catalog](docs/catalog.md#cross-checks-against-other-implementations) and
in the tests.

## License

Code: [BSD-3-Clause](LICENSE). Bundled data: see
[Data sources](#data-sources).
