<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner-dark.svg">
    <img alt="nomogram" src="docs/images/banner-light.svg" width="480">
  </picture>
</p>

[English](README.md) | **Français**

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

**Les formules comme données, pas comme code.**

nomogram ne code pas de fonctions en dur : il catalogue des formules,
chacune

- **signifiante** : genres de grandeur et unités de QUDT, liens vers CF, Wikidata et
  le SI Digital Framework du BIPM, sa source, son domaine de validité
  et ses hypothèses quand ils sont indiqués ;
- **vérifiée** : dimensions et unités au chargement, équivalences
  prouvées symboliquement, monotonie prouvée par arithmétique
  d'intervalles, valeurs recoupées avec des références ;
- **prête à l'emploi** : calculer, composer, inverser (avec l'ensemble des
  solutions quand il n'y en a pas exactement une), dériver, résoudre avec
  d'autres en système d'équations, tracer, comparer à ses alternatives, et
  dessiner avec son système en graphe ;
- **expliquée** : l'effet de chaque entrée sur un résultat, son budget
  d'incertitude, et les hypothèses que fait une formule.

Ses 1 370 formules couvrent l'humidité et la physique de l'air, le
rayonnement, les nuages et la pluie, la visibilité, la couche de surface
et la propagation des ondes radio, l'hydrologie, et l'océan, ses vagues
et ses sons.

Conçu pour la confiance, pas pour la vitesse : montrer qu'un calcul est
juste, et d'où il vient.

En Python pur, fondé sur SymPy, mpmath, numpy et pint ; il fonctionne
sur un poste déconnecté (aucun moteur en ligne).

> Projet à un stade précoce (alpha).

## Installation

```
pip install nomogram          # cœur
pip install "nomogram[viz]"   # avec les tracés (matplotlib)
```

## Installation depuis les sources

```
git clone https://github.com/miki4iaml/nomogram.git
cd nomogram
uv sync
```

Python 3.12 ou plus récent. Les tracés demandent l'extra `viz`
(matplotlib) : `uv sync --extra viz`.

## Exemple

Toutes les formulations de la pression de vapeur saturante du catalogue
comparées à la référence IAPWS, de 0 à 60 °C et à 1 % près ; les courbes s'arrêtent là où
une formulation sort de son domaine de validité déclaré, et la figure prend
le jeu d'options de la documentation de nomogram
([script](docs/examples/saturation_vapour_pressure.py)) :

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

![Écart des formulations de la pression de vapeur saturante à IAPWS](docs/images/saturation-vapour-pressure.png)

## Utilisation

La table contient les valeurs et les écarts relatifs, par formulation ;
hors du domaine de validité d'une formulation, les valeurs valent NaN
sauf demande contraire (`outside="ignore"`). Les formulations se
composent aussi, par exemple l'humidité absolue à partir de n'importe
quelle formulation de la pression de vapeur saturante :

```python
ha = nomo.comparison.compose(
    catalog.formulations["mass_concentration_ideal_gas"], {"e_s": reference}
)
ha.evaluate(RH=Q_(100, "percent"), T=Q_(20, "degC")).to("g/m^3")  # 17,29
```

`compare` donne chaque valeur à l'entrée de son genre de grandeur. Une
formulation qui a plusieurs entrées d'un même genre, comme un schéma
d'interpolation entre deux niveaux (la pression visée p et les pressions
p_1 et p_2 des niveaux), se compare une fois toutes figées sauf une, ce
que `compare` demande : `partial` fige des entrées comme `functools.partial` fige des
arguments, ici les deux niveaux, et laisse une fonction de p seule, qui
s'évalue, se compare et se trace comme toute formulation
([Humidity between two levels](docs/vertical.md#humidity-between-two-levels),
en anglais). Il fige aussi ce qui est connu d'avance, comme les niveaux
d'un radiosondage, et nomme la courbe dans les légendes :

```python
levels = {"p_1": Q_(850, "hPa"), "p_2": Q_(500, "hPa"),
          "T_1": Q_(278, "K"), "T_2": Q_(252, "K")}
in_ln_p = nomo.comparison.partial(
    catalog.formulations["log_pressure_interpolation_temperature"],
    label="T linéaire en ln p", **levels,
)
in_ln_p.evaluate(p=Q_(700, "hPa")).to("K")  # 268,49
```

Les formulations se retrouvent par mots, jokers et champs, quelle que
soit leur notation ([Finding formulations](docs/search.md), en anglais) :

```python
catalog.search(variable="rho*")                    # ρ dans toutes les notations
catalog.search(kind="VapourPressure", source="buck*")
```

Chaque formulation garde ses unités, son domaine de validité, son
échelle de température et ses références. Les guides, en anglais :

| Guide | Ce qu'il montre |
|---|---|
| **Concepts** | |
| [How nomogram earns trust](docs/approach.md) | ce qui est vérifié, et comment |
| [Finding formulations](docs/search.md) | mots, jokers, champs, liens |
| [Rosetta](docs/rosetta.md) | le vocabulaire de QUDT, du SI, de pint, de SymPy, de CF et d'OM mis en correspondance |
| [Shared vocabularies](docs/shared-vocabularies.md) | QUDT, CF, Wikidata : ce que nomogram en reprend et leur rend |
| [Displaying formulas](docs/display.md) | notebooks, Markdown, graphiques |
| [When the inputs change](docs/sensitivity.md) | l'effet sur un résultat d'écarts choisis sur ses entrées |
| [The uncertainty of a result](docs/uncertainty.md) | bilans d'incertitude : premier ordre du GUM, et Monte-Carlo |
| [Graphs of kinds and systems](docs/graphs.md) | l'arbre des genres et les équations d'un système, avec leurs sources et le pilote d'une boucle, en JSON au format que protee dessine |
| **Études de cas** | |
| [Sea water](docs/sea-water.md) | échelles de salinité, abaissement de 2 % de la pression de vapeur, masse volumique, célérité du son, stratification |
| [Humidity aloft](docs/humidity-aloft.md) | la formule d'un fabricant de radiosondes face à celles de ses utilisateurs, le long d'un profil |
| [The evaporation duct](docs/evaporation-duct.md) | des mesures d'un navire à la hauteur du conduit, de quatre manières |
| [The duct and the sea state](docs/duct-sea-state.md) | le même air au-dessus d'une mer jeune, d'une mer formée et d'une houle |
| [COARE 3.6 as a system](docs/coare-system.md) | la boucle du code résolue par la méthode de Newton, et dessinée |
| [A clear day of a radiation station](docs/radiation-day.md) | le Soleil, le ciel et le bilan calculés, face aux mesures |
| [Contrails](docs/contrails.md) | quand l'échappement d'un avion sature l'air : les seuils de Schumann, le critère d'Appleman de 1953 |
| [From a sounding to a column](docs/sounding-column.md) | l'eau, la CAPE et la CIN d'un radiosondage, sommées sur ses couches |
| [Thermodynamic diagrams](docs/thermodynamic-diagrams.md) | un radiosondage sur l'émagramme, l'émagramme oblique, le téphigramme et le Stüve, face à un modèle |
| [Sound ducts of the sea](docs/sound-ducts.md) | d'un profil mesuré à ce qui piège le son : coupure, rayons, zone de convergence |
| [A rain of ten years](docs/extreme-rainfall.md) | intensité, durée et période de retour, par les relations de plusieurs pays |
| [The variables of the ECMWF](docs/ecmwf-variables.md) | quelle grandeur est une variable d'ERA5, son signe, sa durée |
| **En laboratoire** | |
| [Security and compliance](docs/security-and-compliance.md) | comment il est développé, vérifié, publié ; une liste de contrôle |
| [The logo](docs/logo.md) | un vrai nomogramme |

## Contribuer

Références à intégrer, compléments ou corrections sur les entrées du
catalogue, nouvelles formules et code sont tous bienvenus : voir
[comment contribuer](.github/CONTRIBUTING.fr.md#comment-contribuer)
(version anglaise de référence : [CONTRIBUTING.md](.github/CONTRIBUTING.md))
et le [guide du catalogue](docs/catalog.md) (en anglais).

## Sources des données

Les unités de nomogram viennent de QUDT, comme ses genres de grandeur,
sauf ceux que QUDT ne définit pas : nomogram les définit comme
spécialisations de genres de grandeur QUDT. nomogram relie certains
genres de grandeur à des noms standard CF, repris avec leurs unités
canoniques de la table des noms standard CF. Le paquet embarque un
sous-ensemble de chaque source :

- QUDT — Quantities, Units, Dimensions and Types, par QUDT.org
  (<https://qudt.org>), version 3.5.5, sous licence
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ;
- la [table des noms standard CF](https://cfconventions.org/Data/cf-standard-names/96/build/cf-standard-name-table.html),
  version 96, [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) ;
- les codes UCUM des unités, tels que QUDT les donne : © Regenstrief
  Institute, Inc., [licence UCUM](https://ucum.org/license).

Ce que nomogram sélectionne, modifie et ajoute est détaillé dans
[NOTICE.md](src/nomogram/data/NOTICE.md) (en anglais).

## Remerciements

nomogram compare ses résultats à ceux d'autres programmes ouverts. Aucun
n'est nécessaire à son fonctionnement, et rien n'est copié de leur code.
Merci à leurs auteurs ; la dernière colonne donne, pour chacun, le
travail à citer :

| Programme | Ce qu'il contrôle | À citer |
|---|---|---|
| [MetPy](https://github.com/Unidata/MetPy) | humidité, interpolation verticale | [May et al.](https://doi.org/10.5065/D6WW7G29) |
| [PsychroLib](https://github.com/psychrometrics/psychrolib) | psychrométrie | [Meyer et Thevenard (2019)](https://doi.org/10.21105/joss.01137) |
| [earthkit-meteo](https://github.com/ecmwf/earthkit-meteo) | humidité | ECMWF |
| [ITU-Rpy](https://github.com/inigodelportillo/ITU-Rpy) | réfractivité radio, affaiblissement par la pluie | [del Portillo (2017)](https://github.com/inigodelportillo/ITU-Rpy/) |
| [lcl.py](https://davidromps.com/papers/pubs-2016-lcl.html) | niveaux de condensation et de déposition par soulèvement | [Romps (2017)](https://doi.org/10.1175/JAS-D-17-0102.1) |
| [pycontrails](https://github.com/contrailcirrus/pycontrails) | formation des traînées de condensation | [Shapiro et al.](https://doi.org/10.5281/zenodo.7775435) |
| [COARE 3.6](https://github.com/NOAA-PSL/COARE-algorithm) | flux air-mer | [Fairall et al. (2003)](https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2), [Edson et al. (2013)](https://doi.org/10.1175/JPO-D-12-0173.1) |
| [pySeaFlux](https://github.com/lukegre/pySeaFlux) | pression de vapeur de l'eau de mer | [Gregor et Humphreys (2021)](https://doi.org/10.5281/zenodo.4045403) |
| [Skyfield](https://github.com/skyfielders/python-skyfield) | positions du Soleil et de la Lune | [Rhodes (2019)](https://ui.adsabs.harvard.edu/abs/2019ascl.soft07024R) |
| [ERFA](https://github.com/liberfa/erfa) | positions du Soleil et de la Lune | [Tollerud et al.](https://doi.org/10.5281/zenodo.3564896) |
| [pvlib](https://github.com/pvlib/pvlib-python) | position du Soleil, rayonnement diffus | [Anderson et al. (2023)](https://doi.org/10.21105/joss.05994) |
| [pyet](https://github.com/pyet-org/pyet) | évapotranspiration | [Vremec et al. (2024)](https://doi.org/10.5194/gmd-17-7083-2024) |
| [pedon](https://github.com/martinvonk/pedon) | eau du sol | [Vonk et Peche (2026)](https://doi.org/10.21105/joss.10409) |
| [AnaFlow](https://github.com/GeoStat-Framework/AnaFlow) | écoulement vers les puits | [Müller](https://doi.org/10.5281/zenodo.1135723) |
| [fluids](https://github.com/CalebBell/fluids) | écoulement en conduite et en canal | [Bell et contributeurs](https://github.com/CalebBell/fluids) |
| [xclim](https://github.com/Ouranosinc/xclim) | chutes de neige | [Bourgault et al. (2023)](https://doi.org/10.21105/joss.05415) |
| [SciPy](https://github.com/scipy/scipy) | lois des extrêmes, intégration | [Virtanen et al. (2020)](https://doi.org/10.1038/s41592-019-0686-2) |

Les versions et les points comparés sont dans le
[catalogue](docs/catalog.md#cross-checks-against-other-implementations)
(en anglais) et dans les tests.

## Licence

Code : [BSD-3-Clause](LICENSE). Données embarquées : voir
[Sources des données](#sources-des-données).
