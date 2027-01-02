# Finding formulations

A formula has many names: its author's, its symbols in each notation,
the name of its quantity in QUDT, CF or a trade, in several languages.
`Catalog.search` finds entries across those names, with wildcards.

```python
from nomogram.catalog import catalog

c = catalog()
c.search("buck*")                                   # every entry, any text
c.search("p453*", "water", section="formulations")
c.search(variable="rho*")                           # ρ in every notation
c.search(symbol="φ", notation="ashrae")             # φ as ASHRAE writes it
c.search(kind="VapourPressure")                     # saturation pressures included
c.search(unit="hPa")                                # what works in hectopascals
c.search(source="itu_r_p453*", equation="9")
c.used_by("references.itu_r_p453_14")               # everything citing P.453
c.uses("formulations.itu_r_p453_es_water")          # its parts, kinds, source
```

## How a search matches

- A **term** is a shell-style wildcard pattern: `*` (any characters),
  `?` (one character), `[...]` (a set). It is matched against the
  **words** of an entry; every term must match a word. A word written
  exactly as the term matches it too, wildcard signs included.
- Words are compared **without case or accents**: `Équation` is
  `equation`.
- Identifiers are **split and kept whole**: `SaturationVapourPressureOverWater`
  gives *saturation*, *vapour*, *pressure*, *over*, *water*, and itself;
  `itu_r_p453_es_water` gives *itu*, *r*, *p453*, *es*, *water*, and
  itself; `P.453-14` gives *p.453-14*, *p*, *453*, *14*.
- **Symbols** are compared in a normal form: `\rho_{\mathrm{v}}`, `ρ_v`,
  `rho_v` and `rhô_v` are all `rho_v`. Greek letters go by their names
  (English, or French without accents: *rhô*, *khi*); LaTeX font
  commands and braces are dropped; `\varphi` also answers to *phi*.
  `ro` is not a name of ρ: write `rho`, `rhô`, `ρ` or `rh*`. A symbol
  with a space is found whole or by its parts: Dickson's
  `\Sigma m_{\mathrm{B}}` answers to `Σ m_B`, `Σm_B` and `m_B`.
- **Unit and scale symbols** are also kept whole, signs included: `°C`,
  `g/kg` or `%` finds its unit. So are the **DOI and URL** of a reference
  and the URL of a cross-check: `10.1016/0304-4203(80)90024-9` finds its
  reference, bare or as its `https://doi.org/` address, written as a
  reader pastes it or encoded as the graphs and the guides write it
  (`Reference.doi_address`: `<` becomes `%3C`), and a wildcard finds the
  addresses of one site (`*archive.org*`).
- There is no approximate matching: a misspelt word finds nothing, which
  a wildcard can usually fix (`hum*d*`).

## Fields

A field filter applies the same matching to one field. Several words in
a filter must all match within one value of the field: `input="relative
humidity"` needs one input that is a relative humidity, not two inputs
each matching a word.

| Field | Matches |
|---|---|
| `key` | the key of the entry |
| `kind` | the output kind of a formulation, a kind a system gives, a quantity kind itself, or that of a variable of a general equation; with `specializations=True` (default), the kinds specializing it as well, and those QUDT organizes under it (`organizedUnder`: `kind="InverseLength"` finds the gradient of radio refractivity) |
| `unit` | a unit an entry works in, as its links give it (see below), or a unit itself; by its QUDT name, symbol, UCUM code, label or pint expression: `hPa`, `HectoPA`, `hectopascal` are one unit. The pattern is compared whole with each form, so `K` does not match `J-PER-KiloGM-K`. A form written exactly as the pattern comes first, case included (`mPa` is not `MPa`), and is taken literally (UCUM's `[ppm]`); then a form equal without case or accents; then wildcards |
| `output` | the output variable of a formulation: identifier, symbols in every notation, kind (name, label, CF names), description |
| `input` | an input variable, likewise, and its spectral band: its common name (`swir16`) or its words (`near infrared`) |
| `variable` | any variable, coefficient or constant of a formulation |
| `symbol` | a symbol, as written by a notation; `notation=` restricts the notations (default: all). A coefficient of a formulation called is found by the name it is written with, and its symbols in the notations of the formulation that defines it |
| `notation` | the notation of the symbols (of those `symbol=` matches, if given): a notation of the catalog by its key (`wmo`, `ashrae`), `default` for the identifiers themselves, or the symbols a source uses in a citation, by the source's reference key (`dickson2007`); the full key of such a notation is `<formulation>:<reference>` |
| `source` | a cited reference (key and authors), or the source an assumption of the formulation refers to; `equation=` asks for its equation number in the same citation |
| `family` | the family of the entry |
| `keyword` | a keyword of a formulation, a family, a named assumption or a general equation |
| `general_equation` | the general equation an entry comes from, directly or through another one: its key, label and keywords (`general_equation="hydrostatic"`); see [General equations](#general-equations) |
| `nature` | the nature of a formulation: `definition` or `identity` |
| `assumption` | an assumption of a formulation, stated by a source or noted with its status, or one of the parts it is built from: its text, or the key, label and keywords of its names and of those they imply (`assumption="constant_lapse_rate"` finds the isothermal layers too); see [Assumptions](#assumptions) |
| `provenance` | where a formulation comes from: `cited` (a source gives it), `derived` (by nomogram, from cited formulations, with no citation of its own) or `uncited` (written by nomogram without a source: a usual approximation or a definition, as its note says) |
| `implicit` | whether a formulation is an implicit equation, which nomogram solves for its output (`True`), or gives it explicitly (`False`); the words `true` and `false` are the same filter |

`section=` keeps the entries of one section (a pattern too):
`formulations`, `kinds`, `references`, `assumptions`, `general_equations`, `constants`,
`notations`, `trade_terms`, `scales`, `relations`, `cross_checks`, `systems`,
`families`, `units`. A system is found by its key, label, note, the
names of its variables and the keys of its formulations, by `kind=` (the
kinds of the variables it gives) and by `source=` (its reference):
`c.search(kind="ObukhovLength")` returns the systems of COARE 3.6 with
the formulations and the kind. A trade term is also found written whole,
signs included: `H1/3`.

## Selections

A search returns a `Selection`, in catalog order, which `&`, `|` and
`-` keep:

- search it again: `c.search(family="water-vapour").search("buck*")`;
- combine selections: `a & b` (in both), `a | b` (in either), `a - b`
  (in `a`, not in `b`);
- `selection.formulations` gives the formulations, for `compare` or a
  plot; `selection.refs` the references `section.key`;
- in a notebook, a selection displays itself as a table, with equations
  when it holds formulations only.

```python
# Formulations built on Buck (1996) that ITU-R P.453 gives
c.used_by("formulations.buck1996") & c.search(source="itu_r_p453*")

# Saturation vapour pressures not from Buck
c.search(output="SaturationVapourPressure*") - c.search(source="buck*")
```

## Assumptions

```python
# The named assumptions of the catalog
c.search(section="assumptions")

# The formulations under one of them
c.search(assumption="ideal_gas")

# Those that declare some, but not this one
c.search(assumption="*") - c.search(assumption="hydrostatic")

# The clear sky, assumed or computed
c.search(assumption="clear_sky") | c.search(output="*ClearSky*")


# What two formulations do not share
def names(f):
    return {n.key for a in f.assumptions for m in a.names for n in (m, *m.implied)}


a = c.formulations["ussa1976_pressure_layer_isothermal"]
b = c.formulations["ussa1976_pressure_layer_gradient"]
names(a) ^ names(b)  # {'isothermal_layer'}
```

- A search finds what is written. No assumption declared does not mean
  none: a difference shows what the sources and nomogram wrote, not what
  the formulas do not assume.
- The key (`dry_air`) finds the formulations that carry the name; plain
  words (`dry air`) also find any text that holds them.
- An assumption that the computed quantity already states is not named
  again: a formula of the radiation of a clear sky is found by its
  output.
- `used_by("assumptions.ideal_gas")` gives the entries that write the
  name themselves; `search(assumption="ideal_gas")` adds the formulations
  built from them, and those whose name implies it.

## General equations

```python
# The relations formulas come from, written with derivatives
c.search(section="general_equations")

# The formulations that come from one of them
c.search(general_equation="radiative_transfer").formulations

# Those that come from it without being a case of the attenuation alone
c.search(general_equation="radiative_transfer") - c.search(
    general_equation="beam_attenuation"
)

# Those that suppose a hydrostatic atmosphere, whether they integrate it or not
c.search(assumption="hydrostatic")
```

`c.special_cases_of(key)` gives the first set. `c.formulations_supposing(key)`
gives the formulations whose assumptions carry the name; the search also
finds those whose text alone says it. A selection's `formulations` never holds a
general equation, which has no value
([catalog.md](catalog.md#general-equations)).

## Links

`uses(entry)` gives the entries an entry refers to (kinds of its
variables, cited references, named assumptions, general equations, notations, constants, scales, units, the
formulations a composition, a formulation by branches or calling others,
a derivative, a relation, a cross-check or a system uses, the kinds a system gives and
its reference, the families a family requires); `used_by(entry)` the
entries that refer to it. The links are those the catalog checks for its families
(`Catalog.links`), plus the units and the kinds and scales of a composed
formulation's variables, which it takes from its parts. Results come in
catalog order. A piecewise definition adds nothing to index or link: its
conditions use the identifiers of its expression (an input, coefficients,
constants), already found as variables, coefficients and constants.
A quantity kind is found by its name, label, CF standard names and
links, and by its origin: `search("provisional")` finds the provisional
kinds (the psychrometric constant and the resistance to a transfer), and the number
of the pull request adding one to QUDT finds it; the pull request itself
is read on the kind (`Catalog.kinds[name].pending`).
Nor does an expression passed to a formulation called (`psi_H(zeta=z_t /
L)`): `uses` links the caller to the formulation called, whose input
does not become one of the caller's, so that `search(input=...)` does
not find the caller by the kind of that input. An implicit equation that
passes its unknown to a call (`phi_T(zeta=z_s / L)`) is linked the same
way, and found by its output.
Nor does a validity domain, whether it bounds an input or the output: it
is read on the formulation (`domains`), criterion and tolerance
included, and the
formulation is found by its variables, the output a domain bounds among
them. Likewise the bounds of a kind are read on the kind
(`Catalog.bounds_of`), which a search finds by its names, and the
crossing of the root an implicit equation gives (`root`) on the
formulation (`Formulation.root_crossing`): the points L1, L2, I1 and I2 of
a contrail are found by their kinds, `search(implicit=True)` and their
names.
An entry is given by its reference `section.key`, as an entry a search
found, or, for a formulation, as the formulation itself
(`c.uses(c.formulations_of("RelativeHumidity")[0])`).

A formulation links to the units of its variables and constants, and to
the units of its coefficients when they are declared (added when the
entry was written, or stated by a source), never to units inferred from
the expression. A constant links to its unit and to the constants its
definition uses, a scale to the unit of its conversion, a kind of the
catalog to the units it adds to its parent's (`units`):
`used_by("units.DEG_C")` gives the formulations working in degrees
Celsius and the temperature scales converted in them,
`search(unit="g/kg", section="kinds")` the scales of humidity of the
surface layer, which take g/kg besides the number of their parent, and
`used_by("constants.R_ecmwf_ifs")` the gas constants the IFS derives
from R.

## What is computed, not searched

Some properties are computed on demand for a box the caller chooses,
never stored in the catalog: the monotonicity of a formulation in one of
its inputs (`nomogram.monotonicity.monotonicity`) is one. It adds no field
and no name to the index: a search finds the formulation, by its kind or
its names, and the function then answers for the box given. A numerical
inverse carries the verdict of its source over the interval it searches
(`NumericalInverse.monotonicity`), and computes the set of solutions of
each target on demand (`NumericalInverse.solutions`): nothing of either
enters the index. A profile function derived from a
gradient function (`nomogram.similarity`) is built on demand, like an
inverse: a search finds the gradient function it comes from. So is the
derivative `nomogram.differentiation.derivative` gives; a derivative
written in the catalog (`derivative`), by contrast, is an entry, found
by its kind, by `provenance="derived"` and by `used_by` of its source. So is a
graph of the catalog ([Graphs of kinds and systems](graphs.md)):
`kind_graph` takes the kinds a search finds
(`kind_graph(c.search("humid*", section="kinds"))`), `system_graph` and
`system_references` a system. The sources a system's graph shows are
references of the catalog, which a search finds as any entry
(`c.search("edson", section="references")`).

## What grows without changing searches

Names come to entries from several sources: identifiers, notations,
QUDT labels, CF standard names, Wikidata items of the links, Greek
letter names. New sources (labels in other languages, a thesaurus of
domains) add names to the same entries: searches keep their form and
find more. The vertical coordinates of the `atmosphere` family are
found in the same way: by the kind's name, its CF name or its Wikidata
item, and by the terms of each community (`search("flight level")`
finds the trade term, whose meaning names `PressureAltitude`, and
`search("altimetric")` the altitude and height of aviation with their
trade terms); see [vertical.md](vertical.md). The practices of a tool come the same way:
MetPy's interpolations are formulations citing the code read, so that
`search(source="metpy171*")` lists them, `search(keyword="isentropic")`
finds its isentropic analysis, and the relative humidities composed from
them are found with the others, by their kind. A model written step by
step comes the same way: `search("evaporation duct")` finds the steps
of the Paulus-Jeske model, `formulations_of("EvaporationDuctHeight")`
its branches beside the implicit heights of Fairall et al. (1978)
and Frederickson et al. (1994), `used_by("references.paulus1989_td1596")` every
formulation it gives, and `search("bulk Richardson number")` the trade
term whose meanings tell Jeske's number from that of the IFS and from that
of thunderstorms. The
explicit formulas of the model of Fairall et al. (1978) and Frederickson
et al. (1994) join the alternatives of their kinds:
`formulations_of("GradientFunctionForHeat")` sets their gradient
functions beside those of the IFS, `formulations_of("ObukhovLength")`
their lengths beside Jeske's and the IFS's, and
`formulations_of("RefractivityGradient")` the gradient
whose critical value defines the duct height.
