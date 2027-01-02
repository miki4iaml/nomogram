# Writing a catalog entry

The formula catalog is hand-written TOML in
[`src/nomogram/data/catalog/`](../src/nomogram/data/catalog/). Every
file is read and **validated when the package loads it**: a typo, an
unknown unit or an undeclared identifier stops the load with a message
naming the faulty entry. This page describes the format; the vocabulary
is explained in [rosetta.md](rosetta.md).

You do not need to write TOML to contribute: a reference or a formula
can also be proposed through an issue (see the
[contributing guide](../.github/CONTRIBUTING.md#ways-to-contribute)).

## Principles

- **A formula is written once**, as an expression in restricted Python
  syntax: numbers, declared identifiers, `+ - * / **`, parentheses, the
  functions `exp`, `ln`, `log10`, `sqrt`, `sin`, `cos`, `atan` (the
  arctangent of one argument; `atan2` is not allowed) and `tanh`, the
  largest of several values `max(a, b, ...)`, the constant
  `pi` (a reserved name, which no identifier may take), and a
  [piecewise definition](#piecewise-definitions). LaTeX, numeric
  functions and symbolic results all derive from it. An angle in the
  argument of `sin` or `cos` is in radians: a variable in degrees there
  is refused, since pint counts the degree as a pure number worth
  pi/180 (a latitude given in degrees is converted when evaluated).
- **Everything is traced to a source.** A reference is `verified` only
  when the detail was **read in the source itself**; anything else is
  `to-confirm`, with a note saying what remains to check. A formula
  quoted by a review is entered as quoted, and the review is cited too.
  The document that gives a formula keeps its own rights: see
  [Rights of sources](../.github/CONTRIBUTING.md#rights-of-sources).
- **A formula is not entered alone.** Whoever enters a formula from a
  document also reads there the definitions and formulas of the
  quantities it uses (its inputs, and the quantities they are computed
  from), since the source may define them its own way. Each is entered
  with it, or listed in an issue with what it needs (a solver, a
  quantity kind) or why it cannot be entered (a statement without a
  formula, bounds without numbers). A pull request enters what it can,
  and says only what it does.
- **Disagreements are recorded, not smoothed over.** When secondary
  sources differ (a constant, a year, an attribution), say so in the
  note.
- **Validity domains are objective only**: physical, or stated by the
  author or the cited publication with their criterion. A domain suited
  to one application is the user's business.

## A complete example

```toml
[references.alduchov_eskridge1996]
authors = "Alduchov, O. A.; Eskridge, R. E."
year = 1996
title = "Improved Magnus form approximation of saturation vapor pressure"
container = "Journal of Applied Meteorology 35, 601-609"
url = "https://www.osti.gov/servlets/purl/548871"
status = "verified"                       # read in the source
note = "Read in the report version: Table II (formulas), Table III (errors)."

[formulations.alduchov_eskridge1996]
label = "Magnus form, Alduchov and Eskridge (1996) AEKR coefficients"
expression = "C * exp(A * t / (B + t))"
fixed_units = true                        # coefficients only hold in these units
output = { identifier = "e_s", kind = "SaturationVapourPressureOverWater", unit = "HectoPA", description = "Saturation vapour pressure over water" }
inputs = [
  { identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "Celsius temperature" },
]
coefficients = { A = 17.625, B = 243.04, C = 6.1094 }

[[formulations.alduchov_eskridge1996.citations]]   # a source that gives the formula
reference = "alduchov_eskridge1996"

[[formulations.alduchov_eskridge1996.citations.domains]]   # stated by that source
bounds = { t = [-40.0, 50.0] }
criterion = "Maximum relative error 0.384 % against GG46, WE76 and SO90 (Table III)."
```

## Families

Each file of the catalog is a **family**, declared by a `[catalog]`
header:

```toml
[catalog]
name = "moist-air"
label = "Humidity of moist air"
format = 2                       # version of the catalog format
requires = ["water-vapour"]      # families it depends on
keywords = ["humidity", "psychrometrics"]
```

Families are layered: a **core** without dependency (conventional
scales, notation conventions), **pure** families holding one domain
(`water-vapour`, `moist-air`, `atmosphere`, `radio`, `sea-water`,
`sea-water-state`, `boundary-layer`, `evaporation-duct`, `contrail`,
`radiation`, `geodesy`, `sun-moon-geometry`, `surface-radiation`,
`atmospheric-optics`, `moonlight`, `sky-radiation`, `multispectral`,
`land-surface-temperature`, `clouds`, `rain`, `visibility`,
`precipitation-frequency`, `ocean-waves`, `wind-sea`,
`sea-surface-temperature`, `tides`, `hydrography`, `ocean-dynamics`,
`ocean-models`, `ocean-profiles`, `ocean-acoustics`, `ocean-optics`,
`ocean-numerics`, `sea-ice`, `soil-water`, `runoff`, `evapotranspiration`, `crop-water`,
`surface-resistance`, `soil-heat`, `snow`, `groundwater`,
`open-channel-flow`, `sediment`, `convection`), and **aggregates**
holding no entry, only `requires` (`humidity`, `hydrology`). An entry
belongs to the family of its file: nothing is written in the entry
itself. `catalog()` loads every family;
`catalog("water-vapour")` loads one family with the families it requires.

Checked when loading:

- requires name loaded families and form no cycle;
- an entry refers only to its own family and to the families it requires
  (references, quantity kinds, scales, notations, constants), and every
  required family is used: the message names the entry and proposes the
  exact list;
- the format is the current one.

The version of the format (`format`) changes when a document it accepts
would be refused, or read with another meaning: a key removed or
renamed, a value read otherwise. A key added, optional, leaves it as it
is, documents written before staying valid and meaning the same; a
document that uses it needs a release of nomogram that reads it (the
CHANGELOG says which): the crossing of a root (`root`, [Implicit
equations](#implicit-equations)) was added within version 2, which a
release that predates it refuses as an unknown key.

`python -m nomogram.catalog describe FILE` prints the header a file
needs, its requires computed from its entries.

`keywords` (on a family or a formulation) are free words for discovery,
several per entry; unlike the family, they decide nothing.

**Personal catalogs** extend the bundled ones without touching the
repository: `catalog(extra=["mylab.toml"])`. A personal family has a
header like any other; its keys start with its name and a colon, quoted
in TOML (`[formulations."mylab:corrected_buck"]`), and the bundled
families it requires are loaded with it. It is checked like the bundled
ones.

## Sections

All sections are optional; a key may be defined in one file only.

| Section | Required fields | Optional fields |
|---|---|---|
| `[catalog]` (one per file) | `name`, `format` | `label`, `requires`, `matches`, `keywords` |
| `[references.<key>]` | `authors`, `title`, `status` (`verified`, `to-confirm`) | `year`, `container`, `doi`, `url`, `note`, `matches` |
| `[formulations.<key>]` | `label`, `expression`, `fixed_units`, `output`, `inputs` | `coefficients`, `constants`, `domains`, `citations`, `note`, `matches`, `keywords`, `nature`, `conditions`, `assumptions`, `root` (an implicit equation), `special_case_of` |
| `[formulations.<key>]`, composed | `label`, `composition` (`outer`, `inner`, optional `bind`) | `output`, `citations`, `note`, `matches`, `keywords`, `special_case_of` |
| `[formulations.<key>]`, calling others | `label`, `expression`, `calls`, `fixed_units`, `output`, `inputs` | `coefficients`, `constants`, `domains`, `citations`, `note`, `matches`, `keywords`, `conditions`, `assumptions`, `root` (an implicit equation), `special_case_of` |
| `[formulations.<key>]`, a derivative | `label`, `derivative` (`of`, `with_respect_to`, optional `order`), `output` | `citations`, `note`, `matches`, `keywords`, `special_case_of` |
| `[assumptions.<key>]` | `label`, `category` (`regime`, `idealization`, `approximation`, `framework`), `definition`, `sources` (`reference`, optional `section`) | `implies`, `criterion`, `keywords`, `matches`, `equation` (the general equation it states) |
| `[general_equations.<key>]` | `label`, `equation`, `variables` (`identifier`, `kind`, `description`), `citations` | `note`, `keywords`, `matches`, `special_case_of` |
| `[constants.<key>]` | `identifier`, `value`, `unit`, `description`, `reference` | `nature`, `uncertainty`, `conditions`, `definition`, `constants`, `tolerance`, `note`, `matches` |
| `[kinds.<Name>]` | `label`, `specialization_of` (a QUDT kind, or a kind of the catalog in any family loaded) | `description`, `matches`, `scale_type` (`ratio`, `interval`), `cf_standard_names` (from the frozen CF subset, with a canonical unit of the kind's dimension), `units` (units of the parent's dimension it takes besides the parent's), `bounds` (`{ low, high, unit, criterion }`, the values its definition admits; with `infinite = true`, an infinite end is a value too, as the Obukhov length of a neutral atmosphere, where an infinite result is otherwise NaN) |
| `[notations.<key>]` | `label`, `symbols` (identifier to LaTeX) | `reference` |
| `[trade_terms.<key>]` | `term`, `language`, `meanings` | `matches` |
| `[scales.<key>]` | `label`, `kinds` (quantity kinds it applies to, and their specializations) | `reference_scale`, `unit`, `differences` (`[reference value, reference value - value]` pairs) or `conversion` (expression of `x`), `base` (the scale a table or a conversion leads to), `bounds` (of a conversion), `convertible`, `reference`, `symbol` (short name, `"ITS-90"`), `subscript` (marks a quantity on the scale in axis labels, `"90"`), `cf_standard_names` (from the frozen CF subset), `note` |
| `[relations.<key>]` | `kind` (`equivalent`, `approximates`, `proportional`), `subject`, `object` | `citation` (required for `approximates`; without it, the relation is computed by nomogram), `accuracy`, `at`, `bounds`, `given`, `scale`, `note` |
| `[cross_checks.<key>]` | `implementation`, `version`, `checked` (date), `cases` (`formulation`, `inputs`, `value`) | `url`, `note`; per case `call`, `rtol` |
| `[systems.<key>]` | `label`, `equations` (`formulation`) | `start` (first guess of each unknown; none for a system without a loop), `iterations`, `reference`, `note`; per equation `bind`, `outside` |

### Formulations

- **`output` and `inputs`** are variables: `identifier` (used in the
  expression), `kind` (a quantity kind), `unit` (a QUDT unit name, or
  one of the units QUDT lacks that the extraction script declares
  (`LOCAL_UNITS`: g/(kg K), `GM-PER-KiloGM-K`; mm⁶/m³, `MilliM6-PER-M3`;
  dBZ, `DeciBZ`; °/km, `DEG-PER-KiloM`; g/(m³ s), `GM-PER-M3-SEC`; MJ/(ha mm), `MegaJ-PER-HA-MilliM`;
  in/d, `IN-PER-DAY`; L/(s ha), `L-PER-SEC-HA`; m²/d, `M2-PER-DAY`; mm/(d K),
  `MilliM-PER-DAY-K`; kW/m, `KiloW-PER-M`; hPa⁻¹, `PER-HectoPA`; Mm⁻¹,
  `PER-MegaM`) and
  `description`. The unit must apply to the kind.
- **`fixed_units`**: `true` when the coefficients only hold in the
  declared units (most empirical fits, such as the Magnus form). Inputs
  are then converted to the declared unit and scale before evaluation;
  coefficients are never converted. `false` for a quantity equation,
  whose dimensional homogeneity is checked at load; the terms of a sum
  are in one unit, since the numbers are added (a pressure in Pa plus
  one in hPa is refused).
- **`coefficients`**: a number, or a table
  `{ value, unit, unit_basis, note }` when the unit or a remark matters.
  See [units of coefficients](#units-of-coefficients).
- **`constants`**: keys of `[constants]` entries (physical constants with
  their source, such as the gas constant of water vapour).
- **`domains`**: physical domains only: `bounds`, `at_most` or
  `at_least`, one at least; `bounds` are closed intervals per
  input identifier, in the input's unit, and of the output by its
  identifier, in its unit), and optionally `criterion` and `reference`.
  One end may be open, written `inf` (`{ z = [0, inf] }` for z ≥ 0);
  never both, a domain bounds at least one end. Bounds are closed, except
  at an end where the formula has no value, which `excluded` names
  (`"low"`, `"high"` or `"both"`): `bounds = { mu_0 = [0, 1] }` with
  `excluded = { mu_0 = "low" }` for a division by mu_0. Values within
  10⁻⁹ of that end, times the larger bound when it is above 1, are
  excluded with it. A bound on the output states its
  `criterion`. A domain stated by a source belongs to its citation; so
  does the regime it gives a function for (stable, z/L > 0, or unstable,
  z/L < 0), stated on the input the source writes it with (z/L, Ri, L). A physical domain takes no `tolerance`.
- **Relative bounds**: a domain may bound a variable by another variable
  of the formulation, an input or the output, in the same unit and on the
  same scale, those its citations state included (an output on none
  compares with an input on the reference scale). A bound involving the
  output is written on it: `at_most = { T_LC = "T_LM" }` (the threshold
  temperature of contrail formation never exceeds its maximum),
  `at_least` likewise, with or without `bounds`. They are closed and
  apply value by value, as any bound, under the same `basis`. A physical
  one on the output of an implicit equation does more, as a physical
  bound on that output does: it ends the interval its root is sought in,
  value by value, whatever the `basis` and `outside` of the evaluation.
  It chooses the root equation 11 of Schumann (1996) has below T_LM
  rather than the one above; a root exactly on that end, without a change
  of sign (T_LC = T_LM at U = 1, where the mixing line touches the
  saturation curve), is taken when the two members agree to the rounding
  there and the end lies in the interval searched. A composition keeps
  the relative bounds of its parts under the composed names, those naming
  an intermediate value being checked on the part; a closed-form inverse
  writes them on its output.
- **`citations`**: the sources that give the formula; see
  [citations](#citations).
- **Conventional scale** (VIM 1.29, such as the temperature scales
  ITS-90 and IPTS-68): a scale stated by a source goes in its citation.
  An input may carry a scale nomogram infers: `scale` (`its90`,
  `ipts68`) with `scale_basis` `inferred-from-date` (the scale in force
  at publication; weak, scales took years to be applied) or
  `inferred-from-numbers` (evidence given in the note). The scale must
  apply to the input's kind.
- **Spectral band**: a formulation that takes one kind in several bands,
  such as the red and the near infrared reflectances of a vegetation
  index, names the `band` of each input (`band = "red"`). The names are
  the common names of the STAC electro-optical extension
  (`nomogram.semantics.SPECTRAL_BANDS`: `blue`, `green`, `red`, `nir`,
  `swir16`, `swir22`...); the exact interval of a sensor is said in the
  citation. Two formulations of one form in other bands are two
  formulations; a value of one band feeds no input of another; an input
  or an output without band, as that of a calibration, holds in any.
  `compare` takes a value by kind and band (`"ReflectanceFactor:red"`),
  and the search finds a band by its name or its words
  (`input="near infrared"`).
- Every declared identifier must be used by the expression, and every
  identifier of the expression must be declared.

### The largest of several values

`max(a, b, ...)` takes two values or more, of the inputs as well as of
expressions of them: the visibility for aeronautical purposes is
`max(P, x)`, the greater of two ranges. The values are in one unit, 0 having every unit; loading
checks it, except with `fixed_units`, where the numbers are compared as
they are. The result is NaN where one of the values is. Unlike a
[piecewise definition](#piecewise-definitions), it compares inputs with
each other. LaTeX writes the values in an order that may not be that of the
expression. A formulation that holds `max` is evaluated, compared and
[examined for its monotonicity](approach.md); it is neither inverted,
differentiated nor integrated, and an implicit equation holds none.

### Piecewise definitions

A formula given by pieces, one expression per interval of an input, is
written with `piecewise((expression, condition), ...)`:

```toml
expression = "piecewise((0, T <= T_ice), (((T - T_ice) / (T_0 - T_ice)) ** 2, T_ice < T < T_0), (1, T >= T_0))"
```

- **A piecewise definition cuts the range of one input into intervals.**
  Each condition is a comparison (`<`, `<=`, `>`, `>=`) or two chained in
  one direction, bounding the same input for every branch; the bounds are
  numbers, coefficients or constants. No `and`, `or` or `True`: where no
  condition holds, the formulation gives NaN. Loading refuses intervals
  that overlap, are empty, or bound two inputs.
- **Conditions may compare several inputs** (`tau <= eps_M - eps_S`, an
  eclipse) in an explicit expression. Loading then does not check that
  they exclude one another: the first condition that holds gives the
  value, so their order matters. Each comparison reads an input, and
  joins two values of one unit; loading checks it, except with
  `fixed_units`, where the numbers are compared as they are. Such a
  formulation is not differentiated, nor its monotonicity proven.
- Conditions are kept as written (a last condition is not turned into
  "otherwise"), and are in the units and on the scale of the input, like
  the expression. Bounds take the unit of their input (T_ice in K when T
  is); in a quantity equation, a bound has a unit, so it is a coefficient
  with a declared unit or a constant, never a bare number, and every
  branch gives the same unit.
- The formula is rendered on one line, in a left brace
  (`\left\{0 \;\mathrm{if}\; T \leq T_{\mathrm{ice}},\; ...\right.`), the
  same string for LaTeX, Markdown and matplotlib's mathtext, which has no
  `cases` environment.
- In a composition, the conditions bound inputs of the composed
  formulation: a condition on a value an inner part computes is refused.
- **Inversion has a limit:** a piecewise definition is inverted branch by
  branch **only if each branch is strictly monotonic on its interval**
  (nomogram proves it, or checks it on samples), all in one direction,
  has a closed form, and the images of the intervals follow one another
  in their order without overlapping; the inverse is then
  piecewise too, its conditions being those images. A constant branch,
  such as the 0 and 1 of a mixed-phase fraction, has no inverse branch:
  its value has a whole interval of solutions. Otherwise the inverse is
  numerical: `solutions()` gives that interval, and `evaluate` NaN with
  a warning there (see
  [the approach](approach.md#6-derived-formulations-are-checked-both-ways)).
  Its terms (plateau, step back, solution set) are defined in
  [the rosetta](rosetta.md#monotonicity-and-inverses).

### Implicit equations

Some sources do not give their output explicitly: they write an equation
it solves, the output in both members or impossible to isolate. The VIM
calls it a measurement model, h(Y, X₁, …, Xₙ) = 0 (2.48, note 1). The
KEYPS formula (Businger et al. 1971, equation 7) is one:

```toml
[formulations.businger1971_keyps]
label = "Gradient function for momentum, KEYPS formula (Businger et al. 1971)"
expression = "Phi_M**4 - gamma_1 * zeta * Phi_M**3 == 1"
fixed_units = false
output = { identifier = "Phi_M", kind = "GradientFunctionForMomentum", unit = "UNITLESS", description = "Gradient function for momentum" }
inputs = [ { identifier = "zeta", kind = "StabilityParameter", unit = "UNITLESS", description = "Stability parameter z/L" } ]
coefficients = { gamma_1 = 9.0 }

[[formulations.businger1971_keyps.domains]]
bounds = { Phi_M = [0, inf] }
criterion = "The dimensionless wind shear (k z/u_*) dU/dz (equation 2) of a wind increasing with height, as in the observations the source fits."
```

- **The expression is an equation**: two members joined by one `==`,
  never chained nor inside a piecewise definition. The output's
  identifier is the unknown; it may appear in either member or both.
  Loading refuses an unknown that the difference of the members does not
  keep, and an unknown alone on one side, absent from the other: that is
  an explicit expression, written as such. A member may be 0, as the VIM
  writes the model (`h == 0`) and Long (1984) the GUST relations
  (`long1984_gust_heat`).
- **Units**: the members of a quantity equation have the same dimension,
  checked at load, a member 0 having every dimension, and the right one
  is converted to the unit of the left one; those of a numerical value
  equation are in the declared units.
- **The root is sought numerically**, for each set of inputs, where the
  physical domains on the output, its relative bounds (taken exactly)
  and the bounds of its kind allow (an open end is swept up to 10¹²
  times the scale of the other one; on a conventional scale other than
  the reference one, the bounds of the kind are carried onto it). The
  residual h = left − right is sampled, each change of sign narrowed to
  adjacent floating point numbers (Chandrupatla 1997: inverse quadratic
  interpolation where it is safe, halving otherwise), and a root kept
  only where the residual has fallen to a millionth of its value at the
  ends of the bracket (or, cut from a cell of the grid at its critical
  point, of that cell, where it is zero to the precision of the data or
  within twice its slope times the spacing of floats): across a jump
  between pieces it stays as large, at a pole it grows. Where h keeps
  its sign across a cell of the grid and its derivative in the unknown,
  which SymPy gives, changes sign, the critical point between is sought
  the same way: two roots lie on either side where h changes sign
  there. A point where h is zero to the precision of its data,
  |left − right| ≤ 8 ε size, is a root without a change of sign: at a
  finite end, a root, double where the critical point beside it, inside
  or beyond the end, extrapolated from the slope there, is such a point
  too, every root in the band around it then being that one; at a
  critical point, a double root; two roots whose middle is such a
  point, one root, double where it holds a critical point or two
  changes of sign (an end beside one crossing is otherwise a simple
  root, the other lying beyond the end). A residual zero to
  that precision over a whole stretch (identically 0, or over the whole
  interval searched, as when the search is narrower than the band where
  a double root holds to that precision) is no root. The size sums
  |p ∂h/∂p| over the inputs, coefficients and constants (0 where p is
  0), and the magnitudes of the terms of both members. One
  root, double or not, gives the value; none, several, such a stretch,
  or a residual undefined inside a bracket give NaN and a `RootWarning`
  that counts each case. The threshold temperature of contrail
  formation at liquid saturation (U = 1) is the double root on the end
  T_LM, exactly. Domains stated by sources apply to the root found, as
  to any result (`outside=`); where the inputs lie outside them, the
  root is not sought with `outside="nan"`, and `"raise"` raises first.
  The terms of this search (zero to the precision of the data, double
  root, stretch, critical point, kink, pole) are defined in
  [the rosetta](rosetta.md#roots-of-an-implicit-equation).
- **A physical domain on the output selects the root.** KEYPS has two
  real roots for every ζ, one negative: φm ≥ 0, the wind shear of a wind
  increasing with height, keeps the one the source means. Without such a
  domain, the caller narrows the interval, in the output's unit, with
  `search=` (`evaluate(zeta=..., search=(0, 10))`), which is not a
  validity domain: it narrows what the domains and the kind allow, never
  widens it, except the sweep of an open end. An explicit formulation
  refuses it.
- **A crossing selects one of several roots**: with
  `root = { crossing = "rising" }`, the equation gives the root where
  left − right, as it is written, goes from below zero to above as the
  unknown grows; with `"falling"`, from above to below. A double root,
  where it touches zero, is both. No root of that crossing, several, a
  residual zero over a stretch or undefined inside a bracket give NaN and
  a `RootWarning`. The crossing is read on the sign of the residual on
  either side of the root, clear of its rounding, rather than on its
  slope, which jumps at a kink and is zero at a triple root. Equations 13
  and 14 of Schumann (1996) give the points where the mixing line of a
  contrail, through the ambient air, crosses the saturation curves: the
  plume reaches saturation where the curve passes above the line (L1 over
  liquid water, I1 over ice, rising) and leaves it where the curve falls
  below (L2 and I2, falling)
  (`schumann1996_plume_water_saturation_onset_temperature`):

  ```toml
  root = { crossing = "rising" }
  ```

  *Why a crossing rather than a rank.* Roots counted from the bottom
  change number when one of them disappears: in ambient air
  supersaturated over liquid water, L2 no longer exists, and the first
  root is L1, a wrong value given without a word. The crossing belongs to
  the root itself, and says that it is absent. The same confusion is known
  in equations of state, where a liquid and a vapour density solve one
  equation: "there is no root for the phase of interest at the specified
  conditions (the only root is the wrong root)", write Topliss, Dimitrelis
  and Prausnitz (1986), who reject a root by the sign of the slope of the
  pressure there
  ([*Computational aspects of a non-cubic equation of state for
  phase-equilibrium calculations*](https://escholarship.org/uc/item/8zk06774),
  LBL-22470). Solvers of differential equations choose the zeros of an
  event the same way: the `direction` of SciPy's `solve_ivp` and of
  MATLAB's event functions.

  Between two neighbouring simple roots, a continuous residual keeps its
  sign, so that their crossings are opposite: a crossing is enough for two
  roots, not for the three of an S-shaped curve, two of which share it
  (narrow the interval by a domain), nor for two roots on either side of a
  pole. `root` is a table, so that another way of selecting a root may
  join it.

  The crossing enters the identity of the formulation (its signature): two
  entries of one equation with different crossings are no duplicates, and
  the signature of an entry without one stays as it was. In a system, such
  an equation is solved for that root as a function of its inputs, its
  derivatives −h_x/h_y there, so that Newton's method cannot reach another
  root ([Systems of equations](#systems-of-equations)); the starting
  values must be such that the root exists. `monotonicity` does not try
  it. Its rendering (`render`) says which root it gives.
- **Calls**: an implicit equation may call explicit formulations
  (`calls`, see [Formulations calling others](#formulations-calling-others))
  and pass its unknown in their arguments. Fairall et al. (1978) write
  the evaporation duct height Z\* = −(7.2 q\* − 1.3 T\*) / (α_T κ 0.125)
  φ_T(Z\*/L), the height inside the gradient function
  (`fairall1978_evaporation_duct_height`):

  ```toml
  expression = "z_s == -(c_q * q_s - c_T * T_s) / (alpha_T * kappa * c) * phi_T(zeta=z_s / L)"
  calls = { phi_T = "fairall1978_gradient_function_heat" }
  ```

  The root is sought on the equation where each call is replaced by the
  expression called (`equation_members`); the domains of a formulation
  called apply to the argument computed from the root, as for any call
  (`outside=`).
- **Rendering**: the two members joined by `=`, in the notation of each
  citation, their terms in the order SymPy prints them, each call kept
  as written (`written_members`).
- **Duplicates**: two entries of one equation, members swapped or the
  unknown named otherwise, are refused at load, as for explicit
  formulations. The crossing of the root is part of the equation where
  it is written, reversed when the members are swapped: an entry with a
  crossing is no duplicate of the same equation without one, even where
  it has one root only.
- **Limits**: one unknown, the output. An implicit equation is solved
  for its output, not inverted (`invert` refuses it); it is no part of
  a composition, a call or a branch, and takes no part in a relation of
  equivalence or proportionality.
  `compare`, `partial` and `compose` pass no `search=`: an implicit
  equation compared there needs its root selected by a physical domain,
  its kind or its crossing. Two critical points in one cell of the grid (a factor of
  10^(1/16) on the geometric grids, a 63rd of a finite interval on the
  linear one; its ends count, where the slope is exactly 0 at both)
  escape the search, as do two roots on either side of a pole in one
  cell: three roots in one cell come back as one, without a warning; a jump smaller than a millionth of the residual's change across
  its bracket is taken for a root; the size of the terms
  does not see a compensation buried under a function, such as the
  terms of an exponent, so that the criterion of a zero may miss a root
  of an end there by a few roundings. A root costs a few hundred
  evaluations of the members and of the derivative: some 60 µs a point
  for KEYPS on a laptop, two to three times a search of the changes of
  sign alone and over a thousand times an explicit form, which counts
  in a dense plot; the first evaluation compiles a derivative for each
  input, coefficient and constant (one to two seconds for IFS 3.25).
- `Formulation.implicit` tells an implicit equation, `equation_members`
  gives its two members, `written_members` the same with each call kept
  as written, `root_crossing` the crossing of its root;
  `search(implicit=True)` finds them, and the
  indicators count those whose unknown a physical domain, a relative
  bound or its kind bounds.

### Composed formulations

A formula is written once. When a source gives a formula built from
others, the entry says so instead of copying them: ITU-R P.453
equation 9 is its enhancement factor times the Buck (1996) equation.

```toml
[formulations.itu_r_p453_es_water]
label = "Saturation vapour pressure over water in moist air (ITU-R P.453)"
composition = { outer = "saturation_vapour_pressure_in_moist_air", inner = { EF = "itu_r_p453_ef_water", e_s = "buck1996" } }
output = { identifier = "e_ws", kind = "SaturationVapourPressureOverWaterInMoistAir", unit = "HectoPA", description = "Saturation vapour pressure over water in moist air" }

[[formulations.itu_r_p453_es_water.citations]]
reference = "itu_r_p453_14"
equation = "9"
notation = { C = "a", A = "b", B = "c", D = "d", e_ws = "e_s", p = "P" }

[[formulations.itu_r_p453_es_water.citations.domains]]
bounds = { t = [-40.0, 50.0] }
```

- **`composition`**: `outer` is the formulation evaluated last; `inner`
  gives, for some of its inputs, the formulation computing them. Each
  inner output must be of the input's kind or a specialization of it,
  in the same unit.
- **`bind`** (optional) renames inputs of inner formulations, for example
  `{ theta = "t" }`. A table under the identifier an inner formulation
  computes renames the inputs of that part only, so that one formulation
  may compute two inputs at different arguments, such as a potential
  temperature at two levels:
  `bind = { theta_1 = { T = "T_1", p = "p_1" }, theta_2 = { T = "T_2", p = "p_2" } }`.
  Inputs of the same identifier in several parts are one input: same
  kind and unit, and same scale, or the entry is refused. An input of a
  part may not bear the identifier another part computes, which would
  name two quantities: rename it with `bind`.
- **Conventional scales**: an inner output feeds an input on the same
  scale. A part on no scale at all, such as an interpolation or a
  definition, feeds an input on the reference scale, where nothing is
  converted: its inputs of a kind the scale applies to take that scale.
  On another scale it is refused, converting its inputs not converting
  what it computes. An input on no scale, met with the same input on the
  reference scale in another part, takes that scale; met with one on
  another scale, it is refused, its part receiving the converted value.
- The entry writes no `expression`, `fixed_units`, `inputs`,
  `coefficients`, `constants` nor `domains`: the inner expressions are
  substituted into the outer one, and the result is an ordinary
  formulation (LaTeX, inversion, units of coefficients, signature). It is
  fixed-units when a part is; a quantity equation then keeps its value
  in its output unit through a factor.
- Coefficients and constants are those of the parts; one identifier for
  two coefficients, or for two different constants, is refused. A part
  reached twice, directly and inside another part (the total molality of
  Dickson et al. 2007, in the exponent and in the osmotic coefficient),
  is one part: its coefficients count once.
- Units of coefficients are inferred on the composed expression, each
  inner part keeping the unit of its output: an intermediate quantity
  fixes the units of the coefficients around it.
- **Validity domains**: a composed formulation is never more permissive
  than the chain of its parts. At evaluation, the domains of each part
  apply to the values it receives and to the value it gives,
  intermediate values included: a bound on the vapour pressure an inner
  part computes is a bound on that part's inputs, whatever its shape.
  A value outside the domains of its part counts only where it is used: a
  piece of a [piecewise definition](#piecewise-definitions) that does
  without it, such as a flux of 0 with the Sun below the horizon, stands;
  where the condition itself has no value, neither has the result.
  One exception: a domain stated by a source of the composed formulation
  itself on its inputs (ITU-R P.453 for its equation 9) replaces the
  domains the sources of the parts state, since that source speaks of
  the composed formula; a bound it states on the output alone replaces
  nothing. Physical domains of the parts always apply.
  `python -m nomogram.catalog check` points out where such a stated
  domain goes beyond those stated for the parts: the disagreement is
  shown, never smoothed. Physical domains on inputs carried unchanged
  are also listed in `physical_domains`, as is a physical bound on the
  outer formulation's output, under the composed output's identifier; a
  bound on an inner output, an intermediate value, is not.
- **`output`** (optional) narrows the output to a specialization of the
  outer formulation's kind, in the same unit.
- A composition may use another one; a cycle is refused. Parts come from
  the family or the families it requires. A composition identical to a
  written formulation is refused, like any duplicate.
- The formulation's `derivation` records the method `"composition"`, the
  outer formulation and the parts; the legend of a single formula says
  what it is composed of.

### Composing or calling

Both write a formula once and reuse it; they answer different needs.

- A **composition** feeds the output of a formulation into an input of
  another: ITU-R P.453 multiplies the Buck (1996) saturation vapour
  pressure by its enhancement factor. Each inner formulation is
  evaluated once, at the inputs of the composed formulation, and its
  result takes the place of an input; the entry writes only the wiring
  (`outer`, `inner`, `bind`). `nomogram.comparison.compose` does the same
  at run time, for a chain the catalog does not hold.
- A **call** evaluates a formulation inside the expression of another,
  where the source writes it, as many times as the source does: WMO-No. 8
  takes the saturation vapour pressure at the dew point and at the air
  temperature, `e_w(t=t_d) / e_w(t=t)`. A composition evaluates each
  inner formulation once, and cannot do this.
- An **argument may be an expression** when the source evaluates a
  formulation at a point it computes: the profiles of the surface layer
  take their profile functions at a height over the Obukhov length,
  ψ_H(z_t/L), and the IFS at (z + z_0)/L and z_0/L. Without it, each
  such point would be an input of its own, a stability parameter per
  height, which the user would compute and keep consistent with the
  others, although the formula says how. With it, the dependence on L
  stays in the catalog, where it is checked (the unit of z_t/L, the
  domain of the profile function applied to its value) and shown as the
  source writes it.

Whatever an entry calls or composes, it is evaluated from its own
inputs: `written_expression` shows the calls as written,
`sympy_expression` the developed expression the computation uses.

### Formulations calling others

When a source evaluates one formula at several arguments, the entry calls
that formulation in its expression, as the source writes it. WMO-No. 8
equation 4.B.11 takes the saturation vapour pressure in moist air at the
dew point and at the air temperature:

```toml
[formulations.wmo_relative_humidity_from_dew_point]
label = "Relative humidity with respect to water, from the dew point, WMO Guide (CIMO)"
expression = "100 * e_w(p=p, t=t_d) / e_w(p=p, t=t)"
calls = { e_w = "wmo_es_water_moist_air" }
fixed_units = true
output = { identifier = "RH", kind = "RelativeHumidity", unit = "PERCENT", description = "Relative humidity with respect to water" }
inputs = [
  { identifier = "t_d", kind = "DewPointTemperature", unit = "DEG_C", description = "Dew point temperature" },
  { identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "Air temperature" },
  { identifier = "p", kind = "Pressure", unit = "HectoPA", description = "Pressure of moist air" },
]
```

- **`calls`** gives the formulations called, by the name the expression
  uses. That name is neither a function, `pi` nor `piecewise`, nor an
  identifier of the entry, and every formulation declared is called.
- **A call names its arguments** by the identifiers of the inputs of the
  formulation called, even when it has only one: `e_w(t=t_d)`. Every
  input is given once. An argument is an input of the entry, or an
  expression of its inputs, coefficients and constants, as a source
  writes a profile function of z/L: `psi_H(zeta=z_t / L)`. It calls no
  formulation, holds no condition nor piecewise definition, and is not a
  number alone, which would be folded into the formulation called (a
  value a source gives is a coefficient); it is kept as written,
  normalized (`z_t / L`). A call
  stands anywhere in the expression but in a `piecewise` definition,
  where the domains of the formulation called would hold in every
  branch: such an entry is defined by branches.
- **An input passed as such has the kind of the input it feeds, or a
  specialization of it**, in the same unit. A point at which a formula is
  evaluated is the exception: a dew or frost point, a wet- or ice-bulb
  temperature may feed a Celsius or a thermodynamic temperature, still in
  the same unit. A temperature difference never feeds a temperature.
- **An expression passed has exactly the unit of the input it feeds**:
  the same dimension, a factor of 1 and the same scale, in fixed units as
  in a quantity equation, since its value is passed as a number. A
  kilometre does not feed a metre, nor a kelvin a degree Celsius, and an
  expression computing with degrees Celsius is refused: it is written in
  kelvins, or the temperature is passed as an input. The units of the
  coefficients it uses are inferred from it. It takes the kind of the
  input it feeds, without an algebra of kinds. The
  expression is substituted for the input, with its parentheses, and a
  condition of the formulation called may then bound it (`z_t / L < 0`):
  the pieces of a formulation called are checked on it, before it is
  substituted.
- **An input takes the conventional scale of the inputs it feeds**. One
  that feeds inputs on two scales is refused, and so is one that states
  a scale other than that of the input it feeds. An input written in an
  expression feeds the scale of the input the expression is passed to,
  under the same rules. An input on a scale other than the reference
  takes an input of the entry, never an expression, which could not take
  that scale.
- **A result on another scale than the reference** (a dew point on
  IPTS-68) makes the entry state that scale for its own output, in its
  citation, so that evaluation converts the result back.
- **`fixed_units`** is written by the entry; it is `true` as soon as a
  formulation called holds only in its declared units.
- **Identifiers stay free.** nomogram renames for the computation:
  - the coefficients of each formulation called take their name as
    written, qualified by the formulation that defines them
    (`A__sonntag1990_magnus`), however it is reached (through a
    composition, branches or another call), so that those of two
    formulations never meet, and two calls of one formulation share them;
    what an identifier cannot hold in a key, such as the colon of a
    personal one, is coded there;
  - a constant keeps its identifier when it is the same constant
    everywhere; one of the same identifier but another constant (the
    epsilon of another source) takes a name qualified by its key
    (`epsilon__epsilon_ashrae2017`).

  The display keeps the name as written: in the equation, also of a
  composition whose part calls others, and in the legend, with its
  owner. `__` is kept for these names: an entry that calls others may
  not use it in its own identifiers. Elsewhere it marks a superscript, as
  SymPy reads it (`a__w` is written aʷ).
- **Units**: the expression is checked as written, each call a quantity
  in the unit of the output called and each argument in that of the input
  it feeds; the coefficients of a formulation called keep the units
  inferred where it is written. Developed, a call of a formulation in
  fixed units whose exponential holds the unit (Sonntag, in Pa) would read
  as a pure number beside the caller's own coefficients.
- **Validity domains**: those of each formulation called apply to the
  values each call receives (t_d and t above, each against −45 to 60 °C),
  the value of an expression passed included (z_t/L against the domain
  stated for the profile function). Those the entry states apply as
  well; they never replace them.
- **Nothing is removed.** A factor common to two calls (the enhancement
  factor above, the coefficient C of the Magnus form) may simplify away
  from the computation; the inputs written stay inputs (p above), and the
  coefficients stay listed.
- The expression shown is the one written, with its calls,
  `e_w(p, t_d)` or ψ_H(z_t/L); `Formulation.written_expression` holds it, with each call
  kept as an opaque function, and `sympy_expression` the developed one,
  for the computation. The `derivation` records the method `"calls"`,
  the first formulation called as its `source`, and each call with its
  formulation (two identical calls count once); the legend lists the
  calls.
- A formulation called may be composed, defined by branches, or call
  others itself; formulations calling each other, directly or not, are
  refused.
- A formulation calling others takes part in `uses` and `used_by`, its
  inputs in `search(input=...)` (a search for a dew point input finds
  it), and the coefficients it calls in `search(symbol=...)`, by the name
  they are written with. An input fed by an expression is not one of its
  inputs: a search for a stability parameter input does not find an entry
  that passes z_t/L, but `uses` links it to the profile function.

### Derivatives

An entry may be the derivative of an explicit formulation with respect
to one of its inputs: the slope of a saturation vapour pressure curve,
de_s/dT, which the maximum threshold temperature of contrail formation
equates to the slope of a mixing line, or the vertical gradient of a temperature
profile.

```toml
[formulations.profile_gradient]
label = "Vertical gradient of the temperature profile"
derivative = { of = "profile", with_respect_to = "H" }    # order = 1 by default
output = { identifier = "dT", kind = "TemperatureGradient", unit = "K-PER-M", description = "dT/dH" }
```

- **What it takes from its source**: its inputs, with their units and
  scales, even one the differentiation removes, and the coefficients and
  constants its expression still uses, under their names. An entry gives
  no expression, inputs, coefficients, constants nor domains.
- **Its expression** is the closed form SymPy's `diff` gives, without
  further simplification; its LaTeX derives from it, in any notation. A
  source defined by pieces is differentiated piece by piece, under the
  same conditions; a piecewise definition inside an expression, and an
  implicit equation, are refused.
- **Its output** is given: no rule derives a quantity kind from those of
  the source. Its unit has the dimension of the source's output divided
  by that of the input, to the order (a second derivative of a height
  with respect to a distance is in m⁻¹). For a source that holds only in
  its units, it is that unit itself, nothing being converted: hPa/K for
  a saturation vapour pressure in hPa of a temperature in kelvins, and a
  height in km gives K/km, never K/m.
- **Domains**: the source is its part. Its domains, physical and stated,
  and the bounds of its kinds, apply to the values the derivative
  receives, as for a composition; none is added.
- **Provenance**: without a citation of its own, a derivative is derived
  by nomogram (`Derivation` method `"differentiation"`, with the input
  and the order); a source that prints the derivative may be cited.
- **It can be called and composed** like any explicit formulation: an
  implicit equation may set a derivative equal to an input,
  `dT(H=H) == g`, and solve for the height. `nomogram.differentiation.derivative`
  gives the same derivative of any formulation, on demand.
- A search finds a derivative by its kind, by `provenance="derived"`,
  and from its source: `used_by("formulations.profile")` lists it.

### Definitions, identities and derived formulations

A formulation may be a definition, true by definition, or an identity,
an exact consequence of definitions, rather than a fit or a model. It
says so with `nature`, and is cited, as any formulation, to a text that
prints it:

```toml
[formulations.latent_heat_fusion_identity]
label = "Specific latent heat of fusion, as that of sublimation minus that of vaporization"
nature = "identity"
expression = "L_s - L_v"
fixed_units = false
conditions = "Both latent heats at the same temperature, the specific enthalpy of each phase depending on temperature only (Bechtold, equation 39)."
...
[[formulations.latent_heat_fusion_identity.citations]]
reference = "bechtold2015"
equation = "40"
```

- **`nature`**: `"definition"` or `"identity"`; absent for a formula a
  source fits or models. A definition or an identity has no empirical
  coefficient and no domain stated by a source. It is a quantity
  equation, or a numerical value equation when its source prints it so
  (the relative humidity of WMO-No. 8, 100 e'/e'_w in %).
- **`conditions`**: under which it holds, as stated (the same
  temperature); a written formulation or one calling others may have
  them, a composition or a formulation by branches does not. The legend
  shows them.
- **Derived by nomogram**: a composition, a formulation by branches, one
  calling others or a derivative, without a citation of its own, is
  derived by nomogram from formulations that are cited. The latent heat of fusion of
  the IFS, which the IFS does not print, is the identity above composed
  with its latent heats of sublimation and vaporization:

  ```toml
  [formulations.ecmwf_ifs_latent_heat_fusion]
  label = "Specific latent heat of fusion, linear in temperature, from the latent heats of the ECMWF IFS"
  composition = { outer = "latent_heat_fusion_identity", inner = { L_s = "ecmwf_ifs_latent_heat_sublimation", L_v = "ecmwf_ifs_latent_heat_vaporization" } }
  ```

  Its provenance is its derivation, never a citation:
  `Formulation.derived` is true, the legend says that no source prints
  it, and the indicators count such formulations. Cite a printed source
  whenever one gives the formula; derive only when none does.
- `search(nature="identity")` finds the identities,
  `search(provenance="derived")` the formulations derived by nomogram,
  `search(provenance="cited")` those a source gives.

### Assumptions

A formula holds under assumptions its source does not always state: an
ideal gas, constant specific heats, the saturation vapour pressure of
pure water rather than of moist air, a former Kelvin temperature. They
are written, never turned into a validity domain without a criterion:

```toml
[formulations.mass_concentration_ideal_gas]
...
assumptions = [
  { text = "Water vapour is an ideal gas: rho_v = e / (R_v T).", names = ["ideal_gas"], status = "deduced" },
]

[[formulations.ecmwf_ifs_latent_heat_vaporization.citations]]
reference = "ecmwf_ifs_cy49r1"
assumptions = [
  { text = "The specific heat of liquid water is taken as constant, its value holding at the triple point (section 12.5, p. 246).", names = ["constant_condensate_specific_heat"] },
]
```

- An assumption the source states belongs to its citation, as a text, or
  as a table of a `text` and the `names` it amounts to: its status is
  *stated*. The text keeps the words and the page of the source.
- Any other goes on the formulation, with its `status`:
  `"stated-by-other"` (stated about the formula by another source, whose
  `reference` is given), `"deduced"` (from the form of the formula, its
  coefficients or its kinds) or `"suspected"` (to be checked). Only a
  deduced assumption with a name may leave out its `text`.
- `Formulation.assumptions` gives them all, stated first, then those of
  the parts and branches of a formulation built from others, which holds
  under them too, each once; the legend lists them with their status;
  `search(assumption="ideal_gas")` finds the formulations that assume an
  ideal gas, whatever the words of their sources. A
  closed-form inverse and a derived profile function hold under those of
  their source; a numerical inverse gives that source
  (`NumericalInverse.source`). The source an assumption refers to is linked to the
  formulation (`uses`, `used_by`) and found by `search(source=...)`.
- **A source rarely restates the assumptions and approximations that
  are classical in the trade it addresses**: in meteorology, an
  approximate formula may hold only over a range of pressure the source
  does not give, for a vapour pressure small beside the pressure
  (e ≪ p), or near the surface. Look for these whenever a formula is
  entered, and write them with their status.
- **When an assumption makes a formula approximate, its deviation is
  measured, never guessed**: by a relation `approximates` to the
  formulation it approximates, when a source states the deviation
  ([Relations](#relations)); otherwise by a comparison that nomogram
  computes (`nomogram.comparison.compare`), which is an observation and
  which a documentation page may show. Neither becomes a validity
  domain.
- No assumption declared does not mean none.

An assumption several formulations share has a **name**, an entry of its
own:

```toml
[assumptions.isothermal_layer]
label = "Isothermal layer"
category = "idealization"
definition = "The temperature of the layer (kinetic, molecular-scale or virtual, as the text says) does not change with height."
sources = [{ reference = "ussa1976", section = "p. 10, equations 25 and 26" }]
implies = ["constant_lapse_rate"]
keywords = ["constant temperature"]
```

- `category` says what kind of statement it makes: a *regime*, true or
  false on a given day (no phase change); an *idealization*, an object
  replaced by a simpler one (an ideal gas); an *approximation*, a term
  left out or replaced (the volume of the condensate); a *framework*,
  several of them that go together.
- `definition` is written by nomogram: which object, which quantity,
  where in the formula. `sources` gives where its statement was read, at
  least one.
- `implies` names those that hold wherever it holds, without any further
  assumption; a search finds a formulation under them too. An assumption
  is not named beside one that implies it, here or in one assumption of
  a formulation; two sources may each state their own.
- A formulation inherits the assumptions of those it calls: one of them
  may bear on a quantity it does not use, such as the humidity in a
  formula of the temperature alone.
- `criterion` says where it stops holding, with its source: a remark,
  never a check. A bound the source of a formula states on one of its
  inputs is a validity domain.
- **A name enters when three formulations declare it themselves** and a
  source that states it was read; until then, a text is enough. It goes
  in the lowest family that all of them load; `regional_fit`, which
  belongs to no field, stays in `core`.
- **To choose a name**: a bound on an input is a domain; a value agreed
  on is a scale, a constant or a coefficient; the origin of a formula goes
  in its citation or its note. None of these is an assumption; using a
  formula away from the place of its data is one, `regional_fit`, whose
  text names the place. Otherwise, take the name
  whose definition the text implies, and the strongest one if one
  implies another; failing that, the text alone. "Neglected here" does
  not imply "nil everywhere".

### General equations

A formula of the catalog often comes from a more general relation, written
with derivatives: the hydrostatic equation, the Clausius-Clapeyron
equation, the gradients of the surface layer, the transfer of radiation,
the laws of Fourier and of Darcy, the geostrophic balance.
Such a relation gives no value from inputs, so it is not a formulation. It
is written once, in a section of its own, and the formulas refer to it:

```toml
[general_equations.beam_attenuation]
label = "Attenuation of a beam"
equation = "derivative(F, x) == -sigma * F"
variables = [
  { identifier = "F", kind = "Irradiance", description = "Flux of the beam through a unit area" },
  { identifier = "x", kind = "Length", description = "Distance along the beam" },
  { identifier = "sigma", kind = "AttenuationCoefficient", description = "Extinction coefficient of the medium" },
]
citations = [{ reference = "wmo2024", equation = "9.2" }]

[formulations.exponential_light_fraction_at_depth]
...
special_case_of = [
  { equation = "beam_attenuation", exact = true, conditions = "an attenuation coefficient constant with depth" },
]
```

- `equation` is written as an implicit equation, `left == right`, with two
  operators that exist only here: `derivative(f, x)` and
  `partial_derivative(f, x)`, where `x` is a variable of the equation. They
  stay as written: nothing is differentiated. Integrals are written as the
  derivative they undo; a divergence or a curl would need vectors, and has
  no operator. A balance that holds for every horizontal axis is written
  once, for one axis, and its variables say how the components lie to it:
  `geostrophic_balance` gives the two components of the current.
- **An equation without any of them is refused**: a relation between
  quantities alone is a formulation, possibly implicit.
- `variables` have a quantity kind and no unit. Both members, and every
  sum, must have one dimension, checked from the kinds when the catalog is
  loaded. A quantity on an interval scale, such as an altitude or a Celsius
  temperature, may stand only alone, as the function or the variable of a
  derivative.
- `citations` take `reference`, `equation`, `notation`, `note` and
  `assumptions`; an equation that gives no value has no domain nor
  accuracy. One source at least, read.
- A general equation is displayed (`latex`, `markdown`), searched and
  linked. It is never evaluated, solved nor plotted.

`special_case_of`, on a formulation or on another general equation, gives
for each equation it comes from:

- `conditions`: what it supposes beyond the equation;
- `exact`: `true` when it follows exactly under these conditions, `false`
  when it approximates what follows (a truncated series, rounded
  coefficients, a term left out at a boundary);
- `reference`: the source that derives the one from the other. Without it,
  nomogram deduced the link.

**Every link has its computation in the tests**
(`tests/test_general_equations.py`): the formula is put back into the
equation, with the derivatives SymPy gives. For an approximate link, this
check covers what the formula keeps, and another one measures what it leaves
out, against the exact solution. A general equation enters when three
formulas of the catalog come from it, in the lowest family that all of them
load. A formulation made of others does not inherit the links of its parts.

Coming from an equation is not supposing it: a formula may need a
hydrostatic atmosphere without integrating the hydrostatic equation. A
named assumption that states an equation gives its key (`equation =
"hydrostatic"`), and two methods keep the two apart:
`Catalog.special_cases_of("hydrostatic")` gives the formulations that come
from it, `Catalog.formulations_supposing("hydrostatic")` those that suppose
it.

### Formulations by branches

When the pieces of a [piecewise definition](#piecewise-definitions) are
formulations that make sense alone, with their own sources, validity
domains and accuracy, the formulation refers to them instead of copying
their expressions:

```toml
[formulations.psychrolib_saturation_pressure]
label = "Saturation pressure of water vapour over ice, then over water"
branches = [
  { formulation = "hyland_wexler1983_ice", where = "T <= 273.16" },
  { formulation = "hyland_wexler1983", where = "T > 273.16" },
]
output = { identifier = "p_ws", kind = "VapourPressure", unit = "PA", description = "Saturation pressure" }
```

- **`branches`**: at least two `{ formulation, where }` tables; `where` is
  the condition of a piecewise definition, an interval of one input, the
  same for every branch. The expression is the piecewise definition the
  branches make, written by the catalog; `expression`, `inputs`,
  `coefficients`, `constants`, `domains` and `fixed_units` come from the
  branches and are not written.
- **`output`** is required: its kind is that of every branch or one they
  specialize (over ice, over water: a vapour pressure), in their unit.
  Branches give values on one scale, and are all numerical value
  equations or all quantity equations.
- Inputs are shared by identifier, alike in kind, unit and scale.
  Coefficients and constants are gathered; one formulation may serve two
  branches, but two formulations may not give a coefficient the same name.
- **Validity domains**: those of each branch apply where its condition
  holds, to its inputs and to its output. A domain stated by a source of
  the formulation on its inputs replaces those the sources of the
  branches state, as for a composition; physical domains of the branches
  always apply.
- The formulation's `derivation` records the method `"branches"` and the
  formulation used under each condition; the legend of a single formula
  lists them. `uses` and `used_by` link the formulation and its branches.

### Citations

A formula is written once; each source that gives it is a citation, a
table of `[[formulations.<key>.citations]]`, with what that source
states:

- `reference` (required): key of a `[references]` entry;
- `equation`: the equation number in the source, as printed;
- `notation`: the symbols the source uses, coefficients included, as a
  table identifier to LaTeX (`{ C = "a", A = "b" }`), or the key of a
  `[notations]` convention (`"wmo"`). The marks a source puts on a symbol
  are kept: the bar of a mean and the overline of a mean of a product,
  which sources of turbulence write to tell a mean from a fluctuation,
  the hat of an estimate, a calligraphic letter (`L = '\mathcal{L}'`).
  When nomogram cannot print a mark yet, the notation goes without it,
  the `note` of the citation names the mark the source writes, and an
  issue asks for its support: a notation may use only the LaTeX
  commands common to MathJax, KaTeX and matplotlib's mathtext
  ([Which LaTeX](display.md#which-latex)), which the loader checks. A
  symbol is printed as given: one that adds or subtracts is written in
  parentheses, so that a product or a power keeps it whole
  (`U = '\left(\bar{u} - u_s\right)'`). A note, in plain text, writes the
  marks `u-bar` and `overline(w'theta')`;
- `units`: units the source states for coefficients
  (`{ T_c = "K", p_c = "PA" }`);
- `scales`: conventional scales the source states for inputs
  (`{ T = "its90" }`);
- `accuracy`: the accuracy the source claims, as stated;
- `assumptions`: the assumptions the source states for the formula,
  texts or tables of a `text` and its `names` (see
  [assumptions](#assumptions));
- `note`;
- `domains`: validity domains the source states, as
  `[[formulations.<key>.citations.domains]]` tables with `bounds`,
  `at_most` or `at_least`, and `criterion`, and optionally `tolerance`: how far beyond an end a value
  is still inside, per bounded identifier, one number for both ends or
  `[low, high]`, in the variable's unit and taken as a difference. It is
  the maximum deviation of that variable the source states, never a
  standard deviation nor a guess from the printed digits, and the
  criterion says it: a fit reproducing the formulation it inverts within
  0.1 mK over a range, `tolerance = { T_f = 0.0001 }`, may land that much
  beyond the ends of that range and still be inside. An infinite end
  takes none.

A source cited for a domain or a unit must be one of the citations: the
link is never implicit. **By default, domains of different citations
combine by union** (a value is inside if one source says so); the
domains of one citation apply together. Physical domains combine with no
citation and always apply: with the stated ones by default
(`basis="all"`), alone with `basis="physical"`. Bounds on the output combine apart from those on the inputs: the
union runs on the inputs over the citations that bound them, and on the
output over those that bound it, and a value is outside if either
places it there. A source that only bounds the output thus never widens
the inputs another bounds.

**A bound on the output says where the source vouches for its results,
never what to do beyond.** Paulus (1989, NOSC TD 1596) bounds the
evaporation duct height from 0 to 40 m (Table 1): a height of 52 m is
outside, NaN by default, computed with `outside="warn"` or `"ignore"`,
and the step of its algorithm that limits the height to 40 m stays a
step, which no domain performs. A formulation inverted carries the
domain of the input it solves for onto its output (see
[the approach](approach.md)).

### Conventional scales

A conventional reference scale (VIM 1.29) is a quantity-value scale
defined by formal agreement; the international temperature scales are
the first examples. Each applies to quantity kinds (`kinds`) and to
their specializations, never to a difference; each kind has one
reference scale, specializations included, on which inputs are taken and
results given (`its90` for temperatures). Another scale of the same kinds names its
reference (`reference_scale`) and gives the conversion as a table of
`[reference value, reference value - value]` pairs, in a declared
`unit`, values increasing; with a `base`, a table gives
`[base value, base value - value]` pairs and holds over its range, as
IPTS-48 does by the table of Douglas (1969) to IPTS-68, then ITS-90:

```toml
[scales.ipts68]
label = "International Practical Temperature Scale of 1968 (IPTS-68)"
kinds = ["ThermodynamicTemperature", "CelsiusTemperature", "DewPointTemperature"]
reference_scale = "its90"
unit = "DEG_C"
differences = [[-190.0, 0.008], [-180.0, 0.008]]   # extract of Table 6 of the ITS-90 text
```

A conversion may instead be an expression of `x`, the value on the
scale, giving the value on its `base` (the reference scale by default),
both in `unit`; `bounds` give the values where it holds (NaN beyond),
and a chain holds where each of its steps does. Chains end on the
reference scale, and each relation is written once:

```toml
[scales.pss78]
label = "Practical Salinity Scale 1978 (PSS-78)"
kinds = ["SeaWaterSalinity"]
reference_scale = "reference_salinity2008"
unit = "UNITLESS"                       # S_P is a number: S_P = 35
conversion = "35.16504 / 35 * x / 1000" # TEOS-10 eq. 2.4.1, S_R in 1
bounds = [2.0, 42.0]                    # the limits of PSS-78
cf_standard_names = [{ name = "sea_water_practical_salinity", relation = "close", verified = 2026-10-26 }]

[scales.cox1967]
label = "Cox salinity (JPOTS 1966, S = 1.80655 Cl)"
kinds = ["SeaWaterSalinity"]
reference_scale = "reference_salinity2008"
unit = "PERMILLE"
conversion = "35.16504 / 35 * x"       # TEOS-10 A.4, no bounds

[scales.knudsen1901]
label = "Knudsen salinity (Knudsen 1901, S = 0.030 + 1.805 Cl)"
kinds = ["SeaWaterSalinity"]
reference_scale = "reference_salinity2008"
base = "cox1967"                        # Knudsen, then Cox, then S_R
unit = "PERMILLE"
conversion = "(x - 0.03) * 1.80655 / 1.805"
note = "Derived; sources disagree (TEOS-10 A.4, Lewis and Perkin 1981)."
```

- The inverse comes from SymPy when it is unique, and otherwise by
  fixed-point iteration (conversions are close to the identity).
- A scale whose conversion needs data nomogram does not hold declares
  `convertible = false` (Absolute Salinity: its anomaly depends on the
  location); a formulation on it is evaluated with `scale="ignore"`,
  values as given, and refuses a conversion otherwise.
- Several conversions may join the same two scales: IPTS-68 by the table
  of the ITS-90 text (`ipts68`) or by the linear relation of Saunders
  (1990) that oceanographic algorithms take (`ipts68_saunders1990`).
- `symbol` and `subscript` name the scale in axis labels; CF standard
  names (`cf_standard_names`, checked against the frozen CF subset, where
  the extraction script lists them in `SCALE_CF_NAMES`) and the `note`
  (disagreements between sources) are searchable.
- A composition checks that an inner output and the outer input share
  their scale, and a composed formulation keeps the scale of the outer
  output; an inverse takes its input on the scale of the source's
  output.
- A citation may state the scale of the output too
  (`scales = { S = "knudsen1901" }`): the result is converted back to the
  reference scale. A scale declared on the output of an entry defined by
  branches is the one its branches give.
- A scale of numbers (unit `UNITLESS`, Practical Salinity) takes inputs
  without unit: S_P = 35 is no ratio, and 35 per mille would read it a
  thousand times too large.

### Quantity kinds and units

Kinds and units come from the bundled QUDT subset (see
[rosetta.md](rosetta.md)): kinds such as `ThermodynamicTemperature`,
`CelsiusTemperature`, `RelativeHumidity`, `VapourPressure`,
`MassConcentrationOfWaterVapour`; units such as `K`, `DEG_C`, `PA`,
`HectoPA`, `GM-PER-M3`, `PERCENT`, and for radio refractivity
`RefractiveIndex`, `DimensionlessRatio` (units `UNITLESS`, `PERCENT`,
`PPM`), `Height` (above the surface) and `Altitude` (above the geoid),
both in `M` or `KiloM`. An altitude and a height never feed each other:
a height above the surface is h = z - z_s (`height_above_surface`), with
the altitude z_s of the surface given by the user (a terrain model is
outside nomogram). The vertical coordinates (geopotential height,
pressure altitude, ellipsoidal height...) and their kinds are described
in [vertical.md](vertical.md). A kind missing from QUDT can be
declared in `[kinds]` as a specialization of a QUDT kind; it takes the
scale type of its parent unless `scale_type` says otherwise (a quantity
with a conventional origin is on an interval scale even under a
ratio-scale parent; it is then never a difference). Its CF standard
names, when CF has an equivalent, come from the frozen CF subset, where
the extraction script keeps them (`LOCAL_KIND_CF_NAMES`); a search by a
CF name finds the kind and the formulations that compute it, and
`input=` those that take it as input. A kind of the catalog takes the
units of its parent, and those its `units` add, of the same dimension:
the scales of specific humidity of the surface layer, signed, sit under
`DimensionlessRatio` and take g/kg and kg/kg, which a mass ratio, never
negative, would refuse them. The kind links to the units it adds, so that
`search(unit="g/kg", section="kinds")` and `used_by("units.GM-PER-KiloGM")`
find it.

**The values a kind admits by its definition** bound every variable of
that kind, by default: no temperature below 0 K, no negative vapour
pressure, no mass fraction above 1. QUDT states none; nomogram declares
them, each with its criterion, in the extraction script for the kinds of
QUDT and in `bounds` for its own:

```toml
bounds = { low = 0, high = inf, unit = "M", criterion = "A height above the sea surface, never negative; where there is no duct, there is no height (NaN), not 0." }
```

- A kind takes the bounds of the nearest kind it specializes that has
  some (`Catalog.bounds_of`), and may narrow them, never widen them (a
  specific humidity, from 0 to 1, under a mass ratio, never negative);
  a kind of differences takes none: a temperature difference
  specializes the temperature in QUDT.
- They are converted to the unit of each variable (0 K is −273.15 °C,
  1 is 1000 g/kg, ±90° is ±π/2 rad), and apply to inputs and output
  whatever `basis`, as an evaluation outside its domains does: NaN by
  default, computed with `outside="warn"` or `"ignore"`. They apply to
  the values each part of a composition or branch receives and gives,
  even where a domain stated for the composition replaces the domains
  of its parts. A value on a conventional scale other than the reference
  one is carried to the reference scale before it is compared (a
  Practical Salinity of 35 is no mass fraction, its Reference Salinity
  is); beyond the conversion, it is compared as it is, which bounds
  holding on every scale (0 K) do rightly. A numerical inverse applies
  the bounds of its own variables, as a closed form does.
- A signed quantity has none (a component of the wind, a gradient, a
  scale of the surface layer), nor a general kind
  whose values may be negative in some medium: the pressure (a liquid
  under tension), the latent heat of fusion (helium 3 below 0.3 K), the
  height and the altitude (below their reference), a plane angle (which
  counts turns), where only the angles bounded by their definition have
  bounds: the geodetic latitude, from −90 to 90 degrees, or a zenith
  angle, from 0 to 180. The spectral radiance and the reflectance factor
  have none either: the offset of a sensor is often a negative radiance,
  and a reflectance factor retrieved from a measurement carries its
  error, which can make it negative over a dark surface. The other
  radiant quantities are bounded: the offset of an instrument is corrected
  before its measurement is given to a formulation. 100 % is no bound of a relative humidity:
  supersaturation exists; a model without it bounds its own formulations.

CF standard names are links to an external vocabulary, like Wikidata
items: each carries its SKOS relation and the date it was checked, and
becomes an `ExternalMatch` whose target is the name in the NERC
Vocabulary Server (`nomogram.semantics.CF_NAMESPACE`, which publishes the
CF table as SKOS concepts). `QuantityKind.cf_standard_names` and
`ConventionalScale.cf_standard_names` give the names alone.

```toml
cf_standard_names = [{ name = "virtual_temperature", relation = "exact", verified = 2026-10-26 }]
```

- `relation` is `exact`, `close`, `broad` or `narrow`, read from the
  catalog's object to the CF name: `air_temperature` is *narrow* for the
  thermodynamic temperature (the temperature of air only), a CF salinity
  name is *close* for a salinity scale (it names the quantity on the
  scale). A CF name that names a medium (`_in_air`, `air_`,
  `atmosphere_`, `sea_water_`, `ocean_`) is *narrow* for a kind neutral
  as to the medium (`air_potential_temperature` for
  `PotentialTemperature`), *exact* only for a kind that names the same
  medium.
- A bare name, as format 2 writes it (`cf_standard_names =
  ["virtual_temperature"]`), is read as an exact match, checked on the
  date the frozen CF subset was extracted. A missing
QUDT kind or unit is added to the extraction script
(`scripts/extract_semantics.py`), which is a code contribution.

### Specializations, siblings and trade terms

One rule keeps the kinds consistent over time, whoever adds them:

- **A kind specializes another only when every value of it can feed
  every input of the other.** A dew point is a temperature; a relative
  humidity over ice is not a relative humidity over water. Where QUDT
  makes a kind the specialization of one whose inputs its values would
  only approximate, nomogram keeps the taxonomy and declares that the kind
  does not feed the other (`never_feeds`): a pressure altitude, the
  geopotential height of the standard atmosphere, feeds no geopotential
  height input, which may be of the actual atmosphere.
- **A quantity that only resembles another gets a sibling kind** under
  their nearest common parent, so that neither feeds the other. It may
  share the name, the dimension or the unit, and differ by its
  reference, its sign, its instrument or its definition. Examples:
  - `FrostPointTemperature` and `DewPointTemperature`;
  - `RelativeHumidityWithRespectToIce` and `RelativeHumidity`;
  - `DensityOfDryAir` and `DensityOfMoistAir`;
  - `PsychrometerWetBulbTemperature` and `WetBulbTemperature`;
  - `LapseRate` and `VerticalTemperatureGradient`;
  - `AltimetricAltitude` and `Altitude`.
- **A kind is neutral as to the medium**, as QUDT's are: a potential
  temperature, a friction velocity, an Obukhov length are those of a
  fluid, air or sea water. A kind names its medium only when the medium
  is part of the quantity (`DensityOfMoistAir`, `SeaWaterSalinity`,
  `SurfaceAirPressure`, a lapse rate of air temperature, the roughness
  length for humidity) or when a formula must not receive the value of
  another medium, as above. The medium a formula holds for, air when it
  takes the gas constant of dry air, belongs to the formulation, not to
  the kind it computes.
- **Two siblings that a definition relates get a formulation of that
  definition, cited**, through which compositions pass: a lapse rate
  feeds a vertical temperature gradient input only through
  `vertical_temperature_gradient_definition` (dT/dz = −Γ, CF), never
  directly. A source keeps its own form: Bechtold prints his dry
  adiabatic lapse rate as dT/dz (equation 38), and the lapse rate comes
  through the definition.
- **A trade term is a label, never a kind** (`[trade_terms.<key>]`).
  Each of its meanings names a community, a kind, a definition and
  sources.
- **A meaning points to the quantity its source defines**, read in the
  source with its own notes and guidance material, never to a kind that
  only shares the term. SERA's guidance material makes the altitude of
  aviation altimetric: its kind is `AltimetricAltitude`, not `Altitude`.
  When no kind of QUDT or of the catalog is that quantity, the catalog
  defines one, a sibling of the look-alikes, rather than pointing to the
  nearest.
- **The definition follows the source and keeps its qualifiers**
  (altimetric, thermodynamic, with respect to ice), with the article or
  equation it comes from.
- **A symbol does not tell the quantity.** When a source writes a
  symbol (T, T\*, q\*) without saying which quantity it stands for (a
  temperature or a potential temperature, a specific humidity or a
  mixing ratio), the kind follows what the source's text, units and
  equations give, and a note says that the source is not explicit. The
  earlier source it takes its formulas from is read, and the note
  records what that source says. Look-alike quantities get sibling
  kinds: the temperature scales of similarity theory written T\*, θ\* or
  θv\* never feed one another, and each citation keeps its own notation.

`search` finds a trade term by its term, and every meaning names its
kind ([search.md](search.md)); [rosetta.md](rosetta.md#ambiguous-trade-terms)
lists the ambiguous terms.

### Physical constants

A constant is one value from one source: two sources giving different
values make two entries (`epsilon_ashrae2017`, `epsilon_ecmwf_ifs`), and a
formulation lists the one it uses.

```toml
[constants.R_v_iapws95]
identifier = "R_v"
value = 461.51805
unit = "J-PER-KiloGM-K"
description = "Specific gas constant of water vapour"
reference = "iapws95"
nature = "conventional"
```

- `nature` says how the value is known; every constant of the bundled
  catalog states it:
  - `exact`: fixed by definition, without uncertainty, as the defining
    constants of the SI (SI Brochure, 2.2) and the constants derived from
    them alone (QUDT `exactConstant`, CODATA "exact");
  - `conventional`: attributed by agreement for a given purpose (VIM
    2.12), such as the standard acceleration of free fall, or a value a
    source adopts for its formulas;
  - `measured`: a measurement result (VIM 2.10), such as a CODATA value.
- `uncertainty` is the standard uncertainty the source gives, in the unit
  of the constant; an exact constant has none.
- `conditions` says what the value depends on, if anything (a latent
  heat at 0 degC).
- `value` is a number, or decimal text when trailing zeros are
  significant: `value = "287.0500"` keeps the digits the source prints,
  which a number loses whatever its notation (`287.0500` and
  `2.870500e2` are both read as 287.05).

A constant the source defines by a formula of other constants carries
that formula; the value used stays the one printed, and the catalog
checks that the two agree:

```toml
[constants.epsilon_ecmwf_ifs]
identifier = "epsilon"
value = 0.621981
unit = "UNITLESS"
description = "Ratio of the molar masses of water and dry air, R_d / R_v of the ECMWF IFS"
reference = "ecmwf_ifs_cy49r1"
nature = "conventional"
definition = "R_d / R_v"
constants = ["R_d_ecmwf_ifs", "R_v_ecmwf_ifs"]
```

- `definition` uses the identifiers of the constants listed in
  `constants`, each one used, and gives the unit of the constant.
- The formula is evaluated exactly (pi exact) on the values the
  components print, and on their unrounded values (the definition of a
  component that has one), since a source may derive a constant from
  either: the ECMWF IFS derives R_d = R / M_d from the unrounded
  R = N k, then c_pd = 7/2 R_d from the printed R_d. The printed value
  agrees with one of the two results: within the uncertainty the source
  gives; as a truncation for an exact constant (less than one unit of its
  last digit below: CODATA's sigma); otherwise rounded to half a unit of
  its last digit. Write the value as text when its trailing zeros count.
- A source that departs from its own formula is entered as it prints:
  `tolerance` (in the unit of the constant) says how far, and `note`, which
  is then required, says by how much and why.
- Constants cannot define each other in a cycle; a constant using a
  constant of another family requires that family.

### External links

`matches` link an entry to an external vocabulary (Wikidata, ...):

```toml
matches = [
  { target = "http://www.wikidata.org/entity/Q2387102", relation = "broad", verified = 2026-10-14 },
]
```

`relation` is a SKOS relation (`exact`, `close`, `broad`, `narrow`) and
`verified` the date the link was last checked. A link belongs to the
entry it identifies and is never copied to another: a variable has none
of its own and takes that of its quantity kind
([the rosetta](rosetta.md#external-links)).


## Relations

A relation records what a **source states** between two formulations of
the same quantity kind, which nomogram verifies
(`nomogram.relations.verify`), or, without a citation, an equivalence or
a proportionality that nomogram computes and proves. A deviation
nomogram computes without a source is an observation
(`nomogram.comparison.compare`), not a relation.

```toml
[relations.ae96_aekr_gg46]
kind = "approximates"                 # or "equivalent", "proportional"
subject = "alduchov_eskridge1996"
object = "goff1957"
citation = "alduchov_eskridge1996"    # the source that states it
accuracy = 0.384                      # maximum relative deviation, in percent
at = { t = -30.0 }                    # where the source places the maximum
bounds = { t = [-40.0, 50.0] }        # every input of the subject
scale = "ignore"                      # formulas compared as given
note = "Table III, r_g."
```

- **`approximates`**: the deviation is checked on a grid of `bounds`,
  refined around its best points. Verdict: *reproduced* (equal at the
  precision published), *held* (smaller) or *exceeded* (larger), with
  the value and place found. A check on points, not a proof, reliable
  with one to three inputs and an estimate beyond: see
  [what a verdict on a stated relation guarantees](relation-verdicts.md).
- **`equivalent`**: proved with SymPy, coefficients as exact rationals,
  the object's inputs replaced as `given` says (`given = { P_d = "P - e" }`).
  Verdict: *proven*, *refuted* (with a numerical counterexample) or
  *unproven*. When every bound of the relation is above zero, a proof
  may take the inputs positive, as identities of logarithms need; the
  method says so. The same holds for a proportionality.
- **`proportional`**: the subject equals the object times a constant
  factor. Proved on the ratio, simplified to a constant (*proven*), or
  sampled on `bounds`, which every input of the subject needs: *held*
  when moving a printed coefficient within its rounding takes its
  variation away, *refuted* otherwise. Outputs on an interval scale (°C)
  have no ratio: such a proportionality is refused. The verdict gives the factor, the coefficients it
  is the ratio of (a coefficient of the object brought into the output
  unit of the subject: 611.21 Pa is 6.1121 hPa), whether the two are
  equal to the printed precision,
  and whether a shift or a factor of a temperature or a salinity would
  explain it (a matter of scale; a factor of an input the object is
  proportional to cannot tell). An equivalence is a proportionality of
  factor 1 (`RelationKind.broader`).
- **A derived formulation** (a composition, branches, calls), whatever
  the length of its expression, is not simplified: SymPy's simplification
  has no bound on its cost. An equivalence or a proportionality that
  involves one is proven only when its two sides cancel as they stand;
  otherwise the samples decide: *refuted*, with a counterexample, or
  *unproven* (an equivalence) and *held* (a proportionality).
- **Computed by nomogram**: an equivalence or a proportionality without
  a `citation` is one nomogram computes; its verdict proves it or holds
  it, and searching for "computed by nomogram" finds it. An approximation
  always cites its source.
- **Units**: the object is brought into the units of the subject by an
  exact factor (a result in Pa compared with one in hPa, an input in hPa
  fed by one in Pa). A conversion with an offset is stated in **`given`**,
  whose expressions are taken as written: `given = { t = "T - 273.16" }`
  feeds a Celsius temperature from a kelvin one, with 0 degC at 273.16 K
  as Murray writes it; a bare identifier in another unit is refused.
- A claim that cannot be checked as it stands is *unverified*, with the
  reason: an equivalence between formulations on different scales under
  `scale = "convert"`, an approximation evaluable at no point of its
  bounds.
- **`scale`**: `"convert"` (default) evaluates with conversion of
  conventional scales; `"ignore"` compares the formulas as given, as many
  sources did. An equivalence is proved on the expressions as written, so
  under `"convert"` it needs both formulations on the same scale.

Verification runs in the tests and on demand, not when the catalog is
loaded, which only checks the structure. A relation lives in the family
of its subject, which must require the families of its formulations and
of its citation.

## Cross-checks against other implementations

A cross-check records values of formulations computed once with another
implementation (software outside nomogram, never a dependency), with its
version and the date of the check. It is an observation, never a source:
it shows that two implementations of the same printed equation agree on
the points tried, not that the equation is right.

```toml
[cross_checks.itu_rpy_p453]
implementation = "ITU-Rpy"
version = "master commit f739993 (version string 0.4.0, unreleased)"
url = "https://github.com/inigodelportillo/ITU-Rpy"
checked = 2026-10-21
note = "Its wet term is called with a Celsius temperature (ITU-Rpy issue 115)."

[[cross_checks.itu_rpy_p453.cases]]
formulation = "itu_r_p453_refractivity_dry"
inputs = { P_d = 1000.0, T = 293.15 }     # in the units of its inputs
value = 264.71089885724035                # in the unit of its output
call = "dry_term_radio_refractivity(1000.0, 293.15)"
```

- **`inputs`**: a value for every input of the formulation, in its
  units; the formulation is evaluated as written (no scale conversion, no
  validity domain), as an implementation of the printed equation does.
- **`value`**: what the other implementation gives, written with all its
  digits (`repr`); **`call`** says how it was obtained, workarounds
  included.
- **`rtol`**: relative tolerance, 1e-12 by default; larger when the value
  went through a transformation (a refractivity from a refractive index,
  `(n - 1) * 1e6`, loses digits).
- The tests compute every case again (`nomogram.relations.replay`), so a
  change of a formulation cannot silently depart from what an
  independent implementation gave; `python -m nomogram.catalog verify`
  lists the cross-checks with the verdicts.

## Systems of equations

A system holds equations its source solves together, each given by a
formulation of the catalog, in the order the source computes them: a
multivariate measurement model (JCGM 102:2011, 3.8). The variables an
equation reads before the equation that gives it are its unknowns, what
the source iterates on; the others it gives are intermediate; the
variables no equation gives are its inputs.
`System.evaluate` solves it by Newton's method, or by the passes of the
source (`method="fixed-point"`); see `nomogram.systems`.
A chain without a loop, in which no equation reads a variable before the
equation giving it, is a system too, with no unknown and no `start`: its
equations are solved in order, an implicit one by the search of its root,
its relative bounds included, and its crossing where it has one. The threshold temperature of contrail
formation from the slope of the mixing line and the humidity is one, its
maximum first (Schumann 1996, equations 10 and 11).

```toml
[systems.coare36_surface_layer]
label = "Surface-layer scales of COARE 3.6, solved together (COARE 3.6 code)"
equations = [
  { formulation = "coare36_obukhov_length" },
  { formulation = "edson2013_roughness_length_momentum", outside = "ignore" },
  # ... the roughness lengths, the scales, the gustiness, in the order of the code
  { formulation = "coare36_charnock_coefficient", outside = "ignore" },
]
start = { u_s = "0.035 * U", q_s = "0.033 * (q - q_surf)", T_s = "0.033 * (T + g * z_t / 1004.67 - T_surf)", alpha = "0.011", S = "sqrt(U ** 2 + 0.25)" }
iterations = 10                   # the passes the source runs
reference = "coare36"
```

- **`equations`**: the formulations, by key; a variable keeps the
  identifier the formulation gives it, unless **`bind`** names it
  otherwise in the system (`bind = { u = "T" }`). A variable given by one
  equation and taken by another must be of a kind that may feed it, in a
  unit of the same dimension; no two equations give the same variable.
- **Validity domains** apply to the values each equation takes and gives.
  With `outside="nan"`, a variable is NaN where its equation is outside
  one, and where it uses a variable that is NaN: every variable of a loop
  that needs it, but neither those computed before it nor an inactive
  piece of a [piecewise definition](#piecewise-definitions).
- **`outside`**: the source's own practice for the domains of an
  equation, in place of the option of `evaluate`: `"ignore"` where the
  source takes a value beyond them, which the note says.
- **`start`**: a first guess for each unknown, an expression of the
  inputs in the syntax of expressions, in the unit of the formulation
  that gives the unknown, each input in the unit of the first equation
  that takes it; Newton's method finds the solution near it. Not written
  for a system without a loop.
- **`iterations`**: the passes of the fixed point the source runs, when
  it says.
- A system is found by its key, label, note, the names of its
  variables and the keys of its formulations, by the kinds of the
  variables it gives (`search(kind=...)`, `Catalog.systems_of`), by its
  reference (`search(source=...)`), and through its links: `uses` lists
  its formulations, kinds and reference.

## Logarithmic units

The decibel is a unit of a value, not a quantity of its own. A reflectivity
factor is in mm⁶/m³ or in dBZ, as a temperature is in K or in °C, and a
differential reflectivity is a number or in dB: an input takes both, and
`.to("dBZ")` writes a result as a level. The specific attenuation of a
radio wave is in dB/km.

- **Average the factor, not its level**: the mean of 20 and 40 dBZ is
  37.0 dBZ, `.to("mm^6/m^3").mean().to("dBZ")`, not 30 dBZ.
- **pint does not convert dB/km**, not even to dB/m, and does not multiply
  it by a distance: it raises an error. Do so with the magnitudes. The
  extinction coefficient, which takes the natural logarithm, is
  ln(10)/10 = 0.230 times the attenuation in dB per length.
- **No rain has no level**: 0 mm⁶/m³ gives an infinite negative one.
- In the extraction script, a logarithmic unit has the multiplier 0, as in
  QUDT.

## Units of coefficients

Every coefficient has a unit, declared or inferred from the expression
(`nomogram.dimensions`). In `C * exp(A * t / (B + t))`, B takes the unit
of t, A is a pure number and C takes the unit of the result: none needs
declaring, and the legend shows them as inferred by nomogram.

- **Declare a unit only when the source states it, or when the
  expression does not determine it.** A unit the source gives (read in
  the source, as for any `verified` detail) goes in that source's
  citation: `units = { T_c = "K" }`. A unit you add while writing the
  entry is declared on the coefficient, with `unit_basis = "added"` and a
  `note` saying why. A unit the expression determines is not added:
  inference gives it.
- **An incomplete formulation is refused.** If the expression does not
  determine a unit (two coefficients tied only by their product, a
  pressure read inside a logarithm), the load stops and says which; add
  declarations until the inference succeeds.
- **An inconsistent formulation is refused.** A declared unit that
  contradicts the expression stops the load, with the part of the
  expression where the conflict appears. Adding declarations never fixes
  it: find the error (a unit, the transcription of the expression, or the
  source itself, in which case the disagreement is recorded in a note).

The legend of a single formulation shows each origin: unit from the
source, added by nomogram, or inferred by nomogram.

## Checking an entry locally

```
uv sync --all-extras
uv run pytest
```

The tests load the whole catalog. Before adding a file, two commands help:

```
uv run python -m nomogram.catalog describe my_family.toml   # the header it needs
uv run python -m nomogram.catalog check my_family.toml      # a report on its formulations
```

After adding or changing a relation, refresh the registry of verdicts
(see [what a verdict on a stated relation guarantees](relation-verdicts.md#recorded-verdicts)):

```
uv run python -m nomogram.catalog verify --record
```

To see how far the catalog covers the design goals (formulations with a
validity domain, inputs with their conventional scale, references
checked against the source, links to CF and Wikidata...):

```
uv run python -m nomogram.catalog stats
```

`check` loads the file with the bundled families (as a personal catalog
when it is not one of them), then reports, for each of its
formulations, those of the same form (coefficients aside) and the
maximum relative deviation **observed** against every formulation of the
same kind, on the domain where both are valid. Inputs are taken on the
reference scale of their kind, as in an evaluation: the domain an input
on a conventional scale is stated on is converted to the reference scale
first, leaving out the values that do not convert. These are observations:
only a relation with a citation states an approximation or an
equivalence. A pair that comes out numerically identical deserves a
look: an equivalence to state, or the same formulation written twice.

**A formulation already in the catalog is not entered again.** Two
writings of one formulation (same quantity kinds and units, same
expression once inputs are renamed, same coefficients as exact
decimals) are refused when loading, with the key of the existing one:
add a **citation** to it instead, with the source's notation, equation
number and statements.

To use a new entry in Python before adding it, load it with the bundled
families:

```python
from nomogram.catalog import catalog
from nomogram.units import Q_

mine = catalog(extra=["my_family.toml"])  # keys start with "my_family:"
mine.formulations["my_family:my_key"].evaluate(t=Q_(20, "degC"))
```

Add a test against a **published value** (a table of the source, a
reference formulation), never against the formula itself.
