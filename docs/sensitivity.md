# What a result becomes when its inputs change

"My thermometer is right within 0.5 K and my hygrometer within 5 points of
relative humidity: what about the absolute humidity?"
`nomogram.sensitivity` answers by computing the result again, each input
changed down, then up. The tests run the code of this page and check the
values it states.

```python
from nomogram.catalog import catalog
from nomogram.comparison import compose
from nomogram.sensitivity import Change, sensitivity
from nomogram.units import Q_

c = catalog()
ha = compose(
    c.formulations["mass_concentration_ideal_gas"],
    {"e_s": c.formulations["sonntag1990_magnus"]},
    bind={"t": "T"},
)
room = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}
found = sensitivity(
    ha,
    at=room,
    by={"T": Q_(0.5, "K"), "RH": Q_(5, "percent")},
    together={"both": ("T", "RH")},
)
print(found)
```

The absolute humidity is 8.62 g/m³, and the effects, in g/m³, are:

| What changes | By | Effect − | Effect + |
|---|---|---|---|
| T | 0.5 K | −0.249 | +0.255 |
| RH | 5 points | −0.862 | +0.862 |
| both | | −1.086 | +1.143 |

An effect is the difference of two results, not a slope times a change: it
holds for large changes, for an equation solved numerically and for a
definition by pieces. `found["T"].plus` is a quantity, and
`found["T"].relative_plus` its ratio to the result.

## The derivative

Without `by`, the answer is the derivative at the values given, the
*sensitivity coefficient* of the GUM:

```python
slopes = sensitivity(ha, at=room)
slopes.derivatives["T"].value
```

Here 0.504 g/m³ per kelvin, and 0.172 g/m³ per point of relative humidity.

- SymPy derives each formula, and the chain rule goes through compositions,
  numerical inverses and systems: no step to choose. `exact` is false only for
  an object nomogram did not build, derived by differences.
- `wrt` chooses what to derive by: names of inputs and coefficients, or
  `"all"`. By default, what `by` names, or every input.
- `relative` is the change of the result, in %, for 1 % of the input: 1 for a
  proportion. It is `None` where the zero of a scale is arbitrary.
- With `by`, each effect also has `linear_minus` and `linear_plus`, the
  derivative times the change. Where the effect is more than 10 % away from it,
  a remark says so: the derivative alone would mislead.
- At the junction of two pieces there may be two derivatives, and where two
  solutions meet, none: the value is NaN, with a remark.

## The changes are yours

nomogram guesses no change, and ranks nothing without one: the order of the
inputs depends on the changes chosen. A change is written in one of three ways.

| Written | Meaning | 0.33 becomes |
|---|---|---|
| `Q_(10, "percent")` | added, in the unit of the value | 0.23 and 0.43 |
| `Change.relative(0.10)` | in proportion to the value | 0.297 and 0.363 |
| `Change.factor(3)` | divided, then multiplied | 0.11 and 0.99 |

- A change of temperature is in `K` or `delta_degC`. `Q_(0.5, "degC")` is
  refused: it is a temperature, 273.65 K.
- An angle changes by an angle, a level in decibels by decibels.
- A proportion or a factor of a value in degrees Celsius or in decibels is
  refused, since the zero of these scales is arbitrary. For the same reason,
  an effect on such a result has no `relative_plus`.
- The effect of both changes together is not the sum of the two effects: what
  it has more is their interaction.

## Over a range

"And if the temperature goes from 0 to 40 °C?" `over` takes the two ends of a
range for each input, the others keeping their values:

```python
wide = sensitivity(
    ha,
    at=room,
    over={
        "T": (Q_(0, "degC"), Q_(40, "degC")),
        "RH": (Q_(10, "percent"), Q_(100, "percent")),
    },
)
wide.spans["T"].maximum
```

| Input | Range | Minimum (g/m³) | Maximum (g/m³) | Span (g/m³) |
|---|---|---|---|---|
| T | 0 to 40 °C | 2.42 | 25.49 | 23.06 |
| RH | 10 to 100 % | 1.72 | 17.24 | 15.52 |
| all, at the ends | | 0.48 | 50.98 | 50.49 |

- The result is computed at 33 values (`points`), evenly spaced: a narrower
  peak may be missed. For a range of several decades, give the values
  themselves, as an array.
- `at_minimum` and `at_maximum` say where: not always at an end.
- A span depends on the values of the other inputs. The last row,
  `outputs["rho_v"].corners`, combines the ends of every range, up to ten
  ranges.
- The ranges are yours too: most formulas declare no bounded domain for every
  input, and nomogram invents none.
- Values without a result are left aside, with a remark.

## Which inputs matter, all of them varying

A span moves one input. When all of them vary at once, two may act together:
`sobol_indices` divides the variance of the result between them.

```python
from nomogram.sobol import sobol_indices

shares = sobol_indices(
    ha,
    over={
        "T": (Q_(0, "degC"), Q_(40, "degC")),
        "RH": (Q_(10, "percent"), Q_(100, "percent")),
    },
)
```

| Input | Alone (`first_order`) | With the others (`total_order`) |
|---|---|---|
| T | 56 % | 68 % |
| RH | 32 % | 44 % |

- Every value of a range is taken as equally likely, whatever the others. Other
  ranges, other shares.
- It is a full factorial design: every combination of a few levels of each
  input, from two to six inputs or coefficients. With more of them, look first at
  the derivatives or the effects, and keep those that matter.
- Two checks are made, with one level less and with other points. Where they
  fail, `settled` is false and there is no share: a jump, a narrow peak, or a
  combination without a result. They are checks, not a proof: a jump close to
  the end of a range may escape them.
- A coefficient takes one calculation for each of its values: on a large system,
  count a minute for two or three of them.

## Inputs that change together

One error may move two inputs: two thermometers read by the same instrument,
a height used twice. `together` names such a group, and each input moves by its
own change; a negative change moves it the other way.

What stays fixed decides the answer. Here the relative humidity is fixed while
the temperature changes, so the vapour pressure follows. `found.fixed`,
`found.coefficients` and `found.constants` list what did not move.

A composition may take two temperatures under two names, an air temperature and
a dew point. Both may be right, moved apart or together: `found.notes` says it,
and leaves the choice to you.

## Coefficients

A coefficient is the empirical number of a formula, the A, B and C of Magnus.
It changes when `by` names it, by the formula that defines it:

```python
magnus = [f"sonntag1990_magnus.{name}" for name in "ABC"]
found = sensitivity(ha, room, by=dict.fromkeys(magnus, Change.relative(0.01)))
```

One per cent of each changes the absolute humidity, in %, by:

| Coefficient | Effect − | Effect + |
|---|---|---|
| A | −1.3 | +1.3 |
| B | +1.3 | −1.2 |
| C | −1.0 | +1.0 |

- The change reaches every place where the formula serves: the parts of a
  composition, the branches of a definition by pieces, the equations of a
  system, an inverse and its source.
- **Coefficients fitted together have little meaning apart.** The effect above
  says how many digits each needs, not how wrong the formula is.
- The same number in two formulas is two coefficients: the catalogue does not
  say that two values of the von Karman constant, 0.4, are one. `together`
  moves them at once.
- A coefficient without a declared unit changes by a number, `Q_(0.1, "")`.
- A physical constant is named by its key. The properties of matter may change
  (`"nu_ecmwf_ifs"`, a viscosity of air; `"c_pd_ecmwf_ifs"`, a specific heat;
  `"kappa_ecmwf_ifs"`, the von Karman constant). The constants of the SI and the
  conventions are refused: gravity, molar masses, gas constants, reference
  temperatures and pressures. Where a formula takes gravity as an input, it
  changes like any input.
- A number written inside an expression, as the 2 of a square, cannot change.

## A system, and a side without a result

A system gives several outputs, each with its effects. The threshold
temperatures of contrails ([Contrails](contrails.md)), near saturation:

```python
threshold = c.systems["schumann1996_threshold_temperature"]
near = sensitivity(
    threshold,
    at={"G": Q_(1.6, "Pa/K"), "U": Q_(99, "percent")},
    by={"U": Q_(5, "percent")},
    output="T_LC",
)
effect = near["U"]
```

With 5 points less, the threshold is 1.72 K lower. With 5 points more, the
relative humidity would be 104 % and the equation has no solution: the effect
is NaN and `effect.remarks` says so. The side that has a value is kept, and a
change is never reduced in silence.

| Remark (`RemarkKind`) | Meaning |
|---|---|
| `OUTSIDE_DOMAIN` | the result lies outside a validity domain, or comes from a division by zero |
| `NO_VALUE` | no solution, or none the formula can give |
| `NOT_CONVERGED` | the solver of a system stopped before the solution |
| `INFINITE` | the result is infinite, as the Obukhov length of neutral air: its inverse varies smoothly |
| `SEVERAL_SOLUTIONS` | a numerical inverse has others: the effect may be a jump from one to another |
| `OTHER_PIECE` | the change crosses into another piece of a definition by pieces |
| `NOT_LINEAR` | the effect is more than 10 % away from the derivative times the change |
| `TWO_SLOPES` | two derivatives, one on each side of the junction of two pieces |
| `NO_DERIVATIVE` | no finite derivative, as where two solutions meet |
| `SAME_SIDE` | both changes move the result the same way, as on each side of a hump, or of north for a direction |

Inputs and changes may be arrays: each remark then says where it holds, and the
table printed gives medians.

## What it does not say

- **Not an uncertainty.** A change is a choice. The effects have no
  probability, and adding them gives no uncertainty of the result. For inputs
  that carry one, see [The uncertainty of a result](uncertainty.md).
- **Not a sensitivity of an instrument.** The International Vocabulary of
  Metrology (VIM 4.12) gives this name to the change of an indication for a
  change of the quantity measured. [Rosetta](rosetta.md) tells them apart.
- **Two points, not the path between them.** A jump or a hump inside the
  change does not always show.
- A direction that crosses north changes by almost 360°: read it modulo one
  turn.
- `SEVERAL_SOLUTIONS` is seen on a numerical inverse itself, not inside a
  composition.
