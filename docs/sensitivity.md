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

## Inputs that change together

One error may move two inputs: two thermometers read by the same instrument,
a height used twice. `together` names such a group, and each input moves by its
own change; a negative change moves it the other way.

What stays fixed decides the answer. Here the relative humidity is fixed while
the temperature changes, so the vapour pressure follows. `found.fixed`,
`found.coefficients` and `found.constants` list what did not move.
Coefficients and physical constants never do.

A composition may take two temperatures under two names, an air temperature and
a dew point. Both may be right, moved apart or together: `found.notes` says it,
and leaves the choice to you.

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
| `SAME_SIDE` | both changes move the result the same way, as on each side of a hump, or of north for a direction |

Inputs and changes may be arrays: each remark then says where it holds, and the
table printed gives medians.

## What it does not say

- **Not an uncertainty.** A change is a choice. The effects have no
  probability, and adding them gives no uncertainty of the result.
- **Not a sensitivity of an instrument.** The International Vocabulary of
  Metrology (VIM 4.12) gives this name to the change of an indication for a
  change of the quantity measured. [Rosetta](rosetta.md) tells them apart.
- **Two points, not the path between them.** A jump or a hump inside the
  change does not always show.
- A direction that crosses north changes by almost 360°: read it modulo one
  turn.
- `SEVERAL_SOLUTIONS` is seen on a numerical inverse itself, not inside a
  composition.
