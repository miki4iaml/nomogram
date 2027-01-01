# The uncertainty of a result

"The certificate of my thermometer says 0.2 K (k = 2), that of my hygrometer
4 % of relative humidity (k = 2): how well is the absolute humidity known?"
`nomogram.uncertainty` answers with an uncertainty budget. The tests run the
code of this page and check the values it states.

```python
from nomogram.catalog import catalog
from nomogram.comparison import compose
from nomogram.uncertainty import Uncertainty, propagate
from nomogram.units import Q_

c = catalog()
ha = compose(
    c.formulations["mass_concentration_ideal_gas"],
    {"e_s": c.formulations["sonntag1990_magnus"]},
    bind={"t": "T"},
)
room = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}
instruments = {
    "T": Uncertainty.expanded(Q_(0.2, "K"), k=2),
    "RH": Uncertainty.expanded(Q_(4, "percent"), k=2),
}
found = propagate(ha, room, instruments)
print(found)
```

The absolute humidity is 8.62 g/m³, its standard uncertainty 0.35 g/m³, and the
interval from 7.94 to 9.30 g/m³ holds it with a probability of 95 %.

| Input | Standard uncertainty | Contribution (g/m³) | Share of the variance |
|---|---|---|---|
| T | 0.1 K | 0.050 | 2 % |
| RH | 2 points | 0.345 | 98 % |

A better thermometer would bring nothing. Only the inputs carry an uncertainty
here: the coefficients, the physical constants and the formula itself are taken
as exact, and the budget lists them (`found.coefficients`, `found.constants`).
The GUM counts the constants among the sources (JCGM 100:2008, 3.3.2 h).

## Say what an uncertainty is

"0.2 K" alone is refused: it may be one standard uncertainty, two, or a limit,
and the contribution changes by a factor of 2.

| The source says | Write | Standard uncertainty | Distribution |
|---|---|---|---|
| a standard deviation | `Uncertainty.standard(u)` | u | normal |
| an expanded uncertainty and k | `Uncertainty.expanded(U, k=2)` | U / 2 | normal |
| ± U at 95 % | `Uncertainty.interval(U, probability=0.95)` | U / 1.96 | normal |
| limits ± a, nothing else | `Uncertainty.bounds(a)` | a / √3 | rectangular |
| limits ± a, the middle being likelier | `Uncertainty.triangular(a)` | a / √6 | triangular |

- An uncertainty of a temperature is a difference, in `K` or `delta_degC`.
- The first three take `degrees_of_freedom`: n − 1 for the mean of n readings.
  With few of them the interval widens, by Student's distribution.
- "At least 95 %", or "± 0.2" without more, cannot be converted: the choice is
  yours, and is written in the budget.

## Inputs whose errors go together

Two inputs are taken as independent unless `correlation` says otherwise, which is
a statement too. Here, with standard uncertainties of 0.2 K and 2 points, the
uncertainty would go from 0.24 to 0.45 g/m³ as the correlation goes from −1 to 1:

```python
given = {
    "T": Uncertainty.standard(Q_(0.2, "K")),
    "RH": Uncertainty.standard(Q_(2, "percent")),
}
tied = propagate(ha, room, given, correlation={("T", "RH"): 1})
```

**Give the whole composition, never the result of one part to the next.** An
input two parts read has one error. The relative humidity over ice follows from
that over water by two saturation pressures at the same temperature: at −40 °C,
0.3 K brings 0.3 point. Computed apart, as if each pressure had its own error,
it would bring 4.8.

A system gives the correlations of its outputs, `output_correlation`: without
them, the uncertainty of their difference cannot be known.

## Is the formula straight enough?

The first order of the GUM replaces the formula by a straight line. At the
maximum density of water, this line is flat, and the uncertainty would be 0. So
`propagate` computes the formula again one standard uncertainty away, for each
input alone and for all together, and compares:

```python
from nomogram.comparison import partial

density = partial(
    c.formulations["eos80_density_at_atmospheric_pressure"], S=Q_(0, "")
)
cold = propagate(
    density,
    {"t": Q_(3.98, "degC")},
    {"t": Uncertainty.standard(Q_(0.5, "K"))},
    method="monte-carlo",
    scale="ignore",
)
```

- `linear` says whether the formula stays near the line, within half a unit of
  the second significant digit of the uncertainty. Here it does not.
- Correlated inputs are moved together, none beyond its uncertainty.
- It is a check, not a proof: a jump farther away is not seen, and the line may
  be good enough for you.

## Draws

`method="monte-carlo"` draws the inputs from their distributions and looks at the
results (JCGM 101:2008). At the maximum density it gives a standard uncertainty
of 2.8 g/m³, and an interval that ends at the value: no draw is denser. The mean
of the draws is 2 g/m³ below the value.

- `cold.validated()` says whether the first order gives the same interval. It
  costs more, and is the only comparison that validates the first order.
- Draws are added until two digits of the uncertainty hold, up to `draws`
  (2 000 000 for a formula, 100 000 where an equation is solved for each).
  `stable` is then true. If the draws run out first, it is false: the value, the
  uncertainty and the interval are still given, from all the draws made, but
  their second digit may change with more draws or another `seed`, and
  `validated()` is false too. For arrays, `stable` has one answer for each value.
- The same `seed` gives the same result.
- A contribution is that of one input drawn alone. `remainder` is what no input
  brings alone: an air-sea flux, the wind times a difference of temperature that
  may be 0, is uncertain by both together.
- Correlated inputs are drawn from a normal distribution only.

## At the edge of a validity domain

A draw outside a validity domain has no result. It is never left aside in
silence: that would make the uncertainty too small.

- `outside` is the share of such draws, `lost` that of all the draws without a
  result.
- Up to 2.5 % lost, for a probability of 95 %, the interval counts them on the
  worst side. Beyond, there is no interval: change the distribution, or give
  `outside="ignore"` to use the formula anyway.
- To the first order, a remark says when a domain ends within one standard
  uncertainty.
- Only a declared bound is seen. At 97 ± 2 % of relative humidity, some draws
  exceed 100 %, and the formula gives a result for them.

## What it does not say

- **How wrong the formula is.** The accuracy a source states is a text of its
  citation: a maximum, a standard deviation, a difference from another formula.
  nomogram does not convert it.
- **The uncertainty of the coefficients.** They were fitted together, and their
  correlations are seldom published. Taken as independent, they may give an
  uncertainty several times too large. To see what one of them does, change it:
  [When the inputs change](sensitivity.md).
- **The jump of a formula by pieces.** Neither method supposes one. The draws
  count it, but the interval may hold values never reached.
