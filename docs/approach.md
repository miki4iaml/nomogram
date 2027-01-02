# How nomogram earns trust

nomogram gathers alternative formulations of the same physical quantity
and lets you compare, chain and plot them. That is only useful if you
can trust what is in the catalog without rereading every line of code.
This page describes the approach: what is checked, how, against what,
and where the limits are.

The running example is the **saturation vapour pressure of water**, and
the humidity quantities derived from it. It is a classic: a dozen
formulations in daily use, a reference equation, decades of
approximations, and as many traps (units, temperature scales, ambiguous
terms, misattributions).

## 1. Sources are read, not assumed

A formulation is written once; each source that gives it is a
**citation**, which records what that source states: its equation
number, its symbols, the units and the validity domain it gives, the
accuracy it claims, the temperature scale. A detail never floats free of
its source. Every reference carries a status:

- **`verified`**: the detail was read in the source itself (an equation,
  a coefficient, a validity range, a table);
- **`to-confirm`**: anything else, with a note saying what remains to
  check.

A formula quoted by a review is entered as quoted, and the review is
cited too. For the saturation vapour pressure, the IAPWS release on
saturation properties (SR1-86, 1992) was read in full: its equation, its
coefficients, its range (273.16 K to 647.096 K) and its verification
table. Several Magnus forms were taken from the report of Alduchov and
Eskridge (1996), others from Vömel's review of saturation vapour
pressure formulations; their original papers stay `to-confirm` until
read.

**Disagreements are recorded, not smoothed over.** Reading the sources
side by side brought out several of them, now noted in the catalog:

- the constant of Tetens' formula differs between secondary sources;
- the same formulation is dated Sonntag 1990 by one source and Sonntag
  1994 by another;
- the triple point form of the Goff-Gratch equation is called Goff
  (1957) by one source and GG46 by another, which also writes `ln` where
  the numbers require a decimal logarithm;
- "absolute humidity" means a mass per volume of moist air in
  meteorology, and a mass per mass of dry air in engineering: the term
  is recorded as ambiguous, pointing to two unambiguous quantity kinds
  (see [rosetta.md](rosetta.md)).

## 2. Values are checked against published values

A formula is never tested against itself. Tests compare it with values
published by an independent source:

- the IAPWS equation reproduces the verification table of its release:
  611.657 Pa at 273.16 K and 101 325 Pa at 373.1243 K, to the six
  significant figures given;
- at usual temperatures it gives 23.392 hPa at 20 °C and 73.851 hPa at
  40 °C, and 1014.18 hPa at 100 °C (not 1013.25: on ITS-90, water boils
  at 99.974 °C under standard pressure);
- the deviations of the Magnus forms from the reference match those
  reported in the literature: about -0.28 % at 20 °C for Sonntag's
  coefficients, 2 to 3 % too high at 100 °C, outside their range;
- the maximum relative errors that Alduchov and Eskridge (1996, Table
  III) give for five Magnus forms against GG46 and SO90 are recorded as
  relations and verified: ten of twelve are reproduced to the third
  decimal, at the temperature they give, once the formulas are compared
  as given (each on its own temperature scale), as the authors did, and
  GG46 taken in its triple-point form; for Sonntag's Magnus
  coefficients (SA90) we find 0.610 % against GG46 where the table gives
  0.597 %, and 0.315 % against SO90 where it gives 0.328 %, with the same
  coefficients as their Table II: the disagreement is recorded;
- over ice, the IAPWS sublimation equation (R14-08, 2011) reproduces
  the table of its release (8.94735 × 10⁻⁶ MPa at 230 K) and meets the
  equation over water at the triple point; the formulations quoted by
  Vömel keep the deviations he describes, from Goff-Gratch, 0.15 to
  0.27 % below, to Murray's Magnus-Tetens form, 11 % too low at -80 °C;
- the saturation mixing ratio, computed from the IAPWS equation with
  the ideal gas formula, is compared with ASHRAE's table: it stays 0.4 to
  0.6 % below, always on the same side. The tolerance is stated, and so
  is the likely reason (the table accounts for non-ideal moist air):
  a systematic gap is documented, not hidden by a loose tolerance.

## 3. Formulations are compared with a reference

`compare` evaluates every formulation of a quantity on the same inputs
and gives its relative deviation from a reference, in one vectorised
pass. The plot of the README is exactly that. It shows at a glance which
formulations agree, where they drift, and where they stop.

When another implementation of a formulation exists, its values are
recorded once as a **cross-check** (implementation, version, date,
points), and the tests compute them again: ITU-R P.453 against ITU-Rpy
agrees on every point tried, to the last digit, or within 10⁻¹² when the
value went through (n − 1) × 10⁶ (see the
[catalog guide](catalog.md#cross-checks-against-other-implementations)).

## 4. Units and temperature scales are explicit

- **Units** come from QUDT and are checked against pint: each unit's
  dimension, multiplier and offset are tested.
- **Points and differences**: a Celsius temperature is a point on an
  interval scale; a temperature difference is not. Adding two
  temperature points is refused.
- **Formulas with fixed units**: the coefficients of an empirical fit
  only hold in its units. They are never converted; the inputs are,
  before evaluation (a Fahrenheit point becomes a Celsius point).
- **Units of coefficients**: sources often give coefficients as bare
  numbers. Dimensional analysis of the expression gives them their unit
  (the B of the Magnus form is a temperature difference in °C, its C a
  pressure in hPa; the a₂ of Sonntag's formulation is in K⁻¹). Every
  coefficient of the catalog has one, declared or inferred, and every
  declared unit is checked against the expression. Two methods find
  these units, local propagation through the expression tree and linear
  algebra on the exponents of the dimensions; the tests check that they
  agree on the whole catalog and on formulas generated at random.
- **Temperature scales**: a formula fitted on IPTS-68 expects IPTS-68
  temperatures. Between 0 and 100 °C the two scales differ by up to
  0.026 K, which shifts the saturation vapour pressure by up to about
  0.09 %, as much as the deviations between good formulations. Each
  formulation records its scale and how that is known: stated by the
  source, inferred from the publication date only (weak: ITS-90 itself
  took years to be applied), or inferred from numbers. Inputs and
  results are on ITS-90; conversions are done by default. Temperature
  scales were the first conventional reference scales (VIM 1.29) of the
  catalog; the same mechanism serves salinity (see
  [sea-water.md](sea-water.md)) and will serve other quantities defined
  by agreement (heights, time scales...).

The last category came from the data itself: the Hyland and Wexler
coefficients published in 1983 (the IPTS-68 era), as given today by
ASHRAE, agree with IAPWS within 0.022 % without conversion and drift to
0.09 % with the IPTS-68 conversion. They behave as ITS-90, and are
recorded so, with the evidence.

## 5. Validity domains are objective

nomogram records only objective domains: **physical**, or **stated** by
the author or the cited publication, with the criterion behind it (for
instance a maximum deviation of 0.384 % from three reference
formulations between -40 and 50 °C, for Alduchov and Eskridge). A
domain that suits a given application is the user's business.

Outside either, a formulation returns **NaN by default**, which leaves
gaps in plots instead of silently extrapolating. A physical domain
always applies: an air mass means nothing with the Sun below the
horizon, whatever the source says. `basis="physical"` leaves aside the
domain the source states, to see what the formula gives beyond it. It
can also warn, raise, or compute anyway (for comparisons): this is a
parameter, never a hidden choice. An input that the active piece of a
piecewise definition does not use is not checked: the global flux at
night is the diffuse flux, whatever the direct flux given. A division by
zero or an overflow gives NaN too, and so does what uses it, in a
composition or in a system, unless `outside="ignore"`. So does a formula
that divides by 0, or takes the logarithm of 0, on the way to a number:
`exp(-1 / x)` at 0, where the arithmetic gives 0. A number too large to
be written is no division by 0 (the Planck law tends to 0 at short
wavelengths), and the arc tangent of an infinite quotient is a right
angle. One kind admits an infinity: the Obukhov length, which a neutral
atmosphere makes infinite, z/L being 0. Its sign has no meaning there: a
formula for stable or for unstable conditions takes either infinity as
neutral. A flux that is 0 through the logarithm of a roughness length of
0 makes no neutral atmosphere: such a system is not solved, and with
`outside="ignore"` the fixed-point method gives its last pass only.

Three limits are known, which no formula of the catalog meets. A sum that
holds the infinite quotient hides the right angle: `atan(1 + 1 / x)` is NaN
at 0. SymPy simplifies `x ** 2 / x` into `x` before the check: 0 at 0, not
NaN. And the numerical inverse of `exp(-1 / x)` gives `x = 0` for the
value 0, where the formula itself gives NaN.

## 6. Derived formulations are checked both ways

nomogram derives new formulations by symbolic computation. Inverting
each saturation vapour pressure formulation e_s = f(T) gives the dew
point t_d = f⁻¹(e):

- **when SymPy finds a closed form** and the source is strictly
  monotonic, it becomes a formulation of its
  own, with an expression, its LaTeX, the validity domains carried over,
  and a record of its origin: the interval of the temperature becomes
  that of the dew point, the inverse's output, and its image through
  the function that of the vapour pressure, its input. The Magnus form
  gives back the classical dew point formula,
  t_d = B ln(e/C) / (A − ln(e/C)), with no hand-written formula. None is
  sought, as SymPy could search without end, where the unknown stands
  both under a function or in an exponent and outside of any, as in
  T^(3/2) / (T + b·10^(−c/T)), unless its logarithm alone is left once
  those of both sides are taken (a log-normal density), or solves a
  quartic other than a biquadratic one. The
  monotonicity is proven over the smallest interval holding the values
  the validity domains admit on the unknown (the domains of one citation
  together, widened by their tolerance, within the physical domains and
  the bounds of its kind where they bound it on both sides); an end they
  leave open is that of the values whose image the domains on the output
  admit, as a grid finds them, or else is checked as far
  as the ordinary values of the input (5 to 35 in its unit, 278.15 to
  308.15 K, those degrees in rad) and at least as far beyond the other end as they are wide,
  and as far as the interval searched; without a domain, over those
  values and the interval searched. Domains that admit no value, or a
  single one, give no closed form, nor, without an interval searched, a
  numerical inverse, which searches by default the same interval where
  domains bound the unknown on both sides. The solution is picked on samples taken there, and
  the monotonicity checked on samples where no proof concludes, as for
  each branch of a piecewise definition (below); a closed form whose
  domains leave an end open is checked that far only.
  A source that rises
  then falls, such as the density of fresh water around 4 °C, has two
  solutions for most values, which a single closed form would not give;
- **when there is none** (the IAPWS equation, Goff-Gratch...), the
  source is not strictly monotonic, or it is made of formulations with
  domains of their own, which a closed form would leave out, the inverse
  is solved numerically, and says so. It searches the validity
  domain a source states; when none does, or the domain is open on one
  side, nomogram does not choose the interval, the caller gives it
  (`search=`). This is not meant for production: it makes the
  comparison between a production approximation and the exact inverse
  of the reference possible.

Inverting a formulation over ice gives the frost point the same way.

A numerical inverse is unique only if its source is **monotonic** over
the interval searched, and nomogram **proves** it before solving, by
interval arithmetic (mpmath's `iv`, whose bounds are rigorous): the
derivative, bounded on sub-intervals halved until its bounds exclude
zero, keeps one sign, and the function stays finite there (no pole).
A derivative bounded at zero on one side counts with that sign, so that
x³ is proven increasing over [−1, 1]. Where no proof concludes (bounds
too wide within the budget of sub-intervals, or a pole), it checks
samples: the grid of the solver of implicit
equations, geometric near each end and around zero, and 2001 evenly
spaced points. A derivative that changes sign, proven or on the
samples, refuses the inverse; the verdict goes with the inverse
(`NumericalInverse.monotonicity`), and the bisection follows the
direction proven. The junctions of a piecewise definition are measured
too: the published coefficients of ITU-R P.835 join the layers of its
standard atmosphere to about 10⁻⁵ (226.3206 hPa at the top of the first,
226.3226 hPa at the bottom of the second), so its pressure steps back by
8.9 × 10⁻⁶ of its value where it should keep decreasing. A pressure
within the step has two altitudes, the step divided by the slope of the
branches there apart: 5.6 cm of altitude at 11 km, and 10.3 cm at 71 km,
where the pressure steps back by 1.6 × 10⁻⁵ for a nearly equal relative
slope. nomogram gives both, the step relative to the value and this
width on the input (`steps`, `widths`). The inverse accepts a step up to
10⁻⁴ of the value by default (`STEP_BACK_TOLERANCE`); the caller may set
instead the width accepted on the solved variable, in its unit
(`step_back=`: an altitude within 20 cm, say, accepts the 10.3 cm of the
71 km junction, which 10 cm refuses). Within an accepted step, a target
has two solutions, about `widths` apart (the step over the smaller slope
at the junction, which slopes that fall further away may widen):
`solutions()` gives both (below), and `evaluate` either. Where the proof
does not conclude, samples decide, and the values either side of each
junction are compared all the same: a step beyond 10⁻⁴ of the value is
refused whatever `step_back` says, its width not being measured.

The same proof is open to the caller:
`nomogram.monotonicity.monotonicity(formulation, input, over)` says
whether a formulation is monotonic in one input over a box the caller
chooses: proven (in the wide sense: never decreasing, or never
increasing), refuted (with a counterexample), or unproven, with its
method. `strict` says whether the output varies with the input
wherever the other inputs stand: no branch is constant, and, with
several inputs, the derivative is bounded away from zero, which it may
not be on a face of the box (p t is constant in t where p = 0). With one
input, a branch that varies is an analytic function, whose derivative,
proven of one sign, vanishes at isolated points only. The constant
branches (`plateaus`) and the junctions where the value jumps forward,
in the direction of the branches proven (`jumps`), are listed with the
verdict, even when the proof does not conclude. KEYPS, below, is proven
increasing in ζ over −1000 ≤ ζ ≤ 0, with Φ_M from 10⁻³ to 10³. It is a
property nomogram computes, with its box, never a validity domain; its
terms are defined in [the rosetta](rosetta.md#monotonicity-and-inverses).
SymPy's `is_monotonic` does not serve: read in SymPy 1.14, it answers
no for x³ over [−1, 1], and yes for a function that jumps down.

A piecewise definition (over ice below 0 degC, over water above) is
inverted branch by branch, with a clear limit: **each branch must be
strictly monotonic on its interval**. nomogram proves it, an infinite
end at least as far beyond the other as the interval checked is wide,
or to its end, and no further than the values the domains admit where
the branch holds an interval of them. Where no proof concludes, a proof
over the parts next to the ends, which the samples leave out, and over
the part between them may still refute it: a corner whose values exceed
the largest float can spend the budget of the whole proof. Otherwise
samples decide: strictly monotonic on them, and never stepping back in
the parts next to the ends, sampled as many times, the ends included
where the branch is finite; equal values pass there, which a slope
vanishing at an end may round alike. A turn whose values all exceed the
largest float, or that lies between two samples, escapes the check. The
branches must all go in one direction, their images in the order of
their intervals, so that the formulation is monotonic as a whole.
nomogram solves each branch, and takes the image of each interval as
the condition of its inverse branch (e < 6.112 hPa, then
e ≥ 6.112 hPa); a gap between two images, where no temperature gives
the vapour pressure, has no inverse (NaN). A branch that is not
strictly monotonic, goes the other way, has no closed form, or whose
image lies out of order or overlaps another's by more than the rounding
by which the two sides of a continuous junction differ, makes the whole
inverse numerical. Most formulas of the field meet the
condition: saturation pressures, layers of a standard atmosphere. A
constant branch does not: the 0 and 1 of a mixed-phase fraction are each
reached on a whole interval of temperatures. The numerical inverse
then gives the **set of solutions** of each target
(`NumericalInverse.solutions()`, a `SolutionSet`): for 0, the interval
of its branch, from 230 K when the
search starts there to 250.16 K, closed at both ends as the conditions
say, and marked as stopping at the end of the interval searched
(`low_searched`), since the fraction stays 0 below; one point for a
value between 0 and 1; two points within a step back it accepts at a
junction, the junction itself a solution only of its own value where
it takes that of neither side (a branch that holds only there); none
beyond the image of the interval searched, or where the source jumps
forward at a junction. A target is on a plateau when it
equals its value within `PLATEAU_TOLERANCE` (10⁻¹², relative). The
validity domains then cut each set (`outside="nan"`, by default): with
a relative bound y ≤ x, the plateau y = 300 over [250, 300] keeps only
its top, 300. `evaluate` gives a value where the set is one point, and
one of the two within a step back; where the set is an interval, NaN
with a `RootWarning` that points to `solutions()`, whatever the
`outside` option. Where a source jumps forward, the values in between
have no solution: NaN, as for the symbolic inverse by branches, and a
`RootWarning` that counts them. A plateau whose value is
reached again across a step back is not represented, nor are more than
two solutions across several steps back: `solutions()` raises an error
for that target, and `evaluate` gives NaN, with a `RootWarning`. A step
next to a plateau has an infinite width on the input: no finite
`step_back` accepts it, but the default relative tolerance does when it
is small, as does `step_back=math.inf`.
Every inverse is tested **both ways**, for every formulation over water
(f(f⁻¹(e)) = e, below), and every formulation over ice through the
frost point (f⁻¹(f(t)) = t):

| Test | Tolerance | Why this tolerance |
|---|---|---|
| f⁻¹(f(t)) = t | 10⁻⁶ K | limited by the conversion between temperature scales (a fixed-point iteration); four orders of magnitude below the 0.05 K rounding of temperatures reported to a tenth of a degree |
| f(f⁻¹(e)) = e | 10⁻⁹, relative | the bisection runs to machine precision; nothing else intervenes |

The numerical inverse of IAPWS also reproduces its published table:
101 325 Pa gives back 373.1243 K.

Some sources give no explicit formula at all, only an equation its
output solves (VIM 2.48, note 1: h(Y, X₁, …, Xₙ) = 0). The KEYPS formula
of Businger et al. (1971), φm⁴ − γ₁ ζ φm³ = 1, is written as printed,
`==` between its members, and solved for φm, never rearranged by hand.
nomogram does not choose between roots: it seeks the root where the
physical domains on the output and the bounds of its kind allow (φm ≥ 0,
the shear of a wind increasing with height, rules out the negative
root), and returns it only if it is the one root there, unless the
formulation states the crossing of its root
(`root = { crossing = "rising" }`, as for the two points where the plume
of a contrail reaches and leaves water saturation): the root where
left − right rises, or falls, through zero as the unknown grows, a double
root being both. Otherwise, no root, several, none or several of that
crossing, a residual undefined around one, or one zero to the precision of the
data over a whole stretch, the value is NaN and a warning says which.
The roots are sought between the samples of a grid, a search and not a
proof. For a residual continuous over the interval, with a finite
derivative but at the junctions of its pieces, every root is found where
the residual turns at most once between two neighbouring samples, a
factor of 10^(1/16) or a 63rd of a finite interval apart. Two turns there,
a pole or a cusp may hide a root without a warning: a domain, or
`search=`, narrows the interval, and the grid with it
([limits](catalog.md#implicit-equations)). Between two samples, where the
residual keeps its sign and its derivative changes it, the critical point (or
the kink where the derivative jumps, as at a junction that moves with
an input) tells whether two roots lie on either side of it, and a point
where the residual is zero to the precision of the data (within 8
machine epsilons of the size of its terms) is a root without a
change of sign, double at a critical point, as the threshold of contrail
formation at liquid saturation, where the mixing line touches the
saturation curve. Each bracket of a root is narrowed to adjacent
floats by Chandrupatla's method (1997: inverse quadratic interpolation
where it is safe, halving otherwise). A root is kept where the residual
falls, from the ends of its bracket, to a millionth of its size there:
across a jump between pieces it does not fall, at a pole it grows; cut
from a cell of the grid at its critical point, it may fall from the
ends of that cell instead, where it is zero to the precision of the
data or within twice its slope times the spacing of floats (two roots
near a sample of the grid). Solved this way, KEYPS is tested against
its form explicit in ζ, ζ = (φm⁴ − 1)/(γ₁ φm³), to 10⁻¹², against the
slope γ₁/4 = 2.25 at neutral the source gives (p. 184), and against the
explicit formula it compares with (equation 8). The terms of the
search are defined in [the rosetta](rosetta.md#roots-of-an-implicit-equation).

Some sources iterate several coupled formulas until they agree: the
surface layer of COARE 3.6 takes the friction velocity from the Obukhov
length, the length from the scales, the scales from the roughness
lengths, and loops ten times. nomogram writes such a model as a system
(`nomogram.systems.System`), a multivariate measurement model in the
words of JCGM 102:2011 (3.8): equations, each given by a formulation of
the catalog, listed in the order the source computes them; the
variables read before they are given are its unknowns, the others are
computed from them. It solves them by Newton's method, damped by a line
search: SymPy derives each formulation exactly, and the chain rule
assembles the Jacobian through the conversions of units, so that a
linear system without conventional scales is solved in one step (the
slope of a conversion between conventional scales is a central
difference). Newton's method finds a solution near its start, the first
guess the system gives (the source's, or a simpler one its note states),
and starts again from a few passes of the fixed point where a residual
is undefined there: nomogram says converged, never unique; the unknown
of an implicit equation stays where its root is sought, as for the
formulation alone. Without convergence, or with a singular Jacobian, the
values are NaN and a warning counts them; inputs outside a domain every
variable depends on are not solved, and otherwise only the variables
that use the equation are NaN. In a system with unknowns, a set of
values not solved is NaN for every variable; without unknowns, the
equations are solved in turn, and one without a solution leaves the
variables that do not use it. With `outside="warn"` or `"raise"`, a
system and a chain of formulations also report a value outside a domain
that no active piece uses. The passes the source iterates remain
available (`method="fixed-point"`), from the system's first guess; their
residual is reported, not tested. The loop of COARE 3.6 is such a system
(`coare36_surface_layer`): given the inputs the code computes, it gives
back the outputs of the code to about 10⁻⁶ for the friction velocity,
the humidity scale, the roughness length and the gustiness, 10⁻⁵ for the
Obukhov length and 5 × 10⁻⁵ for the temperature scale, the value nearest
0, which follows the skin temperature of the data, given to seven
digits; its ten passes, written as a loop over the formulations,
to 10⁻¹².

The profile functions of Monin-Obukhov similarity integrate the gradient
functions, ψ(ζ) = ∫₀^ζ (1 − φ(x))/x dx (Paulson, 1970), and nomogram
derives one from the other (`nomogram.similarity`): `profile_function`
integrates a gradient function in closed form with SymPy, branch by
branch for a piecewise definition, checks the closed form against a
numerical quadrature, and refuses where there is none in the syntax of
expressions; `gradient_function` differentiates back, φ = 1 − ζ dψ/dζ.
Both give ordinary formulations, derived by nomogram. Against the pairs
of the catalog: the integral of the gradient function of Businger and
Dyer is the form of Paulson the IFS takes, to 10⁻¹⁵; those of Beljaars
and Holtslag (1991) are the profile functions the IFS takes in stable
conditions, those of SHEBA for heat, of Cheng and Brutsaert and of
Businger (1985) theirs, to 10⁻¹⁵. The gradient functions the IFS takes
in stable conditions are not those its profile functions integrate: at
ζ = 0.1, their integrals depart from them by +1.6 % for momentum and
+78 % for heat. For SHEBA's gradient function for momentum, SymPy writes
the integral with complex roots of unity: refused, though its profile
function is that integral, by quadrature, to 10⁻¹⁰. The mean profile
function Fairall et al. (1978) print in their appendix B departs from the
integrals of their gradient functions, by −18 % at ζ = −1 for the wind;
their equation 20, implicit in ζ through the profile functions, is
solved as a system with the integrals.

## 7. What the tests guarantee, and what they do not

They guarantee that:

- every entry of the catalog loads and is consistent (declared
  identifiers, units applicable to their quantity kinds, references
  present, dimensional homogeneity of quantity equations, a unit for
  every coefficient, consistent with the expression);
- formulations reproduce the published values cited above;
- derived formulations invert their source, both ways;
- a numerical inverse is solved over an interval where its source is
  monotonic, proven or found so on samples, or steps back only at
  junctions, by no more than `STEP_BACK_TOLERANCE` of its value (or
  `step_back` on the input);
- a numerical inverse gives NaN, with a warning, for a target whose
  solutions are a whole interval (a constant branch of a piecewise
  definition, unless the validity domains cut it down to one point) or
  that falls within a gap where its source jumps forward, `solutions()`
  giving the set; within a step back, one of its two solutions;
- the root of an implicit equation is the one root in the interval
  searched, or that of the crossing its formulation states, or NaN with
  a warning;
- the solution of a system by Newton's method satisfies each of its
  equations to 8 machine epsilons, relative to the size of its terms
  (10⁻⁸ where the rounding of terms that nearly cancel stops it, the step
  left below 10⁻¹⁰ of each unknown), or is NaN with a
  warning; the passes of a fixed point report their residual
  (`Solution.residual`) and do not test it;
- the Python examples of the README and of the guides run (those of the
  sea water guide give the values their comments state; some guides show
  excerpts of a longer script, in `docs/examples`, which runs), and the README
  code is the code that drew its plot.

They do not guarantee that:

- a reference marked `to-confirm` is right: that is why it says so;
- a secondary source quoted its original correctly;
- a formulation is physically meaningful outside its domain;
- a numerical inverse is unique where the monotonicity of its source was
  found on samples only: between two samples, a turn goes unseen; nor
  which of the two solutions within a step back it accepts at a junction
  `evaluate` gives (`solutions()` gives both);
- the solution of a system is its only one: Newton's method finds the
  one near its start;
- every root of an implicit equation is seen
  ([the terms](rosetta.md#roots-of-an-implicit-equation)): two critical points of
  the residual within one step of the search grid escape it, as does a
  root closer than 10⁻¹² times its scale to the edge of a region where
  the residual is undefined, other than a relative bound, or closer than
  about 10⁻⁹ of its value to a finite end of the interval searched where
  the residual is not zero to the precision of the data; a jump between
  pieces smaller than a millionth of the residual's change around it is
  taken for a root; a double root on a finite end counts once where the
  curvature of the residual changes within 2⁻²⁰ of the end's scale (a
  kink, a pole); at a junction that moves with an input, a residual
  that reaches zero on one side only and jumps back to the sign it had
  before, its slope keeping its direction, has a root there that goes
  unseen; and a double root is known only to about the square
  root of that precision (some 4 × 10⁻⁶ K for the threshold of contrail
  formation at and near liquid saturation, where it gives the end of its
  interval, T_LM, as long as the residual there is zero to the precision
  of the data);
- a numerical inverse sees a plateau of its source only as a constant
  branch of a piecewise definition: one hidden in a function, as in
  x + sqrt(x²) below 0, or due to rounding, as tanh(x), equal to 1 in
  floats beyond about 19, gives one point of it, as one solution;
- a closed form keeps to the range of its source where no domain bounds
  the input, or where one leaves it unbounded on a side: the inverse of
  sqrt(x), without a domain, is y², which has a value at y = −1 too;
- a monotonicity proven sees a jump that the derivative does not show:
  SymPy simplifies that of atan(sin(x)/cos(x)) to 1, and the function is
  called increasing across x = π/2, where it falls from π/2 to −π/2.

## Contributing to this effort

Pointing to a source, confirming a `to-confirm` reference, or reporting
a discrepancy are among the most valuable contributions: see the
[ways to contribute](../.github/CONTRIBUTING.md#ways-to-contribute) and
the [catalog guide](catalog.md).
