# Rosetta stone: the vocabulary of nomogram

nomogram reuses established vocabularies rather than inventing its own.
This page maps each concept it handles to the terms used by
[QUDT](https://qudt.org/) (the reference vocabulary), the metrology
texts it rests on (SI Brochure, VIM), its dependencies (pint, SymPy),
the domain vocabularies it bridges (CF standard names, OM), the
knowledge graphs of mathematical models and formulas (MathModDB,
Wikidata), and the vocabularies of plans, provenance and process
diagrams its graphs meet (P-Plan, PROV, SSSOM, CiTO, XDSM and the N²
diagram). Where nomogram departs from QUDT, the reason is given.

Versions read: QUDT 3.5.5, CF standard name table 96, SI Brochure 9th
edition, VIM3 (JCGM 200:2012), pint 0.26, SymPy 1.14, mpmath 1.3,
MathModDB 2.0.0 (OWL export of the MaRDI portal), Wikidata properties as
of 21 November 2026; MathModDB 2.0.0 was still its latest release on that
day, and QUDT 3.5.5 and CF 96, the latest releases, were read on
26 December 2026. The MathModDB / Wikidata column gives
only correspondences checked in those versions. P-Plan (revision 1.3),
PROV-O (W3C Recommendation of 30 April 2013), the SSSOM specification,
CiTO and the page of OpenMDAO on the N² diagram were read on 24 November
2026.

## Main table

| nomogram term | QUDT | SI / VIM | pint | SymPy | CF / OM | MathModDB / Wikidata | Notes |
|---|---|---|---|---|---|---|---|
| quantity kind | `qudt:QuantityKind` | kind of quantity (VIM 1.2) | none | none (`Basic.kind`, such as `NumberKind`, is another concept) | CF standard name (narrower); OM `Quantity` subclasses | MathModDB class *quantity kind*; `QUDT quantity kind ID` (P1654, a string). Wikidata P8393 *QUDT quantity kind ID* | `nomogram.semantics.QuantityKind`, with nomogram's scale type, point/difference typing and the bounds its definition admits (`KindBounds`). Two quantities of the same dimension need not be of the same kind (VIM 1.2): pint cannot tell a Celsius temperature from a temperature difference, hence QUDT kinds. A kind is neutral as to the medium, as QUDT's are (a potential temperature, a friction velocity), unless the medium is part of the quantity (`DensityOfMoistAir`, `SeaWaterSalinity`): a CF standard name that names a medium (`air_`, `sea_water_`...) is a *narrow* match of a neutral kind (`air_potential_temperature` for `PotentialTemperature`), *exact* only for a kind that names the same medium. |
| specialization | `qudt:specializationOf` | — | none | none | — | — (MathModDB's `specialized by` relates models and formulas, not kinds) | How nomogram defines kinds QUDT lacks, e.g. the saturation vapour pressure as a specialization of `VapourPressure`, and the one over water as a specialization of it. Such kinds have `origin = "nomogram"` and no IRI yet; their local names are stable, to become the end of persistent IRIs (w3id.org) once nomogram has documentation online. A kind specializes another only when every value of it can feed every input of the other: a quantity that only resembles another gets a *sibling* kind under their nearest common parent, so that neither feeds the other (`FrostPointTemperature` and `DewPointTemperature`). Where QUDT makes a kind the specialization of one whose inputs its values would only approximate, nomogram keeps the taxonomy and declares that the kind never feeds the other (`QuantityKind.never_feeds`: a pressure altitude feeds no geopotential height input) ([catalog.md](catalog.md#specializations-siblings-and-trade-terms)). |
| provisional kind | none: a pull request adding the kind to QUDT | — | none | none | — | — | A kind with no QUDT kind to specialize, admitted only while a pull request adding it to QUDT is open, or merged and awaiting a QUDT release (`QuantityKind.pending`, origin `provisional`): none since QUDT 3.5.5, which added the last two, `MixingLineSlope` and `SaturationVapourPressureSlope`, the slopes of the criterion of contrail formation ([qudt/qudt-public-repo#1621](https://github.com/qudt/qudt-public-repo/pull/1621), [#1622](https://github.com/qudt/qudt-public-repo/pull/1622)), as QUDT 3.5.4 added `KinematicHeatFlux` ([qudt/qudt-public-repo#1612](https://github.com/qudt/qudt-public-repo/pull/1612)). QUDT may adopt such a kind under another name or definition: nomogram then takes QUDT's kind, and a personal catalog that names the provisional kind needs the new name, which the changelog gives. |
| quantity | `qudt:Quantity` | quantity (VIM 1.1): a property of a phenomenon, body or substance | none | `sympy.physics.units.Quantity` (not used; a unit, a constant or a generic quantity) | OM `Quantity` | MathModDB class *quantity*; Wikidata *physical quantity* (Q107715) and its items | The property itself ("the temperature of this air"), not a number. Never a class name in nomogram, to avoid the clash with pint's `Quantity`. |
| quantity value | `qudt:QuantityValue` (`numericValue` + `unit`) | quantity value (VIM 1.19) | `pint.Quantity` (`magnitude` + `units`) | `sympy.physics.units.Quantity` (not used) | OM `Measure` | MathModDB `numeric value` (rare); Wikidata P1181 *numeric value* | nomogram keeps pint's name `quantity` for parameters holding a pint object, and says "quantity value" in prose when the distinction matters. |
| unit | `qudt:Unit` | measurement unit (VIM 1.9) | `pint.Unit` | `sympy.physics.units` (not used) | CF canonical units (UDUNITS strings) | MathModDB `recommended unit of measurement` (used once); Wikidata P8111 *recommended unit of measurement*, P2968 *QUDT unit ID* | pint is the only unit engine; QUDT units are mapped to pint strings and checked by dimension. |
| dimension | `qudt:QuantityKindDimensionVector` (`hasDimensionVector`) | quantity dimension (VIM 1.7) | `dimensionality` | `sympy.physics.units.Dimension` (not used) | — | MathModDB `ISQ dimension` (P1212, MathML); Wikidata P4020 *ISQ dimension* | Same notion; QUDT adds dimension `D` (dimensionless ratio) to tell ratios apart. |
| unit registry | `qudt:SystemOfUnits` (partly) | system of units (VIM 1.13) | `pint.UnitRegistry` | — | — | — | nomogram owns one private registry, `nomogram.units.ureg`, created once and never modified. |
| offset unit | unit with `qudt:conversionOffset` ≠ 0 (`unit:DEG_C`: multiplier 1, offset 273.15) | none: the SI says the degree Celsius equals the kelvin in magnitude; the *quantity* Celsius temperature is offset (SI Brochure 2.3.1) | non-multiplicative unit (`degC`, `degF`) | — | OM: a scale defined by an offset from another | — | QUDT and pint put the offset in the unit, the SI puts it in the quantity. nomogram follows pint for computation and the SI for meaning: `is_offset_unit` tells which units express points of an interval scale. |
| conventional scale | `qudt:Scale` (class only: no instance in the QUDT 3.5.5 vocabularies used) | conventional reference scale (VIM 1.29), for example the International Temperature Scale (ITS-90), formerly IPTS-68, IPTS-48, ITS-27 | none | — | CF names salinity by scale (`sea_water_practical_salinity`, `sea_water_knudsen_salinity`...) | — | `nomogram.model.ConventionalScale`: a quantity-value scale defined by formal agreement, for given quantity kinds, with one reference scale per kind (ITS-90 for temperatures, Reference Salinity for salinity) and a conversion to it: a table, or an expression of the value, possibly through another scale (IPTS-48 by a table to IPTS-68, then ITS-90; Knudsen salinity, then Cox salinity, then Reference Salinity); a scale may hold no conversion (Absolute Salinity, whose anomaly depends on the location). Not QUDT's `ScaleType` (ratio, interval), which is the level of measurement. The scale a formulation was fitted on is stated by the source, inferred from the publication date only (weak: ITS-90 itself took years to be applied) or inferred from numerical evidence. Inputs are taken on ITS-90 and converted before evaluation (table of t90 − t68 from the ITS-90 text); a formulation fitted to formulas on several scales gets none. Neither QUDT nor pint models it, though it shifts saturation vapour pressure by up to 0.09 % between 0 and 100 °C. |
| scale type | `qudt:ScaleType`: `RatioScale`, `IntervalScale`, `OrdinalScale`, `NominalScale` | quantity-value scale (VIM 1.27); ordinal scale (VIM 1.28) | none | — | OM `Scale` | — | `nomogram.units.ScaleType` keeps only ratio and interval, the two the formulas need. The four types come from Stevens (1946). |
| point / difference | `qudt:isDeltaQuantity`, a boolean of `qudt:Quantity` (the quantity in its context), not of the kind; the unit stays the same | — | `degC` versus `delta_degC` | — | OM `Point` versus `Measure` | — | A Celsius temperature is a point; the difference of two points is a difference, expressed in `delta_degC` or `K`. pint refuses to add two points. In a formula each input or output is a point or a difference by definition, so nomogram types it on the variable's kind (`TemperatureDifference`); a nomogram variable plays the role of a `qudt:Quantity`. |
| identifier | none (`qudt:QuantityKind` IRIs identify kinds, not variables) | — | — | name of a `sympy.Symbol`, with `real=True`: a SymPy symbol is its name and its assumptions; the LaTeX printer reads `_`, `__` and a trailing number as subscripts and superscripts | — | MathModDB `in defining formula` (P983) with `symbol represents` (P984): a symbol of a formula tied to a quantity. Wikidata P7235 *in defining formula* with P9758 *symbol represents* | The semantic name of a variable in a formula (`t`, `RH`, `e_s`), stable across notations. |
| symbol | `qudt:symbol`, `qudt:latexSymbol`, `qudt:altSymbol` | quantity symbol (ISO 80000-1) | unit symbol only | `sympy.Symbol` is a *variable*, not a glyph | — | MathModDB `quantity symbol (LaTeX)`, `quantity symbol (string)` (rare); Wikidata P7973, P416 | Ambiguous across vocabularies. In nomogram's prose, "symbol" means the glyph (QUDT sense); the SymPy object is always called "SymPy symbol". |
| notation | none (one `latexSymbol` per kind, plus `altSymbol`) | — | — | `symbol_names` of the LaTeX printer | — | — | A mapping from identifiers to LaTeX symbols, one per author or convention (WMO, ASHRAE...). QUDT has no concept of competing notations: nomogram adds it. |
| citation | none (`dcterms:source`, `qudt:informativeReference` on kinds and units) | — | — | — | — | MathModDB `described by source`; Wikidata P1343 *described by source* | `nomogram.model.Citation`: one appearance of a formulation in a source, with what the source states (equation number, notation, units, validity domains, accuracy, conventional scales of the inputs and of the output). A formulation is written once and cited by each source that gives it; domains of different citations combine by union by default. |
| family | none | — | — | — | — | — | `nomogram.catalog.Family`: one file of the catalog, with the families it requires. A core without dependency, pure families (one domain), aggregates (requires only). Names are nomogram's own; links to the subject vocabularies of each domain (GCMD Science Keywords, PhySH, IEC 60050) go in `matches`, as for quantity kinds. |
| relation | none | — | — | `Relational` (`Eq`, `Lt`...) is another concept; `Equivalent` is logical equivalence | — | MathModDB `approximated by` (B approximates A, the converse of `approximates`); `similar to`, loosely, for a proportionality. Wikidata *proportionality* (Q51379), as an item: no property | `nomogram.model.Relation`: what a source states between two formulations, equivalence, proportionality or approximation, or an equivalence or a proportionality nomogram computes and proves, without a citation (maximum relative deviation over a domain), with its citation; verified by `nomogram.relations.verify` (proven, refuted or unproven; reproduced, held or exceeded; unverified when it cannot be checked as it stands). A deviation nomogram computes without a source is an observation, never a relation. |
| rendering | — | — | — | printer settings (`mul_symbol`, `decimal_separator`, `symbol_names`, `ln_notation`), through a `LatexPrinter` subclass | — | — | `nomogram.display.Rendering`: one formulation displayed in one notation with given `DisplayOptions` (typography). The notation says *which* symbols; the options say *how* they are set (multiplication sign, upright subscripts...). An option set is a `DisplayOptions`, such as the presets `SYMPY` and `DOCUMENTATION`; it is not a matplotlib style sheet (`rcParams`), which sets the visual style of figures and which nomogram leaves alone. |
| expression | `qudt:expression`, `qudt:latexDefinition`, `qudt:mathMLdefinition` | one side of a quantity equation (VIM 1.22) | — | an `Expr` (SymPy calls any `Basic` an expression); the conditions of a piecewise definition are `Relational` | — | MathModDB `defining formula` (P989, MathML); Wikidata P2534 *defining formula* | Written once in restricted Python syntax; LaTeX and MathML are derived, never stored. |
| largest value, `max` | none | — | — | `sympy.Max` (not a `Function` of SymPy; its arguments are a set, put in an order of its own, and those never the largest are dropped); `Heaviside` in its derivative | — | — | `max(a, b, ...)` in an expression, two values or more in one unit; NaN where one of them is (`numpy.maximum`, not `fmax`). |
| piecewise definition | none | — | — | `sympy.Piecewise` (subclassed, never evaluated: conditions kept as written, a power applied to the whole), made of `ExprCondPair`s; `simplify` and `piecewise_fold` return SymPy's class | — | — | `piecewise((expression, condition), ...)` in an expression: each condition an interval of one input, the same for every branch; NaN where none holds. Rendered on one line in a left brace (mathtext has no `cases` environment). Inverted branch by branch when each branch is strictly monotonic on its interval. A catalog entry with `branches` takes its pieces from other formulations (`nomogram.model.Branch`), whose domains apply where their conditions hold. |
| implicit equation | none | measurement model, h(Y, X₁, …, Xₙ) = 0 (VIM 2.48, note 1); an explicit expression is a measurement function, Y = f(X₁, …, Xₙ), and so, "more generally", is an algorithm "yielding … a corresponding unique output quantity value" (VIM 2.49, note 1) | — | `Eq` (an equation object, which SymPy may evaluate to `true` or `false` when built); `solve`, `nsolve` (not used); `rootof(f, index)`, the real roots of a polynomial in increasing order, multiplicities counted, `index` starting at 0 (not used) | — | — | `expression = "left == right"`, the output in either member or both (`Formulation.implicit`, `equation_members`): solved numerically for its output, for each set of inputs, where the physical domains on the output and the bounds of its kind allow, narrowed by `search=`; NaN and a `RootWarning` without exactly one root there, a double root counting once, or, with a crossing (`root = { crossing = "rising" }`, `Formulation.root_crossing`), without exactly one root of that crossing, so that the solving is a measurement function in the VIM's general sense. One output only, where the VIM's model may have several, one equation each (2.48, note 2). Explicit is not closed form: an explicit expression is written so by its source; a closed form is what SymPy finds when nomogram inverts a formulation. Its terms: [Roots of an implicit equation](#roots-of-an-implicit-equation). |
| system | none | measurement model with two or more output quantities, "more than one equation" (VIM 2.48, note 2); multivariate measurement model, h(Y, X) = 0 (JCGM 102:2011, 3.8), implicit when solved for Y (6.3.1.1) | — | `solve` and `nsolve` of a list of equations (not used) | — | — | `nomogram.systems.System`: equations, each given by a formulation of the catalog, in the order the source computes them; unknowns are the variables read before they are given, the others intermediate, the rest inputs; a section of the catalog (`[systems.<key>]`, `Catalog.systems`, `systems_of`). Solved by damped Newton's method with a Jacobian by the chain rule over the exact partial derivatives of each formulation and of the conversions of units (a central difference across conventional scales), or by the passes of the source's fixed point; a chain without a loop, with no unknown, is solved in order; a status for each set of values, "converged", never "unique". |
| formulation | none | — | — | — | — | MathModDB class *formula*; on Wikidata, items of equations with a *defining formula* (P2534) | `nomogram.model.Formulation`: one author's way of computing a quantity kind (Magnus-Tetens, Sonntag 1990...). The alternative formulations of a kind are what nomogram compares; they are grouped by the kind they compute. |
| fixed units | none | numerical value equation (VIM 1.25), as opposed to a quantity equation (VIM 1.22) | — | — | — | — | `Formulation.fixed_units`: the coefficients only hold in the declared units. They are never converted; inputs are converted to the declared unit and scale first (a Fahrenheit point becomes a Celsius point), since with offset scales a formula's result depends on the scale it is written in. The VIM terms are not widely used, hence the plainer name. Quantity equations have their dimensional homogeneity checked when the catalog is loaded. |
| coefficient | none | — | — | — | — | — | Empirical parameter of one formulation (the A, B, C of the Magnus form). Not a physical constant: it has a source and a validity domain. Its unit is declared, or inferred by dimensional analysis (`nomogram.dimensions.infer_units`). |
| physical constant | `qudt:PhysicalConstant`, `qudt:ConstantValue` | — | pint constants (`R`, `k`...) | `sympy.physics.units.quantities.PhysicalConstant` (not used) | — | MathModDB `QUDT constant ID` (P1693); Wikidata P1181 *numeric value* on the constant's item | Constants with a metrological status (specific gas constant of water vapour). nomogram keeps their source (IAPWS-95, CODATA) because values differ between sources. |
| nature of a constant | `qudt:exactConstant` (a boolean); `qudt:standardUncertainty` | defining constant, whose numerical value has no uncertainty (SI Brochure, 2.2); conventional quantity value (VIM 2.12); measured quantity value (VIM 2.10) | none | `Rational` versus `Float` is the exactness of a number, another concept | — | — | `nomogram.model.ConstantNature`: `exact` (a defining constant of the SI, or one derived from them alone: CODATA "exact"), `conventional` (attributed by agreement: g_n, or a value a source adopts) or `measured`. QUDT's boolean says only whether a constant is exact; the VIM separates the two other cases. `PhysicalConstant.uncertainty` is the standard uncertainty the source gives. |
| validity domain | none | — | — | assumptions describe a set of values, not bounds; `Interval`, `solveset(domain=...)`, `continuous_domain` (not used) | — | — | `nomogram.model.ValidityDomain`. Objective domains only: *physical* (where the physics holds) or *stated* by the author or the cited publication, each with its criterion (maximum deviation or uncertainty against a reference) and its source. It bounds inputs and, where the source or physics does, the output (where the source vouches for its results); one end may be open (`[0, inf]`); a relative bound ties a variable to another (`at_most = { T_LC = "T_LM" }`), which ends the root search of an implicit equation value by value. A domain suited to an application is the user's business. Behaviour outside is a parameter of `evaluate` (NaN by default). No vocabulary covers it; nomogram defines it. |
| tolerance (of a validity domain) | none | — (not the maximum permissible measurement error of VIM 4.26, a property of a measuring instrument) | — | — | — | — | `ValidityDomain.tolerance`: how far beyond an end of a stated domain a value is still inside, the maximum deviation of that variable the source states (a fit within 0.1 mK of the formulation it inverts), in the variable's unit, taken as a difference; the absolute tolerance `atol` of numpy's `isclose`, per end. In the geometrical product specifications of manufacturing, a tolerance is the permitted variation of a dimension: another concept. |
| reference | `qudt:Citation`; `qudt:informativeReference`, `qudt:isoNormativeReference` | — | — | — | — | Wikidata items of publications, by DOI (P356) | `nomogram.model.Reference`: bibliographic source of a formulation, constant, domain or notation, with a verification status (`verified` or `to-confirm`). The DOI takes precedence over any other identifier. |
| derivation, inversion | none | — | — | `sympy.solve` (`check=False`, each candidate checked numerically); see also `solveset`, `invert_real`; `diff` for a derivative (`Derivative` stays unevaluated, not used); `integrate` for a profile function | — | MathModDB `linearized by`, `discretized by`, `nondimensionalized by`: derivations of models, of other kinds | `nomogram.similarity.profile_function` and `gradient_function`: a profile function integrated from a gradient function, ψ(ζ) = ∫₀^ζ (1 − φ(x))/x dx, in closed form, and back, φ = 1 − ζ dψ/dζ (`Derivation` method `"integration"`, `"differentiation"`). `nomogram.differentiation.derivative`, and a catalog entry `derivative = { of, with_respect_to, order }`: the derivative of a formulation with respect to one of its inputs, in closed form by `diff`, its source as its part (`Derivation` method `"differentiation"`, with the input and the order), callable by other entries. `nomogram.inversion.invert`: a formulation of one input, inverted. A closed form found by SymPy (after taking logarithms) becomes a formulation with its own expression and LaTeX, branch by branch for a piecewise definition whose branches are strictly monotonic on their intervals; otherwise the inverse is solved numerically, and gives the set of solutions of each target (`NumericalInverse.solutions`, a `SolutionSet`: one point, the interval of a constant branch, two points across a step back, or none). `Derivation` records the source and the method; validity domains are carried through the function, and temperatures return to ITS-90. Its terms: [Monotonicity and inverses](#monotonicity-and-inverses). |
| monotonicity | none | — | — | `is_monotonic`, `is_increasing` (`sympy.calculus.singularities`), not used | — | — | `nomogram.monotonicity.monotonicity`: whether the output of a formulation varies in one direction with one input over a box the caller chooses, proven by interval arithmetic (mpmath's `iv`) in the wide sense, `strict` saying whether it is strict for every value of the other inputs (for one input, no branch is constant; for several, or an implicit equation, the derivative also excludes zero on every sub-box), refuted with a counterexample, or unproven, with its method; the constant branches (`Plateau`) and the jumps forward are listed; the steps back at the junctions of a piecewise definition are measured, relative to the value and by their width on the input. A property nomogram computes, never a validity domain. `nomogram.inversion.invert` requires it of a numerical inverse. Its terms: [Monotonicity and inverses](#monotonicity-and-inverses). |
| definition, identity | `qudt:latexDefinition` (the definition of a quantity kind, as LaTeX text: `$x = m/m_d$`) | quantity equation (VIM 1.22), by which a quantity is defined (VIM 1.12, examples: v = dr/dt) | — | an identity in SymPy's sense is an equation true for all values (`Eq` may give `true`); `Id` is the identity function | — | MathModDB `defining formula` (P989) of a quantity; Wikidata P2534 *defining formula* | `FormulationNature`: a formulation true by definition, or an exact consequence of definitions, cited to a text that prints it; it has no empirical coefficient nor stated domain. Unlike the defining formulas of QUDT (text), MathModDB and Wikidata (MathML), it is evaluable, with units, and cited. A formulation derived by nomogram (`Formulation.derived`) is a composition, branches, calls or a derivative without a citation of their own: its provenance is its `Derivation`. `Formulation.conditions` says under which a formulation holds, as stated (both latent heats at the same temperature), and `PhysicalConstant.conditions` what a value depends on (a latent heat at 0 °C): neither is the condition of a piecewise definition, an interval of one input. |
| assumption | none | — | — | assumptions (`real=True`), another concept | — | MathModDB `assumes`: a model or a formula assumes another formula, the assumption written as a formula (closed system approximation), without a status; here a text with its status, and the names it amounts to | `Assumption`: what a formulation assumes, stated by its source (in the citation), stated by another source, deduced from its form, or suspected; never turned into a validity domain without a criterion. Those several formulations share are a `NamedAssumption`, with a definition, its sources, and those it implies (`implies`). |
| general equation | none | quantity equation (VIM 1.22), in the wide sense: the VIM gives v = dr/dt among its examples | — | `Derivative` and `Eq` are not used: a derivative of a symbol that does not hold the variable is 0 there | — | MathModDB `specialized by`, between formulas; Wikidata, items of equations with a *defining formula* (P2534) | `nomogram.general.GeneralEquation`: a relation written with derivatives, from which formulations come (the hydrostatic equation). It has quantity kinds and no unit, and is never evaluated. `SpecialCase` links a formulation to it, with its conditions, whether it follows exactly, and who says so. Not a governing equation to solve: nomogram solves no differential equation. |
| comparison, composition | none | — | — | substitution on the syntax tree of the text, as `xreplace` (not `subs`, which also does algebra); calls are applied undefined functions (`AppliedUndef`) | — | MathModDB `contains` (a model contains formulas), loosely | `nomogram.comparison`: `compare` gives the relative deviation of formulations of one kind from a reference, or, asked with `kind`, of sibling kinds under it (over ice against over water); `compose` feeds formulations into another, numerically. A composed catalog entry (`composition`) substitutes the expressions of its parts and is an ordinary formulation, with `Derivation` method `"composition"`. An entry may also call formulations in its expression, each at its own arguments (`calls`, `Derivation` method `"calls"`), as a Modelica function call names its arguments. Inputs are matched by quantity kind; the Celsius and thermodynamic temperatures express one state (t = T − 273.15 K) and match the same input, a temperature difference never does. In a composition, a result may feed an input of a more general kind (`specializationOf`): a saturation vapour pressure feeds a vapour pressure input, never the reverse. A composed entry may rename the inputs of one part only (`bind` per part: a potential temperature at two levels), and a part on no conventional scale (an interpolation, a definition) feeds an input on any. `partial` fixes inputs, as `functools.partial` fixes arguments: the two levels of an interpolation scheme, so that schemes compare along the target pressure. |
| search, selection, link | none | — | — | — | — | — | `Catalog.search`: shell-style wildcards matched against the words of every entry (names, symbols in every notation, labels, CF names), without case or accents; field filters; a `Selection` searched again or combined (`&`, `|`, `-`). `uses` / `used_by` follow the links between entries (`Catalog.links`). See [search.md](search.md). |
| cross-check | none | — | — | — | — | — | `[cross_checks]` in the catalog: values of formulations computed once by another implementation, with its version and the date; replayed by the tests (`nomogram.relations.replay`). An observation that two implementations of a printed equation agree on given points, never a source nor a proof. |
| trade term | none | — | — | — | — | — | `nomogram.model.TradeTerm`: a term whose meaning depends on the trade (absolute humidity), recorded as a label pointing to unambiguous kinds, never as a kind. |
| spectral band | none (a kind has no band) | — | — | — | the wavelength coordinate of a variable | — | `Variable.band`, a common name of the electro-optical extension of STAC (`nomogram.semantics.SPECTRAL_BANDS`): `red`, `nir`, `swir16`...; a value of one band feeds no input of another. |
| CF standard name | none | — | — | — | CF standard name, with canonical units | — | The geoscience name of a variable in a data file (`air_temperature`). Linked to a QUDT kind, or to a kind nomogram declares when QUDT has none (`virtual_temperature`, `air_potential_temperature`); one kind may have several CF names, and one CF name may name several kinds that differ only by their scale (`air_temperature`: thermodynamic and Celsius temperatures, since CF allows `degC`). Each link carries its SKOS relation and date: `air_temperature` is a *narrow* match of the thermodynamic and Celsius temperatures (the temperature of air only), so `input="air_temperature"` also finds sea-water formulations, through the broader kind. |
| external match | `qudt:wikidataMatch`, `qudt:siExactMatch`, `qudt:ucumCode`, `qudt:udunitsCode`; SKOS `exactMatch`, `closeMatch`, `broadMatch`, `narrowMatch` | BIPM SI Reference Point | — | — | — | MathModDB `Wikidata QID` (P12), `QUDT quantity kind ID`, `QUDT constant ID` | `nomogram.semantics.ExternalMatch`: target, SKOS relation, date of last verification. QUDT's `wikidataMatch` is imported as a close match, its `siExactMatch` (SI Digital Framework of the BIPM) as an exact match. See "External links". |
| node-link graph | none (the edges of the tree of kinds are QUDT's `specializationOf` and SKOS matches) | — | — | — | — | — | `nomogram.graph`: the tree of kinds, or the equations and variables of a system, as a node-link document of NetworkX (`node_link_data`), with the conventions `protee-node-link/0`. A node is a kind, an external entity (its IRI as `id`), an equation, a variable, the driver of a loop or a source; an edge a specialization, a match, `nomogram:gives` and `nomogram:reads` between equations and variables, `nomogram:iterates` from the driver to the unknowns, or `cito:cites` from an equation to a source; a variable's `role` is `nomogram:input`, `nomogram:unknown` or `nomogram:intermediate`, and a read that closes a loop has the role `nomogram:closing` ([graphs.md](graphs.md); the vocabularies of plans, provenance and process diagrams: [Graphs](#graphs-plans-provenance-and-process-diagrams)). |
| unit definition | `qudt:Unit` with `conversionMultiplier`, `conversionOffset` | — | the pint expression it maps to | — | — | Wikidata P2370 *conversion to SI unit* | `nomogram.semantics.UnitDefinition`: the QUDT record of a unit. Named after Wikidata's description of P2968 ("unit of measure definition according to QUDT") to avoid a clash with `pint.Unit`. |

## Mathematical concepts: nomogram and SymPy

nomogram writes each formula once and hands it to SymPy, which builds
the tree, prints the LaTeX and compiles the numeric function. Several of
nomogram's terms have a SymPy namesake that means something else, and
SymPy names several things nomogram does under names of its own. This
section maps them, as read in SymPy 1.14: its glossary, its source and
the objects themselves.

### Same concept, two names

| nomogram | SymPy | Notes |
|---|---|---|
| expression (`Formulation.expression`, a text) | expression: "any instance of Basic" (glossary); here an `Expr` | nomogram's expression is the text in restricted syntax; `sympy_expression` is the tree. The text is read with `ast` against a whitelist, never with `sympify` or `parse_expr`, which a ruff rule refuses. The conditions of a piecewise definition are `Relational` and `And`, which are `Boolean`, not `Expr`. |
| identifier | name of a `Symbol` | Every identifier becomes `Symbol(name, real=True)`. A SymPy symbol is its name *and* its assumptions: `Symbol("t")` and `Symbol("t", real=True)` are two symbols. |
| input, coefficient, constant | free symbols (`free_symbols`) | SymPy does not tell them apart: all three are symbols of the expression. `Formulation.names` lists them in the order of the numeric function, inputs first. |
| call of a formulation (`calls`) | applied undefined function (`AppliedUndef`, made by `Function("e_w")`) | `written_expression` keeps each call opaque; the developed expression puts the called expression in its place, as `replace` with a `Lambda` would. |
| composition | function composition; in SymPy, `xreplace` of a symbol by an expression | nomogram substitutes on the syntax tree of the text, then parses: the result is that of `xreplace`. Not `subs`, which also does algebra: `(2*x*y).subs(x*y, 5)` gives 10. |
| `bind` | renaming free symbols, `xreplace({old: new})` | Not SymPy's *bound symbols*, the variables of a `Lambda` or an `Integral`. |
| inversion | `solve` (a list; real values through assumptions), `solveset` (a set; real values through `domain`), `invert_real` | nomogram solves the logarithm of the formulation with `solve(..., check=False)` and checks each candidate numerically; a solver that fails, or recurses without end, leaves the inverse to a numerical search. |
| proven monotonicity | `is_monotonic`, `is_increasing`, `is_strictly_increasing` (`sympy.calculus.singularities`) | Not used: read in SymPy 1.14, `is_monotonic` answers `False` for x³ over [−1, 1] and `True` for a function that jumps down between two pieces, and `is_strictly_increasing` `None` for x³. nomogram bounds the derivative by interval arithmetic, with mpmath's `iv` (mpmath, which SymPy requires), and answers [proven, refuted or unproven](#monotonicity-and-inverses). |
| solution set (`SolutionSet`) | the set `solveset` returns (`FiniteSet`, `Interval`, `Union`, `EmptySet`) | The term of SymPy's `solveset`, for the solutions of one target of a numerical inverse; its states: [Monotonicity and inverses](#monotonicity-and-inverses). |
| plateau (`Plateau`) | a piece of a `Piecewise` whose expression is constant in the input; no name of its own | nomogram's term: [Monotonicity and inverses](#monotonicity-and-inverses). |
| system | `solve` or `nsolve` given a list of equations (`nsolve` runs mpmath's multidimensional Newton's method, one point at a time) | Not used: nomogram solves a system of its formulations by a Newton's method vectorised with numpy over the sets of values, with the units and scales of each formulation, and its Jacobian from `diff`. |
| piecewise definition | `Piecewise`, made of `ExprCondPair`s | nomogram's subclass keeps SymPy's class name and is never evaluated: conditions stay as written. `simplify` and `piecewise_fold` return SymPy's own class; `srepr` prints both alike, so it is no round trip. |
| proven equivalence | mathematical equality: `simplify(a - b) == 0`, or `Expr.equals` | `equals` may answer `None`. nomogram simplifies the difference of exact expressions, and again with positive inputs when every bound of the relation is above zero ([relation-verdicts.md](relation-verdicts.md)). |
| duplicate (refused when the catalog is loaded) | structural equality, `==`, after automatic simplification | Equal signatures: structural equality of the canonical `srepr`, inputs renamed by kind and unit, numbers exact, after a numerical prefilter. `exp(ln(x))` and `x` are one tree. |
| notation | the `symbol_names` printer setting | Its keys are SymPy symbols, assumptions included. |
| rendering, display options | printing, printer settings | `mul_symbol` and `decimal_separator` keep SymPy's names; nomogram also sets `ln_notation` and subclasses `LatexPrinter`, whose methods are found by class name (`_print_Piecewise`). |
| numeric function (`compile_numeric`) | `lambdify(..., modules="numpy", cse=True)` | Cached, since compiling is costly and deterministic. Common subexpressions are computed once. Each argument takes a prefix no name of the generated code bears: an identifier `e` would otherwise hide Euler's number. Where no condition of a piecewise definition holds, the generated `select` gives NaN. |

### Same name, another concept

| Term | nomogram | SymPy | Reading |
|---|---|---|---|
| partial | `nomogram.comparison.partial` fixes inputs, as `functools.partial` fixes arguments (partial application) | partial derivative (`Derivative`, printed `\partial`); partial fractions (`apart`) | Say "fix inputs". In mathematics a *partial function* is defined on part of its domain, as a formulation with a validity domain is. |
| sensitivity | `nomogram.sensitivity.sensitivity`: sensitivity analysis, the effect on a result of changes chosen for its inputs | none | Three concepts share the word. The *sensitivity coefficient* of the GUM (JCGM 100:2008, 5.1.3) is a partial derivative, the effect per unit of a small change: `Sensitivity.derivatives` gives it. The *sensitivity of a measuring system* (VIM 4.12) is the change of an indication over that of the quantity measured: a property of an instrument. |
| uncertainty | `nomogram.uncertainty.Uncertainty`: the standard uncertainty of an input, and what was stated (VIM 2.30, 2.35, 2.36) | none | Not the tolerance of a validity domain (`ValidityDomain.tolerance`), nor the range of `sensitivity`, which is a choice. The VIM says *coverage interval* (2.36), not confidence interval. |
| index | `nomogram.sobol.sobol_indices`: Sobol' indices, the shares of a variance; the names `first_order` and `total_order` are those of SciPy | `Indexed`, `Idx`: the index of an array | Not the *first order* of the GUM (JCGM 100:2008, 5.1.2), which is that of a Taylor series. |
| composition | a catalog entry built from formulations; `nomogram.comparison.compose`, numerically | `sympy.compose`: composition of polynomials | nomogram's is the mathematical sense, f∘g. |
| signature | `nomogram.relations.signature`: a SHA-256 fingerprint of the expression, inputs renamed by kind and unit, numbers exact | `Lambda.signature`: the tuple of its arguments, like Python's `inspect.signature` | A structural fingerprint, not a canonical form in SymPy's sense (one way of writing to which every equivalent expression can be brought): two equivalent forms may have two signatures. It rests on SymPy's automatic simplification and `srepr`, hence on SymPy's version. |
| form | `nomogram.relations.form`: the signature with every coefficient and constant replaced by one symbol | — | Automatic simplification may then merge coefficients: `-g / c_pd` has the form −1. |
| relation | a claim between two formulations: equivalent, proportional, approximates | `Relational`: a symbolic equality or inequality (`Eq`, `Lt`...), as in the conditions of a piecewise definition | `Equivalent` is the logical equivalence of two Booleans. |
| identity | `FormulationNature.IDENTITY`: an exact consequence of definitions | an equation true for all values, which `Eq` may evaluate to `true` (`Eq(x + x, 2*x)`); `Id`, the identity function | A proven equivalence is an identity in the mathematical sense. |
| derived, derivation | provenance: `Derivation` records a composition, branches, calls, an inversion or a derivative | derivative (`Derivative`, `diff`) | "Derivative" is kept for d/dx, the result; "derivation" for the provenance, of which differentiation is one method. A false friend in French: *dérivation* is differentiation, *dérivée* the derivative (*dérivée partielle*, a partial derivative); the English derivation, the provenance, is *obtention* or *établissement* of a formula. |
| derivative | in a general equation, `derivative(f, x)` and `partial_derivative(f, x)`: signs, never computed; a catalog entry `derivative`, the computed derivative of a formulation | `Derivative`, which `doit` computes; `diff` | In a general equation, the function is a variable whose dependence is unknown. |
| branch | a piece of a piecewise definition | a branch of a multivalued function (`LambertW(x, k)`, `principal_branch`) | `solve` gives the principal branch only. |
| notation | the symbols of one convention (WMO, ASHRAE...) | `ln_notation`, `root_notation`: typography | SymPy's notations are nomogram's display options. |
| evaluate | numerical evaluation, with units (`Formulation.evaluate`) | automatic simplification at construction (`evaluate=False`), numerical evaluation (`evalf`, `N`), substitution (glossary) | nomogram's `Piecewise` is "never evaluated" in SymPy's first sense. |
| coefficient | an empirical parameter with a published value | `Expr.coeff(x)`: the multiplier of x in a sum | `(3*x + 2).coeff(x)` is 3. |
| constant | a physical constant, with its source | `pi` is a `NumberSymbol`; `Expr.is_constant()` tests independence of the free symbols; `sympy.physics.units.quantities.PhysicalConstant` (not used) | The mathematical constants an expression may use are `nomogram.expression.CONSTANTS` (`pi`). |
| assumption | what a formulation assumes: a text with its status | predicates on a symbol, such as `real=True` | nomogram makes its symbols real, and positive in a proof when every bound of the relation is above zero. |
| domain | validity domain | the `domain` of `solveset` (a set); the coefficient domain of a polynomial (`QQ`) | `continuous_domain` and `function_range` work on sets (not used). |
| kind | quantity kind | `Basic.kind`: `NumberKind`, `BooleanKind`... | |
| exact | `ConstantNature.EXACT`: a defining constant of the SI, or one derived from them alone | a `Rational`, as opposed to a `Float` | `parse_expression(exact=True)` reads 273.15 as 5463/20: exact in SymPy's sense. |
| quantity, dimension, unit | QUDT and pint concepts | `sympy.physics.units`: `Quantity` (a unit of measure, a constant or a generic quantity), `Dimension` | Not used: pint is the only unit engine. |

### Identifiers are also typography

SymPy's LaTeX printer reads a symbol's name (`split_super_sub`): a
trailing number on the base name, or what follows `_`, becomes a
subscript; what follows `__`, a superscript. A modifier (`translate`)
gives its accent when its command is in `LATEX_COMMANDS`: `hat` (`xhat`
reads x̂, the usual mark of an estimate), `bar` (`ubar` reads ū, the
mark of a mean that sources of turbulence tell from a fluctuation u′),
`cal` (`Lcal` reads 𝓛, the Obukhov length of the IFS); others, such as
`bold` or `dot`, are written upright as spelt by nomogram. So `e_s`
reads e_s, `T0` reads T₀, and `a__w` reads aʷ. nomogram keeps that
reading for identifiers no notation covers, sets descriptive subscripts
upright (`upright_symbol`), and writes upright, as spelt, a name SymPy
would print with a command outside `LATEX_COMMANDS`. An identifier is
therefore spelt as it should read: `e2` would read e₂, so the
eccentricity squared of the WGS 84 normal gravity, which the WMO Guide
prints only as a number, is named `e__2` and reads e². `__` also joins
the names nomogram makes for the computation (`A__sonntag1990_magnus`);
the display writes them under the name written in their formulation.

### Equality in three senses

SymPy separates structural equality (`==`, the same tree), the equation
(`Eq`, an object), and mathematical equality (`simplify(a - b) == 0`, or
`equals`). nomogram uses the first to refuse duplicates (equal
signatures) and the third to prove equivalences
([relation-verdicts.md](relation-verdicts.md)). In the text of an
expression, `==` writes the second, an implicit equation, never a
structural equality; nomogram keeps its two members
(`equation_members`) rather than building `Eq`, which would turn an
equation true or false for every value into `true` or `false`.

## Terms of roots, inverses and proofs

nomogram solves implicit equations, inverts formulations and proves
their monotonicity with terms of its own, which the other pages use in
the sense given here. The last column gives the term of the NIST Digital
Library of Mathematical Functions (DLMF) where it was read; a dash means
only that no source has been read for it yet. The DLMF defines several
of these terms for analytic functions of a complex variable; the
formulations of the catalog are real functions of real inputs, often
piecewise.

### Roots of an implicit equation

The residual h = left − right of an implicit equation is sampled in its
unknown over the interval the domains allow, and each root sought
between the samples ([Implicit equations](catalog.md#implicit-equations)).

| Term (API) | In nomogram | DLMF |
|---|---|---|
| zero to the precision of the data | A point where \|left − right\| ≤ 8 ε size: ε the machine epsilon (2.2 × 10⁻¹⁶), size the sum of \|p ∂h/∂p\| over the inputs, coefficients and constants, and of the magnitudes of the terms of both members; a residual exactly 0 is zero whatever the size. An error of a few roundings in each term, data and evaluation alike: such a point is a root even where h keeps its sign. | — |
| double root | A root where the slope of h vanishes too, h touching zero without crossing it: at a critical point, or at a finite end of the interval where the critical point beside it, inside or beyond the end, is a zero to the precision of the data (the threshold of contrail formation at liquid saturation). It counts once, and is of both crossings. A triple root counts once, or twice where it falls on a sample of the grid, where it is taken for a double root. It is known only to about the square root of the precision of a simple root. | a *zero of order* (or *multiplicity*) 2 of an analytic function, the first nonzero coefficient of its Taylor series at z₀ being that of (z − z₀)²; a zero of order 1 is *simple* (§ 1.10(i), read on 27 December 2026) |
| crossing of a root, rising or falling (`root = { crossing = "rising" }`, `Formulation.root_crossing`) | How left − right, as the equation is written, passes through zero at a root as the unknown grows: rising, from below zero to above; falling, from above to below; a double root is both. Swapping the members reverses it. SciPy's `solve_ivp` and MATLAB call it the `direction` of an event, 1 or −1. No root of the crossing, several, a stretch, or a residual undefined around one give NaN and a `RootWarning`. | — |
| stretch | A run of roots that holds both ends of the interval searched, or two exact zeros of the grid where the slope is 0 too: the equation holds to the precision of the data over a whole interval (h identically 0, or a search narrower than the band where a double root holds). It is no root: NaN and a `RootWarning`. | — |
| cell, critical point | A cell is the interval between two samples of the grid on which h is sampled; a critical point, a point where the slope h_y vanishes. Where the slope is given (SymPy's derivative of h), each cell where h keeps its sign and h_y changes it holds a critical point, sought as a root of h_y (Rolle's theorem): where h changes sign there, a root lies on either side, which finds two roots closer than the step of the grid. Two critical points in one cell escape. | — |
| kink | A point where the slope of h jumps instead of vanishing, as at a junction that moves with an input: taken as a critical point, each side read at the float next to it, where h may jump too. | — |
| pole | A point where h is unbounded. A change of sign across it is no root: the residual grows there, instead of falling to a millionth of its value at the ends of the bracket, as it does at a root. A root beside a pole in its cell, where the slope keeps its sign across the pole, escapes. A proof of monotonicity requires the function to stay finite: a pole leaves it unproven. | a *pole* of order n of an analytic function: an isolated singularity whose Laurent series has finitely many negative powers, the first being (z − z₀)⁻ⁿ (§ 1.10(iii), read on 27 December 2026). nomogram's sense is wider: ln x is unbounded at 0 without a pole there. |

### Monotonicity and inverses

`nomogram.monotonicity.monotonicity` examines one input of a formulation
over a box; `nomogram.inversion.invert` inverts a formulation of one
input ([approach, section 6](approach.md#6-derived-formulations-are-checked-both-ways)).

| Term (API) | In nomogram | DLMF |
|---|---|---|
| proven, refuted, unproven (`Monotonicity.status`) | Proven: the output never goes against one direction over the whole box, for every value of the other inputs; the derivative, bounded by interval arithmetic (mpmath's `iv`) on sub-boxes halved up to a budget (`BOX_BUDGET`), keeps one sign, a bound at zero counting with the sign of the other, and the function stays finite. An output constant over the whole box is proven, without a direction. Refuted: the derivative has both signs (`at` gives a counterexample), or a junction steps back. Unproven: the bounds stay too wide within the budget, a pole, or a function the method cannot bound. A property nomogram computes, never a validity domain. | — |
| increasing, decreasing, strict (`Monotonicity.direction`, `strict`) | `"increasing"` and `"decreasing"` are meant in the wide sense: the output never goes the other way. `strict` says whether the monotonicity proven is strict for every value of the other inputs. For one input, it is wherever no branch is constant: the derivative of a branch that varies, analytic and proven of one sign, vanishes at isolated points only, so that x³ is proven strictly increasing over [−1, 1]. For several inputs, or an implicit equation, the derivative may vanish over a whole value of another input, so that its bounds must also exclude zero on every sub-box: `False` then means only that strictness is not proven, as for p t³ in t with p between 1 and 2. | f is *increasing* (also *strictly increasing*) on an interval where f(x₁) < f(x₂) for every x₁ < x₂ in it, *nondecreasing* where f(x₁) ≤ f(x₂); either sense is *monotonic*, the first sometimes *strictly monotonic* (§ 1.4(i), read on 27 December 2026). nomogram's `"increasing"` is the DLMF's *nondecreasing*, and, with `strict`, its *increasing*. A derivative ≥ 0 makes a function nondecreasing (§ 1.4(iii)); the DLMF gives no such criterion for the strict sense, which isolated zeros of the derivative do not prevent: x³ is increasing in its sense. |
| junction | The value of an input where one branch of a piecewise definition gives way to the next, at an end of their conditions; on the unknown of an implicit equation, it may move with the other inputs. The grid of the root search samples it; jumps, steps back and kinks happen there. | — (*piecewise continuous*, § 1.4(ii), is a property: continuous save for a finite number of simple discontinuities; a piecewise definition is a way of writing a function, continuous or not) |
| plateau (`Plateau`, `Monotonicity.plateaus`, `PLATEAU_TOLERANCE`) | An interval of the input over which a branch of a piecewise definition is constant, with its value; a target within `PLATEAU_TOLERANCE` (10⁻¹², relative) of that value has the whole interval for solutions. A constant branch is the only plateau seen: one hidden in a function, as x + √(x²) below 0, gives a point. No dependency names it (SymPy, NumPy and mpmath, checked on 26 December 2026): nomogram's term, in its plain sense. | — |
| jump forward, gap (`Monotonicity.jumps`) | At a junction, a jump of the value in the direction of the branches, by more than `JUNCTION_TOLERANCE` (10⁻¹²) of the value: the values it skips are a gap in the image, whose targets have no solution (`"empty"`). Across a jump, the residual of an implicit equation keeps its size: a change of sign there is no root. | a *simple discontinuity*: the limits from each side, f(c−) and f(c+), exist and differ (§ 1.4(ii), read on 26 December 2026) |
| step back (`Monotonicity.steps`, `widths`, `STEP_BACK_TOLERANCE`) | At a junction, a step of the value against the direction of the branches, by more than `JUNCTION_TOLERANCE` of the value: the targets between the two values have two solutions, one on each side (`"pair"`); `widths` gives the interval of the input within which a value is reached twice. A numerical inverse accepts steps back up to `STEP_BACK_TOLERANCE` (10⁻⁴ of the value), or, given `step_back`, up to that width: the published coefficients of the standard atmospheres join their branches to about 10⁻⁵. | a simple discontinuity too (§ 1.4(ii)), whose direction the DLMF does not name |
| closed form, numerical inverse (`invert`, `NumericalInverse`) | A closed form is an expression of the inverse that SymPy finds, after taking logarithms; it becomes a formulation of its own, kept only if the source is strictly monotonic over the values its domains admit, branch by branch for a piecewise definition whose branches are each strictly monotonic. Otherwise the inverse is numerical: solved by bisection once the source is proven monotonic, or found so on samples. Explicit is not closed form: an explicit expression is written so by its source. | — |
| solution set (`NumericalInverse.solutions`, `SolutionSet`) | For each target, its solutions: one point (`"point"`), the interval of a plateau (`"interval"`), two points across a step back (`"pair"`), or none (`"empty"`: beyond the image of the search interval, or within a gap); `"outside"` where the validity domains leave out every solution, `"undefined"` for a NaN target or beyond a scale conversion; with the closedness of each end, and whether it is that of the interval searched. An interval and a point across a step back, more than two points across steps back, and an interval the domains split are not represented. | — |

## Graphs: plans, provenance and process diagrams

The graph of a system ([graphs.md](graphs.md)) describes the plan of a
computation, not one of its runs. Several vocabularies describe such
graphs; the document says which terms of P-Plan its edges correspond to
(`mappings`, in the form of SSSOM).

| nomogram | P-Plan | PROV | XDSM, N² | Notes |
|---|---|---|---|---|
| equation (`nomogram:equation`) | `p-plan:Step` | `prov:Activity` describes a run, not a plan | a component on the diagonal | One formulation, giving one variable, at its rank in the order the source computes. |
| variable (`nomogram:variable`) | `p-plan:Variable` | `prov:Entity` (a value a run produced) | the data that flows off the diagonal | |
| `nomogram:gives` | `p-plan:hasOutputVar`: `skos:exactMatch` | `prov:wasGeneratedBy`, from the entity to the run | an output, on the row of its equation | The mapping is declared in the document, justified by `semapv:ManualMappingCuration`. |
| `nomogram:reads` | `p-plan:isInputVarOf`: `skos:closeMatch` only | `prov:used`, from the run to the entity | an input, in the column of its equation | Close, not exact: a read that closes a loop (`nomogram:closing`) takes the value of the previous pass, which P-Plan does not say. |
| read that closes a loop | — | — | a feedback: a cell below the diagonal | In the order of the source, the reads marked `nomogram:closing` are those below the diagonal, or on it when an equation reads the variable it gives. |
| loop driver (`nomogram:driver`, `nomogram:iterates`) | — (`p-plan:MultiStep` is a step that is itself a plan) | — | the driver, a rounded rectangle that iterates a loop | nomogram gives the passes of the source and its own method (Newton's). |
| citation (`cito:cites`, `locator`) | — | — | — | CiTO's term, the most general (`cito:citesAsSourceDocument` would need the intent of each citation, which the catalog does not record); `locator`, a key of the format, holds the number of the equation in the source. |
| N² matrix | — | — | the design structure matrix, in the convention of XDSM and of OpenMDAO | The literature of design structure matrices has two opposite orientations: XDSM writes the outputs of a component on its row and its inputs in its column, so that a feedback lies below the diagonal. |

### Same name, another concept, in graphs

| Term | nomogram | Elsewhere | Reading |
|---|---|---|---|
| specialization | `qudt:specializationOf`: a quantity kind specializes another, its values feed every input of the other | `prov:specializationOf`: an entity that presents more specific aspects of another (provenance) | Two different relations under one name: nomogram uses QUDT's, between kinds only. |
| used | `nomogram:reads`, a step of the plan reads a variable | `prov:used`, a run used an entity | The plan and the run are distinct: P-Plan for the first, PROV for the second. |
| driver | the node that iterates a loop of a system | XDSM's driver also runs an optimizer or a design of experiments | nomogram's driver only iterates the equations of a system. |

## Reference case: humidity of air

| Variable | QUDT kind | Wikidata | CF standard name | pint unit |
|---|---|---|---|---|
| thermodynamic temperature T | `ThermodynamicTemperature` | Q264647 | `air_temperature` | `K` |
| Celsius temperature t | `CelsiusTemperature` | Q74758530 | `air_temperature` (in `degC`) | `degC` |
| temperature difference | `TemperatureDifference` | — | — | `delta_degC`, `K` |
| dew point temperature T_d | `DewPointTemperature` | — | `dew_point_temperature` | `degC`, `K` |
| air pressure p | `Pressure` | Q39552 | `air_pressure` | `hPa` |
| relative humidity RH | `RelativeHumidity` | Q2499617 | `relative_humidity` | `percent`, `1` |
| vapour pressure e | `VapourPressure` | — | `water_vapor_partial_pressure_in_air` | `hPa` |
| saturation vapour pressure e_s | nomogram kind, specialization of `VapourPressure` | Q2387102 (close) | none | `hPa` |
| absolute humidity (mass concentration of water vapour) | `MassConcentrationOfWaterVapour` | Q76378808 | `mass_concentration_of_water_vapor_in_air` | `g/m³` |
| humidity mixing ratio | `MassRatioOfWaterVapourToDryGas` | Q17232415 | `humidity_mixing_ratio` | `g/kg` |
| specific humidity | `SpecificHumidity` | — | `specific_humidity` | `g/kg` |
| specific energy | `SpecificEnergy` | Q3023293 | none | `J/kg` |

## Ambiguous trade terms

Some terms mean different quantities in different communities. nomogram
records the term as a label, never as a kind, and points to the
unambiguous kinds. Each meaning points to the quantity its source
defines, read with the source's own notes and guidance, not to a kind
that only shares the term; where no kind is that quantity, nomogram
defines one, a sibling of the look-alikes
([catalog.md](catalog.md#specializations-siblings-and-trade-terms)).

| Term | Meaning | Community | Kind (QUDT / ISO 80000-5) | Typical unit | Sources |
|---|---|---|---|---|---|
| absolute humidity | mass of water vapour per volume of moist air (the mixture) | meteorology, physics | `MassConcentrationOfWaterVapour`, v = m/V | g/m³ | AMS Glossary (*vapor density*); ISO 80000-5 as quoted by QUDT; IEC Electropedia |
| absolute humidity | mass of water vapour per mass of dry air | chemical engineering, HVAC, the French term for absolute humidity on psychrometric charts | `MassRatioOfWaterVapourToDryGas`, x = m/m_d | g/kg | Çengel and Boles, *Thermodynamics*, ch. 14; French HVAC teaching material; QUDT's own description of `AbsoluteHumidity` |
| brightness temperature | temperature of the black body of the same radiance at the wavelength considered, the inverse of the Planck law | infrared and microwave remote sensing, CF | `BrightnessTemperature` | K | Stull (2017), eq. 8.2; Randa (2004), p. 7; CF standard name table |
| brightness temperature | temperature the Rayleigh-Jeans law gives for the radiance, proportional to it: 2.1 K lower at 89 GHz and 250 K | microwave radiometry, power definition | `RayleighJeansBrightnessTemperature` | K | Randa (2004), eq. 6; TROPICS ATBD-034 (2021), p. 15 |
| moist static energy | enthalpy of moist air plus the geopotential; its zero, and the enthalpy given to the water that is added, change with the form: only differences within one form have a meaning | meteorology; called moist enthalpy in the IFS documentation | `MoistStaticEnergy` | J/kg | IFS CY49R1, Part IV, eqs. 6.36 and 12.27 to 12.32 |
| extraterrestrial radiation | irradiance of the Sun on a horizontal surface at the top of the atmosphere, averaged over a day | agrometeorology | `DailyExtraterrestrialRadiation` | MJ m⁻² d⁻¹ | FAO-56 (1998), chapter 3, eq. 21 |
| solar constant | irradiance of the Sun normal to its beam at 1 au, outside the atmosphere; it varies with the solar cycle | agrometeorology | `SolarIrradianceOutsideAtmosphere` | W/m² | FAO-56 (1998), chapter 3; CF `solar_irradiance` |
| solar eccentricity, inverse relative distance | (R₀/R)², the inverse square of the Sun-Earth distance in au, not the eccentricity of the orbit nor R₀/R | WMO-No. 8; FAO-56 | `InverseSquareRelativeSunEarthDistance` | 1 | WMO-No. 8 (2024), annex 7.F; FAO-56 (1998), eq. 23 |
| hour angle | negative before the transit, in the morning for the Sun; some solar works take the opposite sign | astronomy, WMO | `HourAngle` | ° | WMO-No. 8 (2024), annex 7.F |
| azimuth | clockwise from north; some astronomical and solar works count it from south, positive westward | navigation, meteorology, CF `solar_azimuth_angle` | `AzimuthOfCelestialBody`, `SurfaceAzimuthAngle` | ° | Reda and Andreas (2008), eq. 45 and 46 |
| elevation, altitude (of a body in the sky) | angle above the horizon, 90° minus the zenith angle; negative below it, not a length; most formulas of nomogram take the zenith angle, true or apparent | astronomy, solar energy, CF `solar_elevation_angle` | `ElevationAngleOfCelestialBody` | ° | Glossary of The Astronomical Almanac; CF standard name table |
| elevation (of a place) | height of the ground above mean sea level | geodesy, WMO | a length, not an angle ([vertical.md](vertical.md)) | m | WMO-No. 8 (2024), chapter 1 |
| planetary albedo | outgoing over incoming solar flux at the top of the atmosphere, clouds and air included | climate, CF `planetary_albedo` | `PlanetaryAlbedo`, not `SurfaceAlbedo` | 1 | CF standard name table |
| net longwave radiation | upwelling minus downwelling thermal flux at the surface, positive for a loss | agrometeorology | `NetUpwardLongwaveFlux` | MJ m⁻² d⁻¹ | FAO-56 (1998), eq. 39 |
| net longwave radiation, net thermal radiation | downwelling minus upwelling thermal flux at the surface, negative for a loss | numerical weather prediction, CF `surface_net_downward_longwave_flux` | `NetDownwardLongwaveFlux` | W/m² | IFS CY50R1, Part IV, 2.8.1 |
| relative shortwave radiation, clear-sky fraction | R_s/R_so, over the radiation of a clear sky | FAO-56 | `RelativeShortwaveRadiation` | 1 | FAO-56 (1998), eq. 39 |
| clearness index | G/G₀, over the radiation at the top of the atmosphere, about 0.75 under a clear sky | WMO | `ClearnessIndex` | 1 | WMO-No. 8 (2024), 8.1.3.2 |
| diffuse fraction | diffuse over global radiation on the horizontal, not over the radiation at the top of the atmosphere | solar energy | `DiffuseFraction` | 1 | Ruiz-Arias et al. (2010), eq. 3 |
| sky clearness, ε | direct normal and diffuse fluxes over the diffuse flux, corrected for the zenith angle: 1 overcast, above 6.2 the clearest | solar energy, Perez | `SkyClearness` | 1 | Gilman et al. (2018), eq. 6.16 |
| optical depth, optical thickness | integral of the extinction along the vertical, not along the slant path | aerosols, radiative transfer | `OpticalDepth` | 1 | WMO-No. 8 (2024), eq. 16.3 |
| optical depth (of a cloud, in the infrared) | optical depth of a cloud that does not scatter with the same emissivity, 1 − ωg of the extinction, not 1 − ω | satellite retrievals of clouds | `EffectiveAbsorptionOpticalDepth` | 1 | NOAA ACHA (2020), eq. 5, 37 and 38 |
| effective size (of ice crystals) | effective radius, 3/4 of the volume over the projected area; or an effective diameter, whose definition and ratio to that radius change with the author | clouds, radiation | `CloudIceEffectiveRadius`, `CloudIceEffectiveDiameter` | µm | ECMWF IFS CY50R1, Part IV, 2.53 and 2.62 |
| reflectivity (of a weather radar) | in current use, the reflectivity factor Z, a sum of sixth powers of diameters per volume; strictly η, a cross section per volume, which depends on the wavelength | radar meteorology | `RadarReflectivityFactor` | mm⁶/m³ | FMH-11 Part B (2005), eq. 5-2 |
| dBZ | unit of the reflectivity factor, 10 log₁₀ of Z over 1 mm⁶/m³; QUDT's `DeciB_Z`, dB(Z), is the Z weighting of a sound level | radar meteorology, CF `equivalent_reflectivity_factor` | `RadarReflectivityFactor` | dBZ | CF standard name table; FMH-11 Part B (2005), glossary |
| differential reflectivity | the ratio of the two reflectivity factors, Z_dr, or its level in decibels, Z_DR | polarimetric radar | `DifferentialReflectivity`, in either unit | 1, dB | JPOLE report (2003), p. 14 |
| attenuation, specific attenuation | decibels per length, the decimal logarithm of a ratio of powers; the extinction coefficient takes the natural one, 0.230 times as large in the same unit of length | radio propagation, ITU-R P.838 | `SpecificAttenuationByRain` | dB/km | ITU-R P.838-3 (2005) |
| visibility | range of a black object against the horizon sky for a contrast of 0.02, 3.91 over the extinction coefficient | numerical weather prediction, optical links | `Visibility` | m | IFS CY50R1, Part IV, eq. 3.156; ITU-R P.1814-1 (2025), eq. 7 |
| visibility, meteorological optical range (MOR) | path that leaves 5 % of the luminous flux, 3.00 over the extinction coefficient; the visibility for 0.02 is 1.31 times as long | meteorology, SYNOP | `MeteorologicalOpticalRange` | m | WMO-No. 8 (2024), Volume I, eq. 9.6 |
| visibility by day | range of a black object against the horizon sky, for a contrast of 0.055 | automatic stations of the United States (ASOS) | `DaytimeVisualRange` | m | Rasmussen et al. (1999), eq. 21 |
| visibility at night | range of a light, of 25 cd for ASOS: in the same air, up to about 2.5 times the range by day when this is short | automatic stations of the United States (ASOS) | `VisualRangeOfLight` | m | Rasmussen et al. (1999), eq. 24 and 25 |
| visibility (for aeronautical purposes) | in one direction, the greater of the range of a black object and of that of a light of about 1000 cd | aviation | `AeronauticalVisibility` | m | WMO-No. 8 (2024), Volume III, 2.3.1 |
| prevailing visibility | the greatest value reached within at least half the horizon circle, or half the surface of the aerodrome: a median over the directions, neither their maximum nor their mean (8 km for 10 km over 90°, 8 km over 100° and 3 km over 170°) | aviation, METAR; surface observations in the United States | none | m | WMO-No. 8 (2024), Volume III, 2.3.2; FMH-1 (2019), 6.4.4 |
| minimum visibility | the shortest of the directions: that of a SYNOP, with national exceptions, and of the METARs of France until 1 November 2005; a METAR adds it to the prevailing one under conditions | meteorology, SYNOP; aviation | none | m | WMO-No. 306 (2019), Volume I.1, FM 12; Météo-France, aviation guide (2006) |
| runway visual range (RVR) | range at which a pilot sees the markings or the lights of the runway; it depends on the lights and on the background | aviation | `RunwayVisualRange` | m | WMO-No. 8 (2024), Volume III, 2.4 |
| deciview | ten times the natural logarithm of the extinction coefficient over 10 Mm⁻¹: a number, no decibel, which takes ten times the decimal logarithm | air quality, regional haze (United States) | `DeciviewIndex` | 1 | 40 CFR 51.301 |
| effective intensity (of a flashing light) | intensity of the steady light just visible at the same distance | aviation, aids to navigation | `EffectiveLuminousIntensity` | cd | Douglas and Booker (1977), eq. 4.28a |
| rain rate, rainfall intensity | depth of water per unit of time, 1 mm/h for 1 kg m⁻² h⁻¹; CF has both the rate and the mass flux, `rainfall_flux` | meteorology, hydrology | `RainfallRate` | mm/h | CF standard name table |
| rainfall intensity | maximum depth of water over a duration, for a return period, divided by the duration: a mean over the duration and a quantile over the years | hydrology, IDF curves | `MaximumMeanRainfallIntensity` | mm/h | Chow 1953; Ulrich et al. 2020 |
| return period, recurrence interval | one over the probability that the maximum of a year reaches the value (annual maximum series, AEP) | hydrology | `ReturnPeriod` | a | Chow 1953, sections 7, 10 and 14 |
| return period, average recurrence interval (ARI) | mean interval between all the events that reach the value (partial duration series, peaks over threshold); for the same value, shorter than the other by 0.5 to 0.6 year from 2 years up | hydrology | `PartialSeriesReturnPeriod` | a | Chow 1953, sections 8, 10 and 16, equation 3 |
| time of concentration | time the runoff takes to reach the outlet from the point whose water takes the longest; on a hydrograph, from the end of the excess rainfall to the inflection of the recession | hydrology | `TimeOfConcentration` | h, min | NRCS 2010, chapter 15, p. 15-3 |
| time to equilibrium | from the beginning of a constant rain to a constant discharge: the time of the wave, shorter than that of the water; some authors call it time of concentration | hydrology | `TimeToEquilibrium` | s, h | Beven 2020, appendix A |
| lag (of a catchment) | from the center of mass of the excess rainfall to the peak of the discharge; some authors count it to the center of mass of the runoff | hydrology | `CatchmentLagTime` for the first, `CentroidLagTime` for the second | h | NRCS 2010, chapter 15, p. 15-3; Nash 1957, p. 116 |
| storage coefficient, K of Muskingum, R of Clark | volume of water held over the discharge, a time; not a resistance, though written R; one over it is the recession coefficient of Maillet | hydrology | `ReservoirTimeConstant` | h, d | Dooge 1973, eq. 56b |
| topographic index, TWI | logarithm of the upslope area per length of contour over the slope of the ground; its value depends on the unit of the area, here in meters | hydrology, TOPMODEL | `TopographicIndex` | 1 | Tarboton 2003, eq. 84 |
| runoff coefficient | in the rational method, peak discharge over the rainfall intensity times the area; elsewhere, volume that runs off over the volume of rain, of a storm or of a year | hydrology, urban drainage | `RunoffCoefficient` for the first, `VolumetricRunoffCoefficient` for a storm (French: coefficient d'apport) | 1 | HEC-22 (2024), eq. 4.1; ASTEE (2017), p. 49 |
| soil moisture, water content | volume of water over the volume of soil; elsewhere a mass over the mass of dry soil, a depth of water in a layer, or a part of the pores | hydrology, numerical weather prediction | `SoilWaterContent` for the volumes, `SoilWaterDepth` for the depth, `DegreeOfSaturation` for the part of the pores | 1, mm | IFS CY50R1, Part IV, table 8.8; Brooks and Corey 1964, p. v |
| suction, matric potential, pressure head (of a soil) | the capillary pressure as a height of water: the suction is positive, the matric potential negative in an unsaturated soil; the pressure head is negative too, though some texts count it positive | soil physics | `SoilSuctionHead`, positive | m | IFS CY50R1, Part IV, p. 185 (negative potential) and 186 (positive head); Tarboton 2003, p. 5:9 |
| bubbling pressure, air-entry pressure, saturated matric potential | suction at which a power law of the retention reaches saturation | soil physics | `AirEntrySuctionHead` | m | Brooks and Corey 1964, p. 4; IFS CY50R1, Part IV, eq. 8.88 |
| permeability, hydraulic conductivity | the conductivity, a speed, depends on the fluid; the intrinsic permeability, an area, on the medium only; the relative one is a ratio | soil physics, hydrogeology, petroleum | `HydraulicConductivity`, `HydraulicPermeability`, `RelativePermeabilityToWater` | m/s, m², 1 | Brooks and Corey 1964, p. v, for the permeabilities; IFS CY50R1, Part IV, p. 183, for the conductivity |
| infiltration rate | the capacity, what the soil could take in, or what does infiltrate, the least of the capacity and of the rain | hydrology | `InfiltrationCapacity` for the first | mm/h | Rossman and Huber 2016, p. 89, eq. 4-2 |
| b (of a soil) | exponent of the retention curve of Clapp and Hornberger, or shape of the infiltration capacity over a grid box, in the Arno and VIC schemes | land surface models | `ClappHornbergerExponent`, `InfiltrationCapacityShapeParameter` | 1 | IFS CY50R1, Part IV, eq. 8.88 and 8.93 |
| potential evapotranspiration, potential evaporation | what a surface that lacks no water gives to the air; the surface differs between works: short grass, a taller crop, open water, or none said | hydrology, agrometeorology | `PotentialEvapotranspiration`, and below it `ReferenceEvapotranspiration`, `TallReferenceEvapotranspiration` and `OpenWaterEvaporation` | mm/d | McMahon et al. 2013; Pereira et al. 2025, p. 6, which advises against the term, for its several definitions |
| reference evapotranspiration, ETo, ET₀ | that of a grass 0.12 m high; ETr is that of a crop 0.50 m high | agrometeorology, irrigation | `ReferenceEvapotranspiration`, `TallReferenceEvapotranspiration` | mm/d | Pereira et al. 2025, eq. 2.4; McMahon et al. 2013, eq. S5.19 |
| aridity index | precipitation over potential evapotranspiration for the UNEP: small where it is dry; the inverse in the works after Budyko: large where it is dry | climatology, hydrology | `UnepAridityIndex` for the first | 1 | Pereira et al. 2025, box 2.4; McMahon et al. 2013, p. 1345 |
| actual evapotranspiration | what a surface or a catchment does give to the air, limited by the water it holds | hydrology | `MeanAnnualActualEvapotranspiration` for a catchment over many years, `ActualCropEvapotranspiration` for a crop on a day | mm/a; mm/d | McMahon et al. 2013, eq. 25; Pereira et al. 2025, eq. 8.2 |
| heat index | sum over the year of a power of the monthly temperatures; elsewhere, the temperature that the human body feels in a humid air | hydrology; weather services | `AnnualHeatIndex` for the first | 1 | McMahon et al. 2013, eq. S9.3 |
| snow depth, snowfall depth, snow water equivalent (SWE) | the thickness of the snow on the ground, or the depth of water it would give once melted; a snowfall is given either as a thickness of fresh snow or as a depth of water | hydrology, weather services | `SnowDepth` for the thickness, `SnowWaterEquivalent` for the water of the snow on the ground, `SnowfallDepth` for the water of the snow that falls | m, mm | USACE 1998, p. 10-2; McCabe and Markstrom 2007, p. 1 |
| snow density | mass over volume; often a percentage of the density of the water: 20 % is 200 kg/m³ | hydrology | `SnowDensity`, `FreshSnowDensity` for the snow that has just fallen | kg/m³ | USACE 1998, p. 10-2; Vionnet et al. 2012, eq. 1 |
| day of the year | counted from 1 January; from 1 October, the start of the water year, in works on the snow, under the same symbol DOY | hydrology | `DayOfWaterYear` for the second | 1 | Hill et al. 2019, p. 1774 |
| n of Manning, roughness coefficient | a number that keeps its value in meters and in feet, or a quantity in s/m^(1/3) or ft^(1/6), according to the work; its inverse is the coefficient of Strickler | hydraulics | `ManningRoughnessCoefficient`, a pure number, for a channel; `SheetFlowRoughnessCoefficient` for a sheet flow, larger | 1 | Arcement and Schneider 1989, glossary; HEC-22 (2024), eq. 6.5; the other forms, common usage |
| friction factor, f, λ | that of Darcy and Weisbach, four times that of Fanning | hydraulics, chemical engineering | `DarcyWeisbachFrictionFactor` | 1 | USBR 2001, eq. 2-53; that of Fanning, common usage |
| Froude number | speed of the flow over the speed of long waves; elsewhere its square, or the same ratio with a length of the relief for the flow over a mountain | hydraulics, meteorology | `FlowFroudeNumber` | 1 | HEC-22 (2024), eq. 6.4, for the first |
| stage, gauge height | height of the surface of a river above the zero of its gauge, any level; not the depth of the water | hydrometry | `GaugeHeight`, and `FlowDepth` for the depth | m | Kennedy 1984, p. 6 |
| transmissivity | of an aquifer, conductivity times thickness, an area per time; of the air or a filter, the part of the light that passes, a ratio | hydrogeology; optics | `Transmissivity` for the first | m²/s | Heath 1983, p. 26 |
| storage coefficient, storativity | of an aquifer, water released per area and per fall of the head, a ratio; of a reservoir or a river reach, stored volume over discharge, a time | hydrogeology; hydrology | `StorageCoefficient` for the first | 1 | Heath 1983, p. 28 |
| drawdown | fall of the water level that a well makes, at a distance and a time; corrected, that of a confined aquifer of the same transmissivity | hydrogeology | `Drawdown`, `CorrectedDrawdown` | m | Lohman 1972, p. 12 |
| porosity | all the pores, or only those through which the water flows, the effective porosity | hydrogeology, soil physics | `EffectivePorosity` for the second | 1 | Urumović and Urumović Sr. 2016 |
| crop coefficient, Kc | evapotranspiration of a crop over that of short grass; made for a tall reference (alfalfa), it is smaller; the basal coefficient, Kcb, counts mainly the transpiration, with the little evaporation of a soil whose surface is dry | agrometeorology, irrigation | `CropCoefficient`, `BasalCropCoefficient` | 1 | Pereira et al. 2025, eq. 5.1 and 7.1 |
| psychrometric constant, γ | specific heat of the air times the pressure, over the latent heat of vaporization and the ratio of the molar masses, c_p P/(ε λ): a property of the air, proportional to its pressure | agrometeorology, hydrology | `PsychrometricConstant` | kPa/K | FAO-56 Rev. 1 (2025), eq. 3.3, p. 65; WMO-No. 8 (2024), Volume I, p. 384, has the term, with values from the temperature alone |
| psychrometric constant | c_p/L_v, without the pressure: the water that evaporates into a mass of air cooled by 1 K, at constant pressure and without heat from outside | meteorology | none | (g/kg)/K | AMS Glossary of Meteorology |
| psychrometric constant, psychrometer constant | coefficient of a psychrometer, which depends on the instrument and its ventilation, or its product with the pressure; the WMO prefers psychrometer coefficient | instruments | `PsychrometerCoefficient` without the pressure | K⁻¹ | WMO-No. 8 (2024), Volume I, p. 167; FAO-56 Rev. 1 (2025), eq. 3.12, p. 72 |
| resistance (to evaporation) | difference of concentration of the vapour over its flux; not the electrical one. That of the air and that of the surface, in series, add up | agrometeorology, land surface models | `AerodynamicResistance`, `SurfaceResistance` | s/m | FAO-56 Rev. 1 (2025), pp. 23 to 26 |
| surface resistance, r_s; canopy resistance, r_c | the first counts the leaves and the soil together, per area of ground; the second the leaves alone; the stomatal resistance is that of a leaf, per area of leaf | agrometeorology, land surface models | `SurfaceResistance`, `CanopyResistance`, `StomatalResistance`; `SoilSurfaceResistance` for a soil without plants | s/m | FAO-56 Rev. 1 (2025), eq. 2.3, p. 26 |
| soil heat flux, ground heat flux, G | positive into the soil in works on evapotranspiration, and in the IFS; check the sign in others | agrometeorology, land surface models | `DownwardSoilHeatFlux`, positive downward | W/m², MJ/(m²·d) | Pereira et al. 2025, p. 93 |
| heat transfer coefficient, h; thermal resistance, insulance | one over the other; some works name a resistance "equivalent heat transfer coefficient": the unit tells | heat transfer, ice growth | `CoefficientOfHeatTransfer` in W/(m²·K), `ThermalInsulance` in m²·K/W | W/(m²·K), m²·K/W | Zhaka et al. 2022, eq. 18 |
| buoyancy flux at the surface of the sea | the buoyancy it loses, or the one it gains, of the opposite sign | physical oceanography | `SurfaceBuoyancyFluxOfSea`, positive for a loss | W/kg, m²/s³ | Kang et al. 2024, eq. A13 (gain) |
| equivalent potential temperature, θ_e | that of a pseudoadiabatic ascent, which drops its water, in most works and codes (Bolton 1980), or of a reversible one, which keeps it; they part by up to some kelvins | meteorology | `PseudoEquivalentPotentialTemperature`, `EquivalentPotentialTemperature` | K | CF `air_pseudo_equivalent_potential_temperature` and `air_equivalent_potential_temperature` |
| CAPE, CIN | sums over the layers a parcel crosses: they depend on its departure (surface, mixed layer, most unstable) and on the temperature used (virtual or not); CIN is positive in the IFS and negative in Stull, whose table 14-7 prints it without the sign | severe weather | `ConvectiveAvailablePotentialEnergy`, `ConvectiveInhibition`; `ParcelBuoyancyEnergyOfLayer` for one layer, negative where the parcel is heavier | J/kg | IFS CY50R1, Part IV, eq. 6.73 and 6.75, pp. 113 and 114; Stull 2017, eq. 14.24, p. 523, and p. 531 |
| lifting condensation level, LCL | a temperature, a pressure or a height; the height counts from the departure level of the parcel, or from the ground | meteorology, aviation | `LiftingCondensationLevelHeight`, from the departure level | m | Stull 2017, eq. 4.16a, p. 93 |
| precipitable water, PW, IWV, TCWV | of a layer or of the whole column; computed with the specific humidity, or with the mixing ratio, which gives about 1 % more at 10 g/kg | meteorology, GNSS | `PrecipitableWater`, `PrecipitableWaterOfLayer` | kg/m², the number of mm of water | IFS CY50R1, Part I, eq. 3.12, p. 38 |
| lifted index, LI; Showalter index, SI, SSI | environment minus parcel at 500 hPa, negative when unstable; the Showalter parcel leaves 850 hPa, the other one the low levels, which the source defines | severe weather | `LiftedIndex`, `ShowalterIndex` | K | AWS/TR-79/006 (1990), p. 5-35; Stull 2017, table 14-6, p. 531 |
| K index | not a difference: one of its temperatures does not cancel, so that its value holds in degrees Celsius only | severe weather | `KIndex` | K, the number of the Celsius temperatures | AWS/TR-79/006 (1990), p. 5-38 |
| stress function (Jarvis): f, F | factor of the resistance, 1 or more, or of the conductance, from 0 to 1, one over the other; nomogram takes the second | land surface models | `CanopyConductanceFactor` | 1 | IFS CY50R1, Part IV, p. 166; Noilhan and Planton 1989, p. 544 |
| available water, soil water reserve | between field capacity and wilting point over the depth of the roots (total), or the part that a crop takes without stress (readily available); the French RU and RFU | agronomy | `TotalAvailableSoilWater`, `ReadilyAvailableSoilWater` | mm | Pereira et al. 2025, eq. 8.3 and 8.4; RU and RFU, common usage |
| depletion | of the root zone, a depth of water missing; the depletion fraction is a part of the available water; the management allowed depletion also counts the management and the costs | irrigation | `RootZoneDepletion`, `DepletionFraction` | mm; 1 | Pereira et al. 2025, eq. 8.4 and 8.6 |
| Shields parameter, Shields number, θ, τ* | shear stress on a bed over the submerged weight of the grains; with the whole stress, or with the part that the friction of the grains takes | river engineering | `ShieldsParameter`, `GrainShieldsParameter` for the second, `CriticalShieldsParameter` at the start of the motion | 1 | HEC-18 (2012), eq. 4.6; Meyer-Peter and Müller 1948, eq. 26 |
| bedload | grains that roll, slide or leap along the bed, without those that the water holds in suspension; a volume, a mass, or a weight, dry or under water, per time | river engineering | `VolumetricBedloadRate`, per width, `DimensionlessBedloadRate` | m²/s; 1 | Meyer-Peter and Müller 1948, eq. 26 |
| soil loss | what a slope loses, as a mean of many years or in one storm; not the sediment that reaches the river, its yield | soil conservation | `MeanAnnualSoilLoss`, `StormSoilLoss` | t/(ha·a); t/ha | RUSLE2 (2013), eq. 2.1 and 2.3 |
| K factor, soil erodibility | soil lost per unit of rainfall erosivity: its number depends on the unit of the erosivity | soil conservation | `SoilErodibility`, `AnnualRainfallErosivity`, `StormRainfallErosivity` | t·ha·h/(ha·MJ·mm), written as a pure number | RUSLE2 (2013), eq. 2.1 |
| slope (of a hillside) | the tangent of its angle, often as a percentage, or its sine, as in the equations of RUSLE2 | soil conservation | `HillslopeSteepness`, the tangent | 1 | RUSLE2 (2013), p. 9 and 124 |
| mean diameter (of raindrops) | weighted by the mass, D_m, or the diameter that halves the water, D₀; 9 % apart for an exponential distribution | cloud physics, radar | `RaindropMassWeightedMeanDiameter`, `RaindropMedianVolumeDiameter` | mm | Steiner et al. (2004), eq. 9 and 10 |
| VIL, vertically integrated liquid | rain water of a column, from the reflectivity of a radar; not the liquid water path of a cloud, whose droplets such a radar does not see | radar meteorology | `VerticallyIntegratedLiquid` | kg/m² | Stumpf et al. (2004), eq. 1 |
| significant wave height, Hs, SWH | mean of the highest third of the waves counted in a record, H1/3; or four times the standard deviation of the surface, Hm0, about 5 % higher on average | oceanography, marine meteorology | `SignificantWaveHeight` for H1/3, `SpectralSignificantWaveHeight` for Hm0, that of models and most buoys | m | WMO-No. 702 (2018), pp. 13 and 19; IFS CY49R1, Part VII, eq. 10.4 |
| wave age | phase speed at the peak of the spectrum over the wind at 10 m, about 1.2 for a fully developed sea, or over the friction velocity, about 32 | waves, air-sea fluxes | `WaveAge`, `WaveAgeWithFrictionVelocity` | 1 | Edson et al. 2013, p. 1598 |
| maximum wave height | the highest wave of a record; the most probable height of the highest of N waves; or its mean, a little higher | oceanography | `MostProbableMaximumWaveHeight` for the second | m | WMO-No. 702 (2018), eq. 1.27 |
| sea surface temperature, SST | that of the skin, which an infrared radiometer sees; that below the skin, a few tenths of a kelvin warmer, which the algorithms of fluxes take; or that of the water a few metres down, which the sun warms less | oceanography, weather models | `SeaSurfaceSkinTemperature`, `SeaSurfaceSubskinTemperature`, `ThermodynamicTemperature` for the last | K | Kang et al. 2024, pp. 8554 to 8556; COARE 3.6 |
| tide | the sea level of a place, from the harmonic constants of the place; or the equilibrium tide, a few decimetres, of an ocean that would follow the Moon and the Sun at once | oceanography, astronomy | `TidalConstituentHeight` for a part of the first, `EquilibriumTideHeight` | m | Simon 2007, pp. 18 and 128 |
| phase lag of a tidal constituent | G, for Universal Time and the meridian of Greenwich; kappa, for the local time and meridian; g, for the time zone: one is not another | tide tables | `TidalConstituentPhaseLag`, which goes with the time of its argument | ° | Woodworth and Hibbert 2018, p. 711; Simon 2007, pp. 128 and 129 |
| longitude of the lunar node | N, which decreases; or N' = -N, which increases, in the Doodson numbers | tides | `MeanLongitudeOfLunarAscendingNode` for N | ° | IERS Conventions 2010, eq. 5.43; Simon 2007, p. 115 |
| tidal coefficient, coefficient de marée | half-range of the semidiurnal tide of Brest over its unit of height, times 100 | France | `TidalCoefficient` | 1 | Simon 2007, pp. 101 and 216 |
| pressure, in the sea | sea pressure, 0 at the surface; or absolute pressure, 10.1325 dbar higher | oceanography | `SeaPressure` for the first | dbar | TEOS-10 Manual, section 2.2 |
| density anomaly, sigma | density of sea water less 1000 kg/m3: at its pressure; sigma-t at a sea pressure of 0; sigma-theta there too, from the potential temperature | oceanography | none: `SeaWaterDensity` and `SeaWaterDensityAtAtmosphericPressure` are whole densities | kg/m³ | Fofonoff and Millard 1983, p. 16, for the first |
| N2, stratification of the sea | square of the buoyancy frequency, from two parcels brought to the same pressure; the densities of the place would count the compression | oceanography | `SquareOfBruntVaisalaFrequency` | s⁻² | TEOS-10 Manual, eq. 3.10.2 |
| fetch | distance over the water the wind has blown along; or the equivalent fetch of a duration, which gives the same waves | oceanography | `Fetch` for both | m | Coastal Engineering Manual, pp. II-2-47 and II-2-48 |
| wave spectrum E(f) | density of the variance of the elevation, in m²/Hz, often called energy; over the angular frequency, smaller by 2 pi | oceanography | `WaveVarianceSpectralDensity` for the first | m²/Hz | WMO-No. 702, pp. 16 to 18 |
| alpha, in the spectrum of the waves | Phillips parameter, 0.0081 for a fully developed sea; not the Charnock coefficient, often written alpha too | oceanography | `PhillipsParameter`, `CharnockCoefficient` | 1 | WMO-No. 702, p. 20; Hasselmann et al. 1973, p. 32 |
| depth, of a survey | measured from the surface at an instant; or reduced, from the datum, as on a chart, negative where the bottom dries | hydrography | `MeasuredDepth`, `ReducedDepth` | m | IHO S-44, section 3.2; C-13, p. 275 |
| TVU, THU | the uncertainty a survey achieves; or the largest one an order of survey accepts, TVUmax | hydrography | `TotalVerticalUncertainty`, `MaximumAllowableVerticalUncertainty` and their horizontal siblings | m | IHO S-44, sections 2.6 and 3.2.3 |
| dynamic height, dynamic topography | the geopotential anomaly of a layer over 10 m/s² or over g, in dynamic metres or metres; or the height of the sea above the geoid, which altimetry gives | oceanography | `GeopotentialAnomalyOfSeaLayer` for the first before its division, `EastwardSeaSurfaceSlope` and `NorthwardSeaSurfaceSlope` for the slopes of the second | m²/s², 1 | Stewart 2008, pp. 155 and 160 to 163 |
| heat content of the sea | rho c_p T over a layer, T in °C: from the Conservative Temperature, or from the potential one; its zero is at 0 °C | oceanography, climate | `HeatContentOfSeaLayer` | J/m² | Griffies et al. 2016, p. 3246 |
| steric | change of the height of the sea that comes from its density, in the global mean or for one column from 0 °C and a Practical Salinity of 35; thermosteric, from its temperature alone; not the change that comes from its mass | sea level | `GlobalMeanStericSeaLevelChange` for the global mean | m | Griffies et al. 2016, p. 3258 |
| Rossby radius, radius of deformation | of a baroclinic mode, tens of kilometres; within 5° of the equator, another definition; the external or barotropic radius, of the depth-mean flow, is far larger | oceanography | `RossbyRadiusOfDeformation` for the baroclinic ones | km | Chelton et al. 1998, p. 434 |
| cabbeling | contraction on mixing: the thermal expansion of water grows with the temperature, and two waters of the same density mix into a denser one | oceanography | none; the term in Theta² of the simplified equations of state | – | Roquet et al. 2015, pp. 2565 to 2567 |
| thermobaricity | growth of the thermal expansion of sea water with the pressure | oceanography | none; the term in Theta z of the simplified equations of state, and one in S z in that of NEMO | – | Roquet et al. 2015, pp. 2565 to 2567 |
| vertical diffusivity, mixing coefficient (ocean models) | rate at which turbulence mixes: of the momentum, a viscosity; of the heat and the salt, a diffusivity; the two may differ | ocean models | `VerticalEddyViscosity`, `VerticalEddyDiffusivity` | m²/s | NEMO 5.0.1, p. 150 |
| bottom drag coefficient | stress over density and square of the speed, the speed at a height to be stated | ocean models, coastal engineering | `BottomDragCoefficient` | 1 | NEMO 5.0.1, p. 167 |
| SOFAR channel, deep sound channel | layer around the depth where sound is slowest, which traps it; its axis is that depth | underwater acoustics | `SoundChannelAxisDepth` for the axis | m | Urick 1979, p. 6-1 |
| critical depth (acoustics) | depth below the axis where the speed of sound is again that of the surface; not that of a flow in a channel, of least energy | underwater acoustics | `CriticalDepthOfSoundChannel` | m | Urick 1979, p. 6-1 |
| grazing angle, angle of incidence (acoustics) | angle of a ray from the horizontal, in underwater propagation; or from the vertical, in hydrographic surveys; their sum is 90° | underwater acoustics, hydrography | `SoundRayGrazingAngle`, `SoundRayIncidenceAngle` | ° | Urick 1979, p. 2-5; C-13, p. 161 |
| skip distance, bounce distance, cycle distance | horizontal distance between two contacts of a ray with the same boundary | underwater acoustics | `SoundSkipDistance` | m | Urick 1979, p. 5-8; Coppens et al. 1979, p. 38 |
| transmission loss, propagation loss | level at 1 m from the source, or at 1 yd in older works, less the level at a range | underwater acoustics | `UnderwaterTransmissionLoss`, from 1 m | dB | Coppens et al. 1979, p. 38 |
| absorption, attenuation (of sound in the sea) | what the water turns into heat; attenuation may add what leaves a duct, given per bounce or per distance | underwater acoustics | `SoundAbsorptionInSeaWater`, `SoundLossPerBounce` | dB/km, dB | Urick 1979, pp. 4-9 and 5-8 |
| mixed layer depth | depth of a threshold of temperature or density from the surface, in an atlas; or depth the exchanges at the surface mix now, the boundary layer | oceanography | `SeaSurfaceBoundaryLayerDepth` for the second | m | Van Roekel et al. 2018, p. 45 |
| mixing efficiency | Rf, the share of the energy of the turbulence that works against the stratification; or Rf / (1 - Rf), the mixing coefficient, 0.2 by usage | oceanography | `TurbulentMixingCoefficient` for the second | 1 | Gregg et al. 2018, p. 9.7 |
| attenuation coefficient (of sea water) | rate at which a beam loses its light, c; or rate at which the irradiance decreases with the depth, K_d, which is smaller | ocean optics | `DiffuseAttenuationCoefficientOfSeaWater` for the second | 1/m | CF, volume_beam_attenuation and volume_attenuation of downwelling |
| euphotic depth | depth where the photosynthetically available radiation is 1 % of that just below the surface | ocean optics, biology | `EuphoticDepth` | m | Gattuso et al. 2020, p. 1699 |
| transparency, water clarity | depth at which a Secchi disk is no longer seen from the surface; not a transmittance | ocean optics | `SecchiDepth` | m | CF, secchi_depth_of_sea_water |
| sigma, s (ocean model) | coordinate from 0 at the surface to -1 at the bottom; not the density anomaly, also written sigma | ocean modelling | `TerrainFollowingCoordinate` | 1 | REMORA documentation, Vertical S-coordinate |
| critical depth, h_c (ocean model) | thickness that controls the stretching of the levels; not that of a flow nor that of a sound channel | ocean modelling | `StretchingThickness` | m | NEMO 5.0.1, p. 298 |
| ice thickness | thickness of the ice where there is some; or volume of ice per area of sea, open water included | sea ice | `FloatingIceThickness`, `SeaIceVolumePerArea` | m | SI3, p. 12 |
| Ekman depth | depth where the current is opposite to that of the surface, pi (2 A/f)^(1/2); or the scale of its decrease, pi times smaller | oceanography, meteorology | `EkmanLayerDepth` for the first | m | Stewart 2008, p. 139 |
| Ekman transport | of mass, the stress over f; or of volume, over the density also | oceanography | `EkmanVolumeTransport` for the second, per unit of width | m²/s | Stewart 2008, pp. 143 and 144 |
| Stokes drift | mean velocity of a particle of water under the waves less that at a fixed point, at the surface or at a depth | waves, oceanography | `SurfaceStokesDriftSpeed`, `StokesDriftSpeed` | m/s | CF, `sea_surface_wave_stokes_drift_speed` |
| phase angle | deviation of a scattered ray, 0 forward | scattering | `ScatteringAngle` | rad | Henyey and Greenstein (1941), p. 76 |
| phase angle | angle between the Earth and the Sun seen from the Moon, 0 at the full Moon | astronomy | `LunarPhaseAngle` | rad | Krisciunas and Schaefer (1991), p. 1034 |
| obscuration (of a solar eclipse) | part of the area of the solar disk hidden, not of its diameter, which is the magnitude of the eclipse | astronomy | `SolarEclipseObscuration` | 1 | IFS CY50R1, Part IV, eq. 2.104 (f_eclip) |
| precipitable water, integrated water vapour | mass of the vapour of a column per unit area; as a depth of liquid water, 1 kg/m² is 1 mm and 10 kg/m² are 1 cm | meteorology, CF `atmosphere_mass_content_of_water_vapor` | `PrecipitableWater` | kg/m² | CF standard name table; Flerchinger et al. (2009), table 1, in centimetres |
| PAR, photosynthetically active radiation | energy received between 0.4 and 0.7 µm | meteorology, CF `surface_downwelling_photosynthetic_radiative_flux_in_air` | `PhotosyntheticallyActiveFlux` | W/m² | CF standard name table |
| PAR, photosynthetic photon flux density (PPFD) | photons received between 0.4 and 0.7 µm, about 4.57 µmol for 1 J of daylight | plant physiology | `PhotosyntheticPhotonFluxDensity` | µmol/(m² s) | Noriega Gardea et al. (2021) |
| reflectance (of a satellite product) | radiance over that of a perfect diffuser lit alike: a reflectance factor, which can exceed 1 | remote sensing | `TopOfAtmosphereReflectanceFactor`, `SurfaceReflectanceFactor` | 1 | Nicodemus et al. (1977), section II.B |
| surface temperature (of the land, from a satellite), LST | temperature of the surface in view, its emissivity and the atmosphere corrected for; the brightness temperature corrects for neither | remote sensing | `LandSurfaceTemperature` | K | Cristobal et al. (2018); CF standard name table |
| emissivity (of a surface) | ratio to the black body in one band of the thermal infrared, or the mean of two bands | remote sensing | `ThermalBandEmissivity` | 1 | Ermida et al. (2020), eq. 2 |
| emissivity (of a surface) | ratio to the black body over the whole thermal spectrum, for a flux | meteorology, CF `surface_longwave_emissivity` | `SurfaceLongwaveEmissivity` | 1 | ECMWF IFS CY50R1, Part IV, 2.4.5 |
| normalized difference water index (NDWI) | (green − near infrared)/(green + near infrared), open water | hydrology | `OpenWaterIndex` | 1 | McFeeters (2013), eq. 3 |
| normalized difference water index (NDWI) | (near infrared − 1.24 µm)/(near infrared + 1.24 µm), water of the leaves | vegetation | `LeafWaterIndex` | 1 | Gao (1996), not read |
| specific humidity | mass of water vapour per mass of moist air | meteorology (CF, NOAA), ASHRAE (γ) | `SpecificHumidity`, q = m/(m + m_d) | g/kg | CF standard name table; ASHRAE Handbook — Fundamentals, ch. 1 |
| specific humidity | mass of water vapour per mass of dry air | engineering textbooks (Çengel: "absolute or specific humidity") | `MassRatioOfWaterVapourToDryGas` | g/kg | Çengel and Boles |
| relative humidity | vapour mole fraction over the one at saturation over water, at the same pressure and temperature | WMO (CIMO), CCT | `RelativeHumidity`, U_w = x_v/x_vw (4.A.15) | % | WMO-No. 8 (2024), Annex 4.A; TEOS-10 manual |
| relative humidity | partial pressure of water vapour over the saturation vapour pressure of pure water, e/e_s; the WMO ratio e'/e'_w takes that of moist air instead, larger by the enhancement factor (about 0.5 % near 1000 hPa) | IUPAC, textbooks, numerical weather prediction, radiosonde manufacturers (Vaisala: with respect to supercooled water below 0 °C) | `RelativeHumidity`, φ = p/p_sat | % | TEOS-10 manual; Bechtold (2015); Vaisala (2013) |
| relative humidity | mixing ratio over its saturation value, r/r_sat, which TEOS-10 calls the WMO definition | TEOS-10, some textbooks | `RelativeMassRatioOfVapour`, ψ = x/x_sat | % | TEOS-10 manual (3.40.2) |
| relative humidity over ice | the same ratios with respect to ice, never a relative humidity over water | WMO (4.A.17) | `RelativeHumidityWithRespectToIce`, a sibling of `RelativeHumidity` under `RelativePartialPressure` | % | WMO-No. 8 (2024), Annex 4.A |
| relative humidity (of a weather model) | over water when warm, over ice when cold, over a mean of the two saturation pressures in between: below 0 °C it is neither of the two above | ECMWF (IFS, ERA5) | `MixedPhaseRelativeHumidity`, their sibling | % | ECMWF IFS CY49R1, Part IV, 7.5.2 |
| wet-bulb temperature | temperature of a parcel cooled to saturation by evaporation into it (thermodynamic) | thermodynamics, ASHRAE, CF | `WetBulbTemperature` (4.A.19) | K, °C | WMO-No. 8, Annex 4.A; QUDT; CF standard name table |
| wet-bulb temperature | reading of the wet bulb of a psychrometer, not identical to the thermodynamic one | instruments (WMO-No. 8, 4.3.1.7) | `PsychrometerWetBulbTemperature` (local) | °C | WMO-No. 8 (2024), 4.3.1.7 and Annex 4.A |

| drag coefficient | force on a body in a flow over the dynamic pressure and a reference area, F/(½ ρ v² A) | fluid dynamics, aerodynamics | `DragCoefficient` (QUDT) | 1 | QUDT |
| drag coefficient | transfer coefficient relating the surface stress to the square of the wind speed at a height, τ = ρ C_M U² | boundary-layer meteorology (CF, IFS) | `SurfaceDragCoefficientForMomentum`, a sibling under `DimensionlessRatio` | 1 | CF standard name table; IFS CY49R1, Part IV, 3.15 and 3.16 |
| neutral drag coefficient | C_UN of Fairall et al., the neutral value of the drag coefficient for the wind, `u_* = C_U^(1/2) U(Z)` | evaporation duct models (Fairall et al. 1978) | `NeutralSurfaceDragCoefficientForMomentum` (local) | 1 | NPS61-78-005, equations 17 and 19 |
| neutral drag coefficient | C_TN of Fairall et al., the neutral value of their "drag coefficient for" the temperature, `T_* = C_T^(1/2) ΔT`; the neutral Stanton number is `(C_UN C_TN)^(1/2)` | evaporation duct models (Fairall et al. 1978) | `NeutralTemperatureScaleCoefficient` (local), a sibling under `DimensionlessRatio` | 1 | NPS61-78-005, equations 17 to 19 |
| gust | peak gust: the maximum over an interval of the wind speed averaged over about 3 s | WMO (CIMO, codes), CF, IFS diagnostics | not entered: a specialization of `Speed` (CF `wind_speed_of_gust`) | m/s | WMO-No. 8 (2024), vol. I, 5.1.1 and 5.8.2; CF standard name table |
| gust | `gust` of the COARE 3.6 code, 'gustiness velocity', β (B_f z_i)^0.333, 0.2 m/s where B_f ≤ 0: not a peak | air-sea fluxes (COARE 3.6 code) | `GustinessVelocity` (local), a sibling of `ConvectiveVelocityScale` under `Speed` | m/s | COARE 3.6 code, lines 155 and 517 to 537 |
| gustiness | the extent of the rapid fluctuations of the wind, measured by peak gusts and standard deviations | WMO (CIMO) | not entered: a property | — | WMO-No. 8 (2024), vol. I, 5.1.1 |
| gustiness | gustiness components: the eddy velocities along three axes (longitudinal, lateral, vertical) relative to the mean wind speed, by their mean magnitudes or their root mean squares (then the intensity of turbulence) | AMS Glossary of Meteorology | not entered: ratios of turbulence | 1 | AMS Glossary, gustiness components (2026) |
| gustiness | `w_g = β W_*`, added in quadrature to the mean wind vector, `S² = u² + w_g²` | air-sea fluxes (COARE) | `GustinessVelocity` (local) | m/s | Fairall et al. (1996), abstract, 15 and 16 |
| gust velocity | the derived equivalent vertical gust velocity (DEVG), 'the instantaneous vertical gust velocity' an aircraft meets, shortened to derived equivalent gust velocity U_de: vertical, a false friend of the gustiness velocity, horizontal and in the mean wind speed | aviation (turbulence reported by aircraft) | not entered | m/s | WMO-No. 8 (2024), vol. III, 3.6.2; AMS Glossary, gust, sense for aircraft turbulence (2026) |
| gust factor | the maximum gust over the mean wind speed of the same period | WMO (CIMO), wind engineering | not entered | 1 | WMO-No. 8 (2024), vol. I, annex of chapter 5 |
| gustiness factor | G = S/U, the mean wind speed over the magnitude of the mean wind vector (`gf` of the COARE code) | air-sea fluxes (Fairall et al. 2003) | not entered | 1 | Fairall et al. (2003), p. 582 |
| gustiness factor | the spread of the wind speed between gusts and lulls relative to the mean wind speed, a measure of the intensity of gusts | AMS Glossary of Meteorology | not entered | 1 | AMS Glossary, gustiness factor (2026) |
| gustiness parameter | β, the coefficient of the convective velocity scale in `w_g = β W_*`: 1.25 (Fairall et al. 1996), 1.2 (COARE 3.6 code) | air-sea fluxes (COARE) | a coefficient (`fairall1996_gustiness_velocity`, `coare36_convective_gust`) | 1 | Fairall et al. (1996), abstract and 16 |
| gustiness parameter | G = S_r/U_r, the ratio Fairall et al. (2003) call the gustiness factor | air-sea fluxes (Edson et al. 2013) | not entered | 1 | Edson et al. (2013), 2 |
| transfer coefficient for heat | C_HN, the value the Stanton number C_H takes in neutral conditions, H = ρ c_p C_H U ΔT | boundary-layer meteorology (IFS, COARE) | `NeutralSurfaceDragCoefficientForHeat` (local) | 1 | COARE 3.6 code, Chn_10 (lines 634 to 636) |
| bulk Richardson number | ratio of buoyancy to wind shear across a layer, g z Δθ_v / (θ_v U²) | numerical weather prediction (IFS) | `BulkRichardsonNumber` (local) | 1 | IFS CY49R1, Part IV, 3.26 |
| bulk Richardson number, BRN | CAPE over half the square of a difference of winds in the lowest 6 km | thunderstorm forecasting | `ThunderstormBulkRichardsonNumber` (local) | 1 | Stull 2017, eq. 14.20; AWS/TR-79/006, p. 5-40 |
| shear, bulk shear | magnitude of the difference of the winds of two levels or layers, in m/s, not a derivative | thunderstorm forecasting | `WindVectorDifference` (local) | m/s | Stull 2017, eqs. 14.17 and 14.21 |
| bulk Richardson number | g ΔT z / (T u² Γ), with the profile coefficient Γ, about 0.1: about ten times the former | evaporation duct models (Jeske, Paulus-Jeske) | `BulkRichardsonNumberOverProfileCoefficient`, a sibling under `DimensionlessRatio` | 1 | NOSC TD 1596 (Paulus 1989), A-4 |
| gradient function for heat (φ_h, φ_T) | dimensionless gradient of temperature, 1 in neutral conditions; the neutral ratio of eddy diffusivities, if any, sits in the profile equation (α_T = 1.35) or in the definition (the neutral Prandtl number b) | numerical weather prediction (IFS, GUST of the NMC), evaporation duct models (Fairall et al., Frederickson et al.), micrometeorology (Dyer and Hicks) | `GradientFunctionForHeat` (local) | 1 | IFS CY49R1, Part IV, 3.21; NPS61-78-005, equation 8 and appendix B; Dyer and Hicks (1970); Long (1984), equation 1.1b |
| gradient function for heat (φ_h, φ_T) | (z/θ_*) ∂θ/∂z with θ_* = −w′θ′/(k u_*): about 0.74 in neutral conditions, the inverse of that ratio | micrometeorology (Kansas experiment) | not entered: it would be a sibling kind | 1 | Businger et al. (1971), equations 3 and 14 |
| contrail factor | C = c_p Δq/Δh_p = G ε/p = EI c_p/[Q(1 − η)], the water vapour mass fraction the exhaust adds per kelvin of plume temperature excess | contrail formation (Schumann 2000) | `ContrailFactor` (catalog, under `InverseTemperature`) | g kg⁻¹ K⁻¹, here K⁻¹ | Schumann (2000), equation 14 |
| contrail factor | G = c_p p EI/[ε Q (1 − η)], the slope of the mixing line, which Gierens calls 'contrail factor or G-factor' | contrail formation (Gierens 2021) | `MixingLineSlope` | Pa/K | Gierens (2021), equation 1 |
| critical temperature | T_c, the highest ambient temperature at which the exhaust, mixed with the ambient air in a given ratio N, saturates the mixture with respect to water | contrail formation (Appleman 1953) | `ContrailCriticalTemperatureAtFixedMixing` (catalog; trade term `critical_temperature`) | K | Appleman (1953), section 5 |
| critical temperature | the highest of these over the mixing ratios, the threshold temperature T_LC; not the temperature of a critical point | contrail formation (Appleman 1953, Figure 4; Schumann 1996) | `ContrailThresholdTemperature` (catalog; trade term `critical_temperature`) | K | Schumann (1996), equation 11 and p. 11 |
| threshold temperature | T_LC, at the relative humidity U of the ambient air; T_LM is its maximum | contrail formation (Schumann 1996) | `ContrailThresholdTemperature` (catalog; trade term `threshold_temperature`) | K | Schumann (1996), equation 11 |
| threshold temperature | T_max, where the saturation curve has the slope G: the maximum threshold temperature of Schumann | contrail formation (Gierens 2021) | `ContrailMaximumThresholdTemperature` (catalog; trade term `threshold_temperature`) | K | Gierens (2021), section 2.5 |
| dilution factor, N | the mass of the plume per mass of fuel burnt: N − 1 of air for one of fuel | contrail formation (Schumann 1996) | not entered | 1 | Schumann (1996), p. 9 and equation 9 (also appendix 1) |
| dilution factor, N | the environment/exhaust ratio, N grams of air for each gram of exhaust gas, 12N for the 12 g of exhaust gases of a gram of fuel: about a twelfth of Schumann's | contrail formation (Appleman 1953) | not entered | 1 | Appleman (1953), pp. 14-15 |
| critical relative humidity | U_LC, r_contr: the relative humidity over liquid water the ambient air must exceed for contrails to form below T_LM; negative where dry air gives contrails | contrail formation (Ponater et al. 2002; Schumann 2012) | `ContrailCriticalRelativeHumidity` (catalog, under `DimensionlessRatio`) | 1 | Schumann (2012), equation 12 |
| critical relative humidity | r_crit, RH_crit: the grid-box mean relative humidity above which a fraction of the box is cloudy | cloud schemes of climate and weather models (Sundqvist et al. 1989, ECHAM; IFS) | `CloudFormationRelativeHumidityThreshold` | 1 | Ponater et al. (2002), equation 3; ECMWF IFS CY50R1, Part IV, 7.19 |

The two meanings of "absolute humidity" differ in dimension (L⁻³M
versus dimensionless), so mixing them is not a small numerical error.
British Standard BS 1339-1:2002 deprecates the term in favour of
"volumetric humidity". No source was found defining absolute humidity
per volume of *dry* air.

Symbols collide as well as terms. ITU-R P.453-14 writes h for an
altitude in its equation 11 (the reference profile, N_0 being
extrapolated to sea level) and for a height above ground in its equation
17 (figure 12). nomogram keeps the identifiers apart (z, z_s, h, with
distinct kinds) and gives each source its own symbols in the notation of
its citation.

Surface-layer scales collide by sign. The IFS defines s_* and q_* by
the surface fluxes, taken positive for an upward flux as its equations
3.10 and 3.20 need, although its equations 3.1 and 3.9 give them the
opposite sign (Part IV, p. 46-48); Fairall
et al. (1978, equation 8) and Frederickson et al. (1994, equation 1)
define T_* and q_* by the profiles, positive when the quantity increases
with height, so that q_* is "almost always negative" over the sea. They
are distinct kinds (`SurfaceLayerScaleOfSpecificHumidity` and the
`SurfaceLayerProfileScaleOf…` kinds), which never feed one another; so
are the scales of temperature and of potential temperature, and of
specific humidity and of mixing ratio.

Vertical coordinates collide most: WMO calls "geopotential" in its
upper-air observations what CF calls the geopotential height (in
standard geopotential metres, not in m² s⁻²); aviation reckons an
altitude from mean sea level and a height from a specified datum (SERA,
the ICAO definitions), both altimetric, read on an altimeter through the
standard atmosphere, "rather than geometric" (SERA's guidance material),
while CF reckons geometric ones from the geoid and from the surface; a
pressure altitude is a geopotential height of the standard atmosphere,
not of the actual one. Even the geopotential metre changed: 9.8 m² s⁻²
until 30 June 1972, the standard geopotential metre of 9.806 65 m² s⁻²
since (ISO 2533, after WMO). [vertical.md](vertical.md) gives the kind of
each coordinate, the trade terms and their sources.

The names of tools are not quantities either. MetPy's "isentropic
interpolation" is a change of vertical coordinate to the potential
temperature: the pressure of each surface found with the temperature
linear in ln p, then the other variables interpolated linearly in the
potential temperature; its "mixed layer" is a
mean by mass over a layer, its "mixed parcel" that mean of the potential
temperature and the mixing ratio brought back to a temperature and a dew
point; its "Exner function" is (p/p_0)^κ, the potential temperature
being T over it. nomogram keeps these names as keywords and in notes, on
formulations of the quantities they compute
([vertical.md](vertical.md#humidity-between-two-levels)).

Over sea water, "about 98 %" is said of three close quantities: the
vapour pressure of sea water relative to pure water at the same
temperature (`RelativeVapourPressureOfSeaWater`), the activity of water
in sea water, which equals the relative fugacity of sea air (TEOS-10
Manual, eq. 3.40.11), and the relative humidity of air in equilibrium
with sea water. They are not the same quantity. The 0.98 of flux
algorithms is applied to the saturation specific humidity (IFS, Beljaars
1998, Fairall et al. 1996) or to the saturation vapour pressure (COARE
code); since q is not linear in e, the two differ slightly.

## Origins, directions and signs

An angle or a flux has no meaning without its origin and its positive
direction. nomogram takes one convention per kind, written in the
description of the kind; the value of a source or a tool that takes
another is converted before it enters a formula.

### Angles

| Kind | Origin and positive direction | Other conventions, and the conversion |
|---|---|---|
| `GeodeticLatitude` | from the equator, positive northward, along the normal to the ellipsoid: the latitude of GNSS receivers and maps | geocentric or astronomical latitude: [below](#latitudes-and-longitudes) |
| `GeocentricLatitude` | from the equator, positive northward, along the line from the centre of the ellipsoid | convert with `wgs84_geodetic_latitude` |
| `Longitude` | from the reference meridian, which passes about 100 m east of the old transit circle of Greenwich, positive eastward | positive westward in FAO-56: change the sign |
| `HourAngle` | from the meridian of the observer, positive westward: negative in the morning for the Sun | the opposite sign in some solar works |
| `Declination`, `RightAscension`, `EclipticLongitude` | equator and equinox of the date; positive northward, and eastward | ICRS or J2000.0, in star catalogues and some ephemerides: apply the precession: in 2026, about 0.35° of right ascension near the equator, more towards the poles, and up to 0.15° of declination |
| `AzimuthOfCelestialBody`, `SurfaceAzimuthAngle` | from true north, clockwise: 90° in the east | from south, positive westward: add 180°; from magnetic north: add the magnetic declination, positive eastward; from grid north: add the convergence of the meridians, counted positive where grid north lies east of true north (check the sign: some agencies take the opposite one) |
| `TrueZenithAngle`, `ApparentZenithAngle` | from the zenith, downward, the zenith being on the normal to the ellipsoid when a geodetic latitude enters; the refraction separates the two | elevation: 90° minus the zenith angle |
| `SurfaceTiltAngle` | from the horizontal facing the sky, 0, to facing the ground, 180° | — |

`SurfaceAzimuthAngle` is the bearing a slope faces, downhill, as CF
`ground_slope_direction`. A wind direction is a bearing from true north
too, but that the wind blows *from* (WMO-No. 8).

The formulas of the Sun and of the Moon give positions seen from the
centre of the Earth. The parallax lowers a body near the horizon by
0.0024° for the Sun, negligible here, and by about 1° for the Moon. The
sidereal time takes UT1; that of the IERS adds the precession, which
counts the Terrestrial Time, to the Earth rotation angle, which does not
start from the equinox. UTC is kept within 0.9 s of it, 0.004° of hour
angle, until 20 May 2027; the leap seconds then stop (28th CGPM, 2026),
and the difference may grow. The equinox of the date is the mean one in
the sidereal time of the catalogue; the true one, with the nutation, is
within 0.005° of it, neglected here.

### Latitudes and longitudes

A latitude is the angle of a line with the plane of the equator; three
lines through the same point give three latitudes.

| Name | Line | Where it is met | In nomogram |
|---|---|---|---|
| geodetic, or ellipsoidal | the normal to the reference ellipsoid, or geodetic vertical | GNSS receivers, maps, every formula of the catalogue that takes a latitude | `GeodeticLatitude` |
| geocentric | the line from the centre of the ellipsoid | orbits of satellites, spherical harmonics | `GeocentricLatitude`; `wgs84_geocentric_latitude` and `wgs84_geodetic_latitude` convert on the ellipsoid |
| astronomical | the plumb line, or astronomical vertical | observation of the stars from a levelled instrument | no kind; differs from the geodetic one by the deflection of the vertical |
| geographic | not a fourth line: the geodetic latitude in cartography (Snyder 1987), a general term for the geodetic and the astronomical ones in hydrography (IHO S-32, 2693); ISO 19111 keeps the word for the reference system | WMO-No. 8, which does not define it but refers positions to WGS 84; Reda and Andreas (2008), whose equations take it as geodetic | `GeodeticLatitude`, unless the source defines another |

- Geodetic and geocentric latitudes are equal at the equator and at the
  poles, and differ by 0.19° at most, near 45°: 21 km on the ground.
  At 48.85° geodetic, the geocentric latitude is 48.66°.
- The geodetic and the geocentric longitudes are equal in the same frame,
  the ellipsoid being of revolution. The astronomical longitude differs,
  by the deflection of the vertical too.
- Two verticals: the geodetic one, normal to the ellipsoid, follows from
  the geodetic latitude and longitude, and the zenith angles, azimuths and
  hour angles computed from them refer to it. A spirit level follows
  the astronomical one, the plumb line. The deflection of the vertical
  between the two is a few arcseconds in general, and can reach 1', or
  0.017° (NOAA): negligible for the radiation on a surface.
- A latitude and a longitude name a point only with their reference
  frame (WGS 84, ITRF, ETRS89, NAD 27...): between two frames the same
  numbers may be a metre or some metres apart, some hundreds of metres for the older
  ones. nomogram does not transform between frames.
- `wgs84_geocentric_x`, `_y` and `_z` give the Cartesian coordinates of a
  point from its geodetic latitude, longitude and ellipsoidal height,
  which is not the altitude ([vertical.md](vertical.md)).

### Shape of the Earth, and values from other tools

- The IFS takes a spherical Earth of radius 6 371 229 m, with a constant
  g of 9.806 65 m s⁻² (CY50R1, Part IV, 12.2). ECMWF uses the geodetic
  latitudes of its data of surface elevation as if they were spherical, so a latitude
  of ERA5 enters as `GeodeticLatitude`, without conversion. The position
  of the Sun in the local sky, and its incidence on a tilted surface,
  depend on the direction of the vertical, which the geodetic latitude
  and longitude give, not on the sphere or the ellipsoid; distances do, by up to 0.6 %, and
  a slope drawn from heights and distances with them.
- Skyfield takes WGS84 geodetic latitudes, longitudes positive eastward
  and azimuths clockwise from north, as nomogram. By default its
  `radec()` gives ICRS coordinates, not those of the date:
  `apparent().radec(epoch="date")` gives the `Declination` and the
  `RightAscension` of nomogram. For the Sun in 2026, the two
  differ by up to 0.4°.
- earthkit-meteo sets the cosine of the solar zenith angle to 0 below the
  horizon; `CosineOfZenithAngle` turns negative there. The two agree by
  day only, and the zenith angle of a night cannot be found from the
  first.

### Fluxes

| Kinds | Positive | Other conventions |
|---|---|---|
| downwelling, upwelling, incoming, outgoing fluxes (`Irradiance`, `Radiosity`) | always: the name gives the direction | — |
| net radiative fluxes `…NetDownward…`, at the surface and at the top of the atmosphere | downward | `NetUpwardLongwaveFlux`, upward, is that of FAO-56 |
| `AtmosphereNetShortwaveAbsorption`, `AtmosphereNetLongwaveAbsorption` | a gain of the atmosphere | — |
| `SurfaceDownwardSensibleHeatFlux`, `SurfaceDownwardLatentHeatFlux`, `SurfaceDownwardWaterVapourFlux` | downward, toward the surface, as the IFS | many works on turbulence and evaporation count them upward: change the sign |
| `KinematicHeatFlux` | upward, as QUDT defines it | opposite to the three fluxes above |

With these signs, the heat a surface gains is the plain sum of its net
radiation, sensible and latent heat fluxes, all positive downward; and
the net flux at the top of the atmosphere is the absorption by the
atmosphere plus the net flux at the surface. A kinematic heat flux
changes sign before it joins them.

## Reading images described in STAC

STAC (SpatioTemporal Asset Catalog) describes images and their files: it
names no quantity, and refers to UCUM or UDUNITS-2 for units and to CF for
the names of variables. nomogram takes from it the common names of the
spectral bands (`Variable.band`). The fields below feed its formulas once
converted; they have no persistent IRI, hence no `ExternalMatch`.

| STAC field | nomogram | Conversion |
|---|---|---|
| `eo:common_name` | `Variable.band` | none: the same names |
| `view:sun_elevation` | `TrueZenithAngle` or `ApparentZenithAngle`, as the producer computes it | 90° minus the elevation |
| `view:sun_azimuth` | `AzimuthOfCelestialBody` | none: from true north, clockwise |
| `view:incidence_angle` | `ViewZenithAngle` | none: at the ground, from the vertical to the satellite; not `IncidenceAngle`, between the Sun and a tilted surface |
| `view:off_nadir` | none | the angle at the satellite, smaller than `ViewZenithAngle` because the Earth is round |
| `view:azimuth` | `Azimuth` | check the direction in the data: from the scene to the satellite, as CF `sensor_azimuth_angle`, or the reverse, 180° away |
| `eo:cloud_cover` | `CloudAreaFraction`, over the scene | divide by 100 |
| `raster:scale`, `raster:offset` | the gain and the bias of a radiance or of a reflectance, as the file holds one or the other | value = scale × number + offset: the offset is added after the scale, unlike `DigitalNumberOffset` |

## Physical assumptions

The assumptions of a formula name physical processes and states whose
words vary between authors. nomogram writes them in one form, given
below, and leaves the variants to the citations, which keep the words of
their source. A test refuses a variant elsewhere in the catalog and in
this documentation. A term followed by a key names an assumption of the
catalog (`[assumptions.<key>]`), whose definition is the one that counts.

| Term nomogram writes | Meaning | Variants left to citations | Sources |
|---|---|---|---|
| adiabatic | Without heat exchanged with the surroundings; in thermodynamics, a process in a thermally insulated system. The word has other meanings, in reaction dynamics among others: a text that uses it says which. The AMS also excludes any exchange of mass. | — | IUPAC A00141; AMS *adiabatic process* |
| isentropic (`isentropic`) | Of constant entropy; in meteorology, of constant potential temperature, the sense of isentropic coordinates and of the interpolation to a potential temperature. A reversible adiabatic process is isentropic. | — | AMS *isentropic* |
| dry adiabatic | Adiabatic, without condensation of water vapour and without liquid water. The dry adiabatic lapse rate, g/c_pd, about 9.8 K/km, is a process lapse rate (below); potential temperature is constant in a layer with this lapse rate. | `dry-adiabatic` | AMS *dry-adiabatic process*, *adiabatic lapse rate* |
| moist adiabatic, saturated adiabatic | Adiabatic, for saturated air that may contain liquid water: reversible when the total water is conserved, pseudoadiabatic when the condensed water leaves. | `moist-adiabatic`, `saturation-adiabatic` | AMS *moist-adiabatic process* |
| pseudoadiabatic | Moist adiabatic, the condensed water removed as soon as it forms, by an idealized instantaneous precipitation: irreversible, and defined for an ascent only. | `pseudo-adiabatic` | AMS *pseudoadiabatic process*, *pseudoadiabatic lapse rate* |
| ideal gas (`ideal_gas`) | A gas whose pressure, volume, amount of substance and temperature follow pV = nRT; its internal energy depends on its temperature only. The gases of the atmosphere are ideal to a very good approximation at normal terrestrial temperatures and pressures. | `perfect gas` | IUPAC I02935; AMS *ideal gas* |
| hydrostatic (`hydrostatic`) | The vertical equation of motion reduced to the balance of the vertical pressure force and gravity, dp/dz = −ρg, the Coriolis, curvature, friction and vertical acceleration terms neglected: an error below 0.01 % for cyclonic-scale motions, of 1 % or more in strong convection or mountain waves. | — | AMS *hydrostatic equation*, *hydrostatic equilibrium* |
| isothermal (a layer: `isothermal_layer`) | At constant temperature. In an isothermal atmosphere in hydrostatic equilibrium, the pressure decreases exponentially with height, and vanishes at no finite height. | — | AMS *isothermal process*, *isothermal atmosphere* |
| lapse rate, vertical gradient | The lapse rate is the decrease of temperature with height, −dT/dz (`LapseRate`, QUDT); the vertical gradient, its derivative, dT/dz (`VerticalTemperatureGradient`), of opposite sign. The AMS tells the environmental lapse rate, the vertical profile at a time and place, from a process lapse rate, followed by a parcel (the dry adiabatic lapse rate). | `lapse-rate` | CF `air_temperature_lapse_rate`; AMS *lapse rate*, *environmental lapse rate* |
| regional fit (`regional_fit`) | The coefficients come from the measurements of a place or of a region, which the text of the assumption names; elsewhere, the formula holds only where the conditions are alike. | — | Reno et al. (2012), section 2.3 |

The AMS entries were read on 1 November 2026, the IUPAC entries in the
online version 5.0.0 of the Gold Book on the same day. ISO 80000-5,
which defines the thermodynamic quantities, was not read for this
glossary.

## QUDT findings

Found while reading QUDT, from version 3.5.2 on; documented here, not
worked around silently. Several were fixed upstream by pull requests
from nomogram: they are kept, with their fix and the version that
carries it.

1. `quantitykind:VaporPressure` is deprecated since QUDT 3.2.0 and
   replaced by `quantitykind:VapourPressure`. nomogram uses the latter.
2. `quantitykind:AbsoluteHumidity` (a specialization of `Density`)
   describes both meanings of the term in its description, and its
   `latexDefinition` is not consistent. nomogram uses
   `MassConcentrationOfWaterVapour` instead: defined by ISO 80000-5,
   matched to Wikidata, consistent with the CF name.
3. `quantitykind:MassConcentrationOfWaterVapour` has the symbol `v`
   but its `latexDefinition` writes `w = m/V`.
4. The description of `quantitykind:SpecificHumidity` (mass of water
   vapour per mass of moist air) says it is commonly written ω in
   psychrometrics; in psychrometrics ω or W denotes the mixing ratio,
   a different quantity.
5. `qudt:isDeltaQuantity` is a boolean of `qudt:Quantity`, not of
   `qudt:QuantityKind`, by design: whether a value is a difference
   belongs to the quantity in its context, and the unit stays the same
   ([QUDT wiki](https://github.com/qudt/qudt-public-repo/wiki/Support-for-measures-of-absolute-values-and-for-intervals-(differences))).
   QUDT also has a `TemperatureDifference` kind. In nomogram the context
   is the formula, so the point/difference typing sits on the kinds of
   its variables and on pint's units; a nomogram variable maps to a
   `qudt:Quantity`.
6. There is no kind for the saturation vapour pressure. nomogram
   defines one as a specialization of `VapourPressure`, the mechanism
   QUDT itself uses.
7. The `latexSymbol` of `ThermodynamicTemperature` is `\Theta`, the
   symbol of the *dimension*, not the usual quantity symbol T. One
   reason why nomogram keeps LaTeX symbols in notations rather than in
   the reference data.
8. Units are declared for general kinds (`qudt:unitForQuantityKind`):
   `unit:DEG_C` for `Temperature`, no SI unit for `VapourPressure` (the
   pascal comes from `Pressure`).
   nomogram makes a unit applicable to a kind when it is declared for
   that kind or one it specializes, then keeps offset units for
   interval-scale kinds only. Without that rule, QUDT would make the
   degree Celsius a unit of the thermodynamic temperature. The other
   temperature points are the exception: QUDT has one kind for each,
   where the air temperature has two, and CF gives them in K while
   empirical formulas give them in degC, so `DewPointTemperature`,
   `WetBulbTemperature` and their parent `Temperature` take both
   (`offset_units="any"`).
9. `MassRatioOfWaterVapourToDryGas` specialized no kind, so the mass
   ratio units (g/kg) did not reach it; it specializes `MassRatio` since
   QUDT 3.5.4 (pull request #1570). `RelativeHumidity` and
   `SpecificHumidity` have no unit 1, CF's canonical unit for both:
   nomogram adds it and lists it in `added_units`.
10. `qudt:wikidataMatch` is a plain annotation, not a SKOS mapping
    property, so its precision is unknown: nomogram imports it as a
    close match. Its description announces IRIs of the form
    `https://www.wikidata.org/wiki/Q…`; the data uses
    `http://www.wikidata.org/entity/Q…`.
11. The symbol of `unit:UNITLESS` was `一`, a CJK ideograph, chosen
    deliberately ([qudt-public-repo#712](https://github.com/qudt/qudt-public-repo/issues/712),
    where `1` and `-` were proposed), until QUDT 3.5.4, which writes `1`.
    The SI Brochure gives the unit one the symbol 1, "rarely explicitly
    written" (9th ed., 2.3.3 and 5.4.7). nomogram writes `1` in its data,
    keeps the override of the extraction script (`SYMBOLS`) as a guard,
    and shows no symbol in its displays.
12. The symbol of `unit:PPM` was `PPM` until QUDT 3.5.4, which writes
    `ppm`, as the SI Brochure (5.4.7), ITU-R P.453 and UCUM (`[ppm]`) do;
    nomogram keeps the override of the extraction script (`SYMBOLS`) as a
    guard.
13. `quantitykind:RefractiveIndex` and `quantitykind:DimensionlessRatio`
    specialize no kind: dimensionless kinds share no common parent by
    `specializationOf` in QUDT, which organizes them under `Dimensionless`
    and `DimensionlessRatio` (`qudt:organizedUnder`). nomogram uses `DimensionlessRatio` as the parent of the
    dimensionless kinds it defines. Since QUDT 3.5.4 (pull request #1565),
    `RefractiveIndex` is organized under `DimensionlessRatio`
    (`qudt:organizedUnder`) without specializing it: nomogram reads it as
    `QuantityKind.organized_under`, which a search by kind follows and
    feeding an input does not.
14. The description of `quantitykind:Altitude` says that altitude or
    height "is defined based on the context in which it is used"; CF is
    precise (`altitude`: above the geoid; `height`: above the surface;
    also `surface_altitude`, `height_above_mean_sea_level`,
    `height_above_reference_ellipsoid`). nomogram follows CF. An altitude
    is on an interval scale (its zero is a reference surface) yet in
    metres: the extraction marks it so (`offset_units=False`), the
    reference surface rather than the unit setting the zero.
15. QUDT also has `quantitykind:ElevationRelativeToNAP`, an elevation
    relative to the Dutch datum: the reference surface is part of the
    meaning of the quantity.
16. QUDT has no kind for the salinity or the chlorinity of sea water;
    `quantitykind:MassFraction` had no per mille or g/kg unit until QUDT
    3.5.4 (pull request #1564), although CF writes salinities in 1e-3 and
    g kg-1. `unit:PSU` has a
    conversion multiplier of 0, the value QUDT gives units without a
    multiplicative conversion (decibel, Beaufort...): Practical Salinity
    is a number defined by a conductivity ratio (Millero 1993, "What is
    PSU?"), and QUDT's own description calls the unit "formally incorrect
    and strongly discouraged". nomogram writes Practical Salinity without
    a unit, as CF (canonical unit 1) and TEOS-10 do, and the Knudsen and
    Cox salinities, mass ratios, in per mille.

17. QUDT had no kind for the geopotential or the geopotential height
    until 3.5.4 (pull request #1594), which adds `Geopotential` under
    `SpecificEnergy`, in m² s⁻² (CF's unit), and `GeopotentialHeight`
    under `Length`, not under `Altitude`, which it must not feed, with
    `PressureAltitude` under it, the geopotential height of the standard
    atmosphere at a pressure. nomogram had declared them; it takes QUDT's,
    and still adds m² s⁻² to `SpecificEnergy` itself. A pressure altitude
    only approximates the geopotential height of an actual atmosphere:
    nomogram keeps it from feeding a geopotential height input
    (`QuantityKind.never_feeds`, declared in the extraction script).
18. `quantitykind:TemperatureGradient` specializes no kind. CF's
    `air_temperature_lapse_rate` is the negative derivative with respect
    to height: QUDT 3.5.4 adds `LapseRate` (−dT/dz) under it, and K/km
    (pull request #1597), where nomogram had declared it; nomogram
    declares `VerticalTemperatureGradient` (dT/dz) as its sibling.
19. QUDT has no kind for the wind speed; `quantitykind:Speed` ("the
    magnitude of velocity") and `quantitykind:Velocity` (an exact match
    of `LinearVelocity`) carry CF's `wind_speed`, `eastward_wind` and
    `northward_wind`, narrower since the wind is the air's.
20. QUDT has no kind for the quantities of the surface layer: the
    Obukhov length, the friction velocity, the roughness lengths, the
    stability parameter, the bulk Richardson number; and it had none for
    a kinematic flux (dimension Θ L T⁻¹, the virtual temperature flux of
    the Obukhov length) until 3.5.4 (point 25). CF names the first
    three. nomogram declares them under `Length`, `Speed` and
    `DimensionlessRatio`, and writes the Obukhov length from the
    surface-layer scales `u_*`, `s_*`, `q_*` rather than from a flux. `quantitykind:RichardsonConstant` is the constant of
    thermionic emission (A m⁻² K⁻²), not a Richardson number; and
    `quantitykind:DragCoefficient` is the drag of a body in a flow, not
    the surface drag coefficient of CF (see the trade terms).
21. `quantitykind:LinearAttenuationCoefficient` declares no unit in
    QUDT 3.5.4: the reciprocal metre is its parent's,
    `AttenuationCoefficient`, which nomogram takes for the extinction
    coefficient of the visibility.
22. `unit:KN`, the knot, is declared for `Velocity` and `LinearVelocity`,
    not for `Speed` (QUDT 3.5.4), whose magnitude it measures as well:
    nomogram adds it to `Speed`, for the wind of the evaporation duct
    model of Paulus (1989).
23. QUDT had no unit of N-units per metre, the unit of the vertical
    gradient of radio refractivity (−0.157 m⁻¹ of N, the critical
    gradient for ducting, Fairall et al. 1978), nor a kind for that
    gradient, until 3.5.4 (pull request #1613), which adds
    `quantitykind:RefractivityGradient`, organized under `InverseLength`
    (point 13), and the units `PPM-PER-M` and `PPM-PER-KiloM`. nomogram
    had declared the unit without an IRI and the kind
    `VerticalRadioRefractivityGradient`, under `InverseLength`; it takes
    QUDT's, under QUDT's name.
24. QUDT states no bound on the values of a kind: `qudt:lowerBound` and
    `qudt:upperBound` belong to its schema of datatypes (ranges of
    integers), and none of the vocabularies uses them (checked on 3.5.3,
    on `main` in November 2026, and on 3.5.4); a sign is only told, in text, by four
    kinds of their own: `NonNegativeLength`, `PositiveLength`,
    `PositiveDimensionlessRatio`, `PositivePlaneAngle`. nomogram declares
    the bounds a definition admits (`KindBounds`), with their criterion,
    in the extraction script for QUDT's kinds.
25. QUDT 3.5.3 labelled `quantitykind:MassFluxDensity` in `en-US` only,
    without the `en` label of its other kinds, and nomogram took its
    parent, `MassPerAreaTime`; QUDT 3.5.4 adds the label (pull request
    #1614), and nomogram takes `MassFluxDensity` for the downward flux of
    water vapour at the surface. QUDT had no kind for a kinematic heat flux
    (K m s⁻¹, issue #1601) until 3.5.4 (pull request #1612):
    `KinematicHeatFlux`, a provisional kind of nomogram until then, for
    the virtual temperature fluxes of the IFS and of COARE 3.6 that the
    free convection velocity and the gustiness take; the covariance of the
    profiles of Beljaars 1992 is not entered yet.
26. QUDT 3.5.4 also adds kinds nomogram had declared, from its pull
    requests: `DensityOfDryAir` and `DensityOfMoistAir` under `Density`
    (#1600), `SpecificLatentHeat` under `SpecificEnergy` (#1578). nomogram
    takes them. QUDT links the two densities to no Wikidata item: nomogram
    keeps the broad link of each to the density of the atmosphere
    (Q1511415), declared in the extraction script.
27. QUDT 3.5.5 adds the two slopes nomogram had declared as provisional
    kinds, from its pull requests: `MixingLineSlope`, the slope of the
    mixing line of contrail formation (#1621), and
    `SaturationVapourPressureSlope` (#1622), both under no parent kind,
    with the units nomogram had given them. nomogram takes them.
28. QUDT 3.5.5 leaves the conventions of directions open.
    `quantitykind:Azimuth` is counted from "a cardinal direction,
    generally north", without its sense of rotation nor which north
    (true, magnetic or grid). `quantitykind:ZenithAngle` names the
    elevation angle as its complement, but QUDT has no kind for it, nor
    for the latitude, the longitude, the declination, the right
    ascension, the hour angle and the angle of incidence
    (`quantitykind:Incidence` is a term of epidemiology). nomogram
    declares the kinds it needs under `PlaneAngle`, or under `Azimuth`,
    with their origin and direction in their description.
29. QUDT tells a received flux from a leaving one (`Irradiance`,
    `Radiosity`), but has no kind for a net flux, whose sign needs a
    direction: nomogram's are under `PowerPerArea`. Among the vertical
    heat fluxes, only `quantitykind:KinematicHeatFlux` states its sign,
    positive upward; `HeatFluxDensity` states none. CF puts the direction
    in the name, which nomogram follows.
30. `quantitykind:CartesianCoordinates` is described for the points of a
    plane, "by a pair of numerical coordinates". nomogram takes it as the
    parent of the three geocentric coordinates X, Y and Z.
31. `unit:YR` is the Julian year, 365.25 days, as pint's `year`; its symbol
    "a" is also that of the are, 100 m², which nomogram does not take.
    `unit:MO` is a twelfth of it, 30.4375 days, which is no month of the
    calendar: nomogram leaves it out, and takes a number of days.
32. QUDT gives the depths of water per unit of time (mm/h, mm/d, mm/a,
    cm/h, m/d, in/h) to `Velocity`; nomogram adds them to
    `quantitykind:VolumetricFlux`, a volume per area and time, and declares
    the L/(s·ha) of the drainage of rain, the in/d, the m²/d of a
    transmissivity, the mm/(d·K) of the melting of snow and the hPa⁻¹,
    which QUDT lacks.
33. Look-alikes in hydrology: `quantitykind:MoistureDiffusivity` is a volume
    per time in QUDT, not the area per time of a diffusivity;
    `quantitykind:Resistance` is electrical, not the resistance to a
    transfer (s/m).
34. `quantitykind:AngularWavenumber` is the reciprocal of the wavelength in
    the words of QUDT, 2π/λ in its formula; nomogram takes 2π/λ, in rad/m or
    in m⁻¹, as wave guides write it.
35. QUDT gives m²/Hz no quantity kind; nomogram adds it to
    `quantitykind:AreaTime`, for the spectrum of the elevation of the sea,
    and declares the kW/m of the power of waves, which QUDT lacks.
36. `quantitykind:GaugePressure` is a `Pressure` in QUDT. The pressure of sea
    water counted from the surface does not feed the input of an absolute
    pressure: nomogram takes `quantitykind:ForcePerArea` as its parent.

CF table 96 names salinities by their scale: `sea_water_knudsen_salinity`,
`sea_water_cox_salinity`, `sea_water_practical_salinity`,
`sea_water_reference_salinity`, `sea_water_absolute_salinity` and
`sea_water_preformed_salinity`, with `sea_water_salinity` for the
unqualified quantity. nomogram keeps one kind, `SeaWaterSalinity`, and
puts these names on its conventional scales.

CF table 96 has no standard name for the saturation vapour pressure
either, and its `relative_humidity` entry has an empty description (it
does not say whether saturation is over water or over ice).

## Wikidata findings

Read on 14 October 2026, and checked again on 21 November 2026.

- Wikidata has two items for absolute humidity in its meteorological
  sense: *absolute humidity* (Q1048298) and *mass concentration of
  water vapour* (Q76378808). QUDT links the second one only.
- Items for the formulations are thin: *Tetens equation* (Q28231917)
  carries two statements (one in October), *saturation vapor pressure*
  (Q2387102) has neither a defining formula (P2534) nor a QUDT
  identifier (P8393).
- *Arden Buck equation* (Q4787919) is described as a group of
  correlations: Buck 1981 and Buck 1996 are narrower than it, which is
  why links carry a relation.
- Read on 28 October 2026: the French labels of *pressure altitude*
  (Q17130615) and of *QNH* (Q3233965) are both "QNE", another Q code,
  which names neither quantity; *lapse rate* (Q66900467)
  is labelled "gradient adiabatique dans l'atmosphère" in French,
  narrower than a lapse rate. *Geopotential height* (Q12432978) had no
  French label. All four were corrected the same day from nomogram's
  account ("altitude-pression", with "QNE" kept as an alias, "QNH",
  "gradient vertical de température", "hauteur géopotentielle"), and
  still read so on 21 November 2026.
- Read on 21 November 2026: *wind gust* (Q3417299, "rafale de vent") is
  a phenomenon, which the gust of WMO and CF, a speed, matches closely;
  Wikidata has no item for the gust factor, the gustiness, or the
  convective velocity scale (the Deardorff velocity).

## External links

A link from a nomogram object to an external vocabulary is an
`ExternalMatch`: target IRI, SKOS relation (exact, close, broad,
narrow) and the date it was last verified. A link belongs to the object
it identifies and is never copied elsewhere: a variable of a formula
has no Wikidata link of its own, it inherits the link of its quantity
kind (the model of Wikidata's P7235 *in defining formula* with its
qualifier P9758 *symbol represents*).

## Sources

- QUDT 3.5.5, <https://github.com/qudt/qudt-public-repo/releases> (CC BY 4.0).
- BIPM, *The International System of Units*, 9th edition, section 2.3.1,
  doi:10.59161/AUEZ1291.
- JCGM 200:2012, *International vocabulary of metrology* (VIM3),
  <https://jcgm.bipm.org/vim/en/>.
- pint, *Temperature conversion*,
  <https://pint.readthedocs.io/en/stable/user/nonmult.html>.
- SymPy, *Printing*, <https://docs.sympy.org/latest/modules/printing.html>.
- American Meteorological Society, *Glossary of Meteorology*, entries
  *adiabatic process*, *isentropic*, *dry-adiabatic process*, *adiabatic
  lapse rate*, *moist-adiabatic process*, *pseudoadiabatic process*,
  *pseudoadiabatic lapse rate*, *ideal gas*, *hydrostatic equation*,
  *hydrostatic equilibrium*, *isothermal process*, *isothermal
  atmosphere*, *lapse rate*, *environmental lapse rate*,
  <https://glossary.ametsoc.org/>, read on 1 November 2026; entries
  *gust*, *gustiness components*, *gustiness factor*, *Deardorff
  velocity*, *free convection scaling*, read on 21 November 2026.
- IUPAC, *Compendium of Chemical Terminology* (the Gold Book), 5th
  edition, online version 5.0.0, 2025: *adiabatic*,
  doi:10.1351/goldbook.A00141; *ideal gas*, doi:10.1351/goldbook.I02935
  (CC BY-SA 4.0).
- SymPy 1.14, *Glossary*,
  <https://docs.sympy.org/latest/explanation/glossary.html>.
- SymPy 1.14, *Solve an Equation Algebraically*,
  <https://docs.sympy.org/latest/guides/solving/solve-equation-algebraically.html>.
- STAC, version 1.1.0, <https://github.com/radiantearth/stac-spec>
  (Apache-2.0), and its extensions `eo` 2.0.0, `view` 1.1.0 and `raster`
  2.0.0, <https://github.com/stac-extensions>, read on 31 December 2026.
- CF standard name table, version 96,
  <https://cfconventions.org/Data/cf-standard-names/96/build/cf-standard-name-table.html>.
- NIST, *Digital Library of Mathematical Functions*, § 1.4, *Calculus of
  One Variable*, <https://dlmf.nist.gov/1.4>, read on 26 and 27 December
  2026.
- Shehu, A., Schembera, B., Schmidt, B., Biedinger, C., Fiedler, J.,
  Reidelbach, M., Koprucki, T. (2025). *MathModDB Ontology and Knowledge
  Graph for Mathematical Models*, version 2.0.0,
  <https://github.com/MaRDI4NFDI/MathModDB> (CC BY 4.0).
- Rijgersberg, H., van Assem, M., Top, J. (2013). Ontology of units of
  Measure and related concepts. *Semantic Web* 4(1),
  doi:10.3233/SW-2012-0069.
- Stevens, S. S. (1946). On the theory of scales of measurement.
  *Science* 103(2684), 677–680, doi:10.1126/science.103.2684.677.
- American Meteorological Society, *Glossary of Meteorology*, "vapor
  density", <https://glossary.ametsoc.org/wiki/Absolute_humidity>.
- Çengel, Y. A., Boles, M. A. *Thermodynamics: An Engineering
  Approach*, chapter 14, "Gas–vapor mixtures and air-conditioning".
- ASHRAE, *Handbook — Fundamentals*, chapter 1, "Psychrometrics".
- Garijo, D., Gil, Y. *The P-Plan Ontology*,
  <https://dgarijo.github.io/Vocabularies/P-PLAN/index.htm> (CC BY 4.0).
- W3C (2013). *PROV-O: The PROV Ontology*, <https://www.w3.org/TR/prov-o/>.
- Matentzoglu, N. et al. *Simple Standard for Sharing Ontological Mappings
  (SSSOM)*, <https://w3id.org/sssom/> (BSD-3-Clause).
- Peroni, S., Shotton, D. *CiTO, the Citation Typing Ontology*,
  <https://sparontologies.github.io/cito/> (CC BY 4.0).
- Lambe, A. B., Martins, J. R. R. A. (2012). Extensions to the design
  structure matrix for the description of multidisciplinary design,
  analysis, and optimization processes. *Structural and Multidisciplinary
  Optimization* 46(2), 273–284, doi:10.1007/s00158-012-0763-y.
- ECMWF (2026). *IFS Documentation CY50R1, Part IV: Physical Processes*,
  section 12.2, doi:10.21957/49928f2338; *ERA5: data documentation*,
  "Spatial reference systems and Earth model",
  <https://confluence.ecmwf.int/display/CKB/ERA5%3A+data+documentation>.
- Skyfield 1.55, *Positions*, <https://rhodesmill.org/skyfield/positions.html>,
  and its source code (MIT); earthkit-meteo 1.4.0, source code of
  `solar` (Apache-2.0).
- Open Geospatial Consortium (2021). *OGC Abstract Specification Topic 2:
  Referencing by coordinates*, OGC 18-005r5, the text of ISO 19111:2019,
  <https://docs.ogc.org/as/18-005r5/18-005r5.html>.
- Snyder, J. P. (1987). *Map projections: a working manual*, U.S.
  Geological Survey Professional Paper 1395, p. 13 and 17,
  doi:10.3133/pp1395.
- U.S. Naval Observatory, *Astronomical Almanac Glossary*, entries
  *astronomical coordinates*, *geodetic coordinates*, *geocentric
  coordinates*, *deflection of the vertical*, *meridian, Greenwich*,
  *zenith*,
  <https://aa.usno.navy.mil/faq/asa_glossary>, read on 29 December 2026.
- International Hydrographic Organization, *Hydrographic Dictionary*,
  S-32, terms 2689, 2692 and 2693, <https://portal.iho.int/iho-ohi/S32/>,
  read on 29 December 2026.
- NOAA, National Geodetic Survey, *DEFLEC18*,
  <https://geodesy.noaa.gov/GEOID/DEFLEC18/>, read on 29 December 2026.
- 28th CGPM (2026), on the continuity of UTC: read in the draft
  resolutions, <https://www.bipm.org/documents/d/guest/cgpm-2026-draft-resolutions>
  (Draft Resolution C), and in a presentation of the ITU that quotes it
  as Resolution 5; the adopted text was not read.
- OpenMDAO, *Details of the N2 diagram*,
  <https://openmdao.org/newdocs/versions/latest/features/model_visualization/n2_details/n2_details.html>.
- Chow, V. T. (1953), *Frequency Analysis of Hydrologic Data with Special
  Application to Rainfall Intensities*, University of Illinois Engineering
  Experiment Station, Bulletin 414, <https://hdl.handle.net/2142/4107>.
- Ulrich, J. et al. (2020), *Estimating IDF Curves Consistently over
  Durations with Spatial Covariates*, Water 12 (11), 3119,
  doi:10.3390/w12113119.
- USDA Natural Resources Conservation Service (2010), *National Engineering
  Handbook*, Part 630 Hydrology, Chapter 15, *Time of Concentration*.
- Federal Highway Administration (2024), *Urban Drainage Design*, Hydraulic
  Engineering Circular No. 22, fourth edition, FHWA-HIF-24-006.
- Beven, K. J. (2020), *A history of the concept of time of concentration*,
  Hydrology and Earth System Sciences 24, 2655-2670,
  doi:10.5194/hess-24-2655-2020.
- Dooge, J. C. I. (1973), *Linear Theory of Hydrologic Systems*, U.S.
  Department of Agriculture, Technical Bulletin 1468.
- Nash, J. E. (1957), *The form of the instantaneous unit hydrograph*, IAHS
  Publication 45, 114-121.
- Tarboton, D. G. (2003), *Rainfall-Runoff Processes*, Utah State University.
- Noilhan, J. and Planton, S. (1989), *A simple parameterization of land
  surface processes for meteorological models*, Monthly Weather Review 117,
  536-549.
- Brooks, R. H. and Corey, A. T. (1964), *Hydraulic properties of porous
  media*, Hydrology Papers 3, Colorado State University.
- Rossman, L. A. and Huber, W. C. (2016), *Storm Water Management Model
  Reference Manual, Volume I: Hydrology (Revised)*, EPA/600/R-15/162A.
- Andréassian, V. and Sari, T. (2019), *Technical Note: On the puzzling
  similarity of two water balance formulas – Turc–Mezentsev vs.
  Tixeront–Fu*, Hydrology and Earth System Sciences, 23, 2339-2350.
  <https://doi.org/10.5194/hess-23-2339-2019>
- Pereira, L. S. et al. (2025), *Crop evapotranspiration: Guidelines for
  computing crop water requirements*, FAO Irrigation and Drainage Paper 56
  Rev. 1. <https://doi.org/10.4060/cd6621en>
- McMahon, T. A. et al. (2013), *Estimating actual, potential, reference crop
  and pan evaporation using standard meteorological data*, Hydrology and Earth
  System Sciences, 17, 1331-1363. <https://doi.org/10.5194/hess-17-1331-2013>
- U.S. Army Corps of Engineers (1998), *Runoff from Snowmelt*, Engineer Manual
  1110-2-1406.
- McCabe, G. J. and Markstrom, S. L. (2007), *A Monthly Water-Balance Model
  Driven By a Graphical User Interface*, U.S. Geological Survey Open-File
  Report 2007-1088.
- Vionnet, V. et al. (2012), *The detailed snowpack scheme Crocus and its
  implementation in SURFEX v7.2*, Geoscientific Model Development, 5, 773-791.
  <https://doi.org/10.5194/gmd-5-773-2012>
- Hill, D. F. et al. (2019), *Converting snow depth to snow water equivalent
  using climatological variables*, The Cryosphere, 13, 1767-1784.
  <https://doi.org/10.5194/tc-13-1767-2019>
- Arcement, G. J. and Schneider, V. R. (1989), *Guide for selecting Manning's
  roughness coefficients for natural channels and flood plains*, U.S.
  Geological Survey Water-Supply Paper 2339.
- U.S. Bureau of Reclamation (2001), *Water Measurement Manual*, third
  edition, revised reprint.
- Kennedy, E. J. (1984), *Discharge ratings at gaging stations*, U.S.
  Geological Survey, Techniques of Water-Resources Investigations, book 3,
  chapter A10.
- Heath, R. C. (1983), *Basic ground-water hydrology*, U.S. Geological
  Survey Water-Supply Paper 2220.
- Lohman, S. W. (1972), *Ground-water hydraulics*, U.S. Geological Survey
  Professional Paper 708.
- Urumović, K. and Urumović, K., Sr. (2016), *The referential grain size and
  effective porosity in the Kozeny-Carman model*, Hydrology and Earth System
  Sciences, 20, 1669-1680. <https://doi.org/10.5194/hess-20-1669-2016>
- Arneson, L. A. et al. (2012), *Evaluating Scour at Bridges*, Hydraulic
  Engineering Circular No. 18, fifth edition, FHWA-HIF-12-003.
- Meyer-Peter, E. and Müller, R. (1948), *Formulas for bed-load transport*,
  Second Meeting of the International Association for Hydraulic Structures
  Research, Stockholm, 39-64.
- USDA Agricultural Research Service (2013), *Science Documentation: Revised
  Universal Soil Loss Equation, Version 2 (RUSLE2)*.
- ASTEE (2017), *Mémento technique 2017*.
