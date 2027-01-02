# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The uncertainty of a result: published budgets, and what has no exact line."""

from __future__ import annotations

import itertools
import math
import re
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from nomogram import uncertainty as module
from nomogram.catalog import catalog
from nomogram.comparison import compose, partial
from nomogram.model import OutOfDomainError
from nomogram.sensitivity import RemarkKind
from nomogram.uncertainty import Uncertainty, UncertaintyBudget, propagate
from nomogram.units import Q_

F = catalog().formulations
THRESHOLD = catalog().systems["schumann1996_threshold_temperature"]
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
ROOM: dict[str, Any] = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}
INSTRUMENTS = {
    "T": Uncertainty.expanded(Q_(0.2, "K"), k=2),
    "RH": Uncertainty.expanded(Q_(4, "percent"), k=2),
}
standard = Uncertainty.standard


def grams(quantity: Any) -> Any:
    return quantity.to("g/m^3").magnitude


class Model:
    """A model of someone else's: a function of numbers, with their units."""

    key = "model"

    def __init__(self, function: Any, unit: str, **units: str) -> None:
        self.function, self.unit, self.units = function, unit, units
        self.inputs: Any = tuple(
            SimpleNamespace(identifier=name, kind=name) for name in units
        )
        self.output: Any = SimpleNamespace(identifier="y", kind="y")

    def evaluate(self, **values: Any) -> Any:
        numbers = {n: values[n].to(u).magnitude for n, u in self.units.items()}
        return Q_(self.function(**numbers), self.unit)


PRODUCT = Model(lambda a, b: a * b, "", a="", b="")
SQUARES = Model(lambda a, b: a**2 + b**2, "", a="", b="")


def test_absolute_humidity_and_its_budget() -> None:
    found = propagate(HA, ROOM, INSTRUMENTS)
    assert grams(found.value) == pytest.approx(8.62, abs=5e-3)
    assert grams(found.standard) == pytest.approx(0.348, abs=5e-4)
    assert grams(found.low) == pytest.approx(7.94, abs=5e-3)
    assert grams(found.high) == pytest.approx(9.30, abs=5e-3)
    assert grams(found["RH"].standard) == pytest.approx(0.345, abs=5e-4)
    assert grams(found["T"].standard) == pytest.approx(0.050, abs=5e-4)
    assert found["RH"].share == pytest.approx(0.98, abs=5e-3)
    assert found["RH"].share + found["T"].share == pytest.approx(1)
    only = found.outputs["rho_v"]
    assert only.linear is True
    assert only.remainder == pytest.approx(0, abs=1e-12)
    assert only.degrees_of_freedom == math.inf
    assert found.exact == ()
    assert "sonntag1990_magnus.A" in found.coefficients
    assert found.constants
    # Draws give the same interval.
    drawn = propagate(HA, ROOM, INSTRUMENTS, method="monte-carlo")
    assert drawn.validated() is True
    assert grams(drawn.standard) == pytest.approx(0.348, abs=3e-3)
    assert grams(drawn.outputs["rho_v"].mean) == pytest.approx(8.62, abs=5e-3)
    assert drawn.outputs["rho_v"].lost == 0
    assert drawn["RH"].share == pytest.approx(0.98, abs=0.02)


@pytest.mark.parametrize(("r", "expected"), [(-1, 0.244), (0, 0.359), (1, 0.446)])
def test_a_correlation_changes_the_uncertainty(r: float, expected: float) -> None:
    given = {"T": standard(Q_(0.2, "K")), "RH": standard(Q_(2, "percent"))}
    found = propagate(HA, ROOM, given, correlation={("T", "RH"): r})
    assert grams(found.standard) == pytest.approx(expected, abs=5e-4)
    assert (found["T"].share is None) is (r != 0)
    drawn = propagate(
        HA,
        ROOM,
        given,
        correlation={("RH", "T"): r},
        method="monte-carlo",
        draws=100_000,
    )
    assert grams(drawn.standard) == pytest.approx(expected, rel=0.01)


def test_the_impedance_of_the_gum() -> None:
    """JCGM 100:2008, H.2: three results of the same correlated readings."""
    units = {"V": "V", "I": "mA", "phi": "rad"}
    at = {"V": Q_(4.9990, "V"), "I": Q_(19.6610, "mA"), "phi": Q_(1.04446, "rad")}
    given = {
        "V": standard(Q_(0.0032, "V")),
        "I": standard(Q_(0.0095, "mA")),
        "phi": standard(Q_(0.00075, "rad")),
    }
    r = {("V", "I"): -0.36, ("V", "phi"): 0.86, ("I", "phi"): -0.65}
    for function, value, expected in (
        (lambda V, I, phi: 1e3 * V / I * np.cos(phi), 127.732, 0.071),
        (lambda V, I, phi: 1e3 * V / I * np.sin(phi), 219.847, 0.295),
        (lambda V, I, phi: 1e3 * V / I + 0 * phi, 254.260, 0.236),
    ):
        found = propagate(Model(function, "ohm", **units), at, given, correlation=r)
        assert found.value.magnitude == pytest.approx(value, abs=2e-3)
        # The correlations are printed with two digits.
        assert found.standard.magnitude == pytest.approx(expected, abs=1.5e-3)
        assert not found["V"].derivative.exact


def test_the_end_gauge_of_the_gum() -> None:
    """JCGM 100:2008, H.1, and the line of the GUM in JCGM 101, table 11."""

    def length(ls: Any, d: Any, d1: Any, d2: Any, **others: Any) -> Any:
        alpha, theta, da, dt = (others[n] for n in ("alpha", "theta", "da", "dt"))
        return ls + d + d1 + d2 - ls * (da * theta + alpha * dt)

    nm = dict.fromkeys(("ls", "d", "d1", "d2"), "nm")
    gauge = Model(length, "nm", **nm, alpha="1/K", theta="K", da="1/K", dt="K")
    at = {
        "ls": Q_(50_000_623, "nm"),
        "d": Q_(215, "nm"),
        "d1": Q_(0, "nm"),
        "d2": Q_(0, "nm"),
        "alpha": Q_(11.5e-6, "1/K"),
        "theta": Q_(-0.1, "K"),
        "da": Q_(0, "1/K"),
        "dt": Q_(0, "K"),
    }
    given = {
        "ls": standard(Q_(25, "nm"), degrees_of_freedom=18),
        "d": standard(Q_(5.8, "nm"), degrees_of_freedom=24),
        "d1": standard(Q_(3.9, "nm"), degrees_of_freedom=5),
        "d2": standard(Q_(6.7, "nm"), degrees_of_freedom=8),
        "alpha": Uncertainty.bounds(Q_(2e-6, "1/K")),
        "theta": standard(Q_(0.41, "K")),
        "da": standard(Q_(0.58e-6, "1/K"), degrees_of_freedom=50),
        "dt": standard(Q_(0.029, "K"), degrees_of_freedom=2),
    }
    found = propagate(gauge, at, given, probability=0.99)
    assert found.value.magnitude == pytest.approx(50_000_838, abs=0.5)
    assert found.standard.magnitude == pytest.approx(32, abs=0.5)
    # 16 after truncation.
    assert math.floor(found.outputs["y"].degrees_of_freedom) == 16
    assert found.low.magnitude == pytest.approx(50_000_745, abs=1.5)
    assert found.high.magnitude == pytest.approx(50_000_931, abs=1.5)
    # Two inputs at 0 that multiply large ones: no line goes through that.
    assert not found.outputs["y"].linear


@pytest.mark.parametrize(
    ("x", "line", "draws"), [(0.0, 0.0, 50e-6), (0.010, 100e-6, 112e-6)]
)
def test_the_comparison_loss_of_jcgm_101(x: float, line: float, draws: float) -> None:
    """JCGM 101:2008, table 8: at 0, the first order sees nothing."""
    at = {"a": Q_(x, ""), "b": Q_(0, "")}
    given = dict.fromkeys("ab", standard(Q_(0.005, "")))
    found = propagate(SQUARES, at, given, method="monte-carlo")
    assert found.first_order is not None
    first = found.first_order.outputs["y"]
    assert first.standard.magnitude == pytest.approx(line, rel=1e-6, abs=1e-12)
    assert not first.linear
    assert found.standard.magnitude == pytest.approx(draws, rel=0.01)
    assert found.validated() is False
    assert found.outputs["y"].mean.magnitude == pytest.approx(x**2 + 50e-6, rel=0.01)


def test_the_maximum_density_of_water() -> None:
    density = partial(F["eos80_density_at_atmospheric_pressure"], S=Q_(0, ""))
    found = propagate(
        density,
        {"t": Q_(3.98, "degC")},
        {"t": standard(Q_(0.5, "K"))},
        method="monte-carlo",
        scale="ignore",
    )
    only = found.outputs[density.output.identifier]
    assert found.first_order is not None
    assert grams(found.first_order.standard) < 0.05
    assert not only.linear
    assert grams(only.standard) == pytest.approx(2.83, abs=0.05)
    # No draw is denser: the interval ends at the value.
    assert grams(only.high - only.value) == pytest.approx(0, abs=0.05)
    assert grams(only.low - only.value) == pytest.approx(-10.0, abs=0.3)


def test_inputs_that_multiply_are_seen_together() -> None:
    at = {"a": Q_(1, ""), "b": Q_(0, "")}
    given = {"a": standard(Q_(0.5, "")), "b": standard(Q_(0.5, ""))}
    found = propagate(PRODUCT, at, given, method="monte-carlo")
    only = found.outputs["y"]
    assert only.departure.magnitude == pytest.approx(0.25)
    assert not only.linear
    assert only.standard.magnitude == pytest.approx(0.5 * math.sqrt(1.25), rel=0.01)
    assert only["a"].standard.magnitude == 0
    assert only["b"].standard.magnitude == pytest.approx(0.5, rel=0.02)
    assert only.remainder == pytest.approx(0.2, abs=0.03)
    assert "By no input alone: " in str(found)


def test_an_input_read_twice_has_one_error() -> None:
    """Relative humidity over ice from that over water, at -40 degC."""
    ice = F["schumann2012_relative_humidity_ice"]
    at = {"U": Q_(70, "percent"), "T": Q_(-40, "degC")}
    given = {"U": standard(Q_(2, "percent")), "T": standard(Q_(0.3, "K"))}
    found = propagate(ice, at, given)
    # The two saturation pressures taken apart would give 4.8.
    assert found["T"].standard.to("percent").magnitude == pytest.approx(0.29, abs=0.02)


def test_two_outputs_of_a_system_are_correlated() -> None:
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")}
    given = {"G": standard(Q_(0.1, "Pa/K")), "U": standard(Q_(5, "percent"))}
    found = propagate(THRESHOLD, at, given)
    r = found.output_correlation["T_LM", "T_LC"]
    u = [found.outputs[name].standard.magnitude for name in ("T_LM", "T_LC")]
    assert r == pytest.approx(0.927, abs=5e-4)
    gap = math.sqrt(u[0] ** 2 + u[1] ** 2 - 2 * r * u[0] * u[1])
    assert gap == pytest.approx(0.25, abs=5e-3)
    with pytest.raises(ValueError, match="several outputs"):
        _ = found.standard


def test_draws_of_a_system_give_its_correlation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(module, "_BLOCK", 1000)  # an equation solved at each draw
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")}
    given = {"G": standard(Q_(0.1, "Pa/K")), "U": standard(Q_(5, "percent"))}
    found = propagate(
        THRESHOLD, at, given, method="monte-carlo", draws=2000, probability=0.8
    )
    assert found.output_correlation["T_LM", "T_LC"] == pytest.approx(0.926, abs=0.015)
    assert found.draws == 2000
    for one in found.outputs.values():
        assert one.standard.magnitude == pytest.approx(0.651, rel=0.05)


def test_draws_outside_a_domain_are_counted() -> None:
    """Vapour pressure over ice near its upper bound."""
    ice, given = F["sonntag1990_ice"], {"T": standard(Q_(0.3, "K"))}
    near = {"T": Q_(272.96, "K")}  # the domain ends at 273.16 K
    lost = propagate(ice, near, given, method="monte-carlo", draws=50_000)
    only = lost.outputs[ice.output.identifier]
    assert only.outside == pytest.approx(0.2525, abs=0.01)
    assert only.lost == only.outside
    assert math.isnan(only.low.magnitude)
    assert math.isnan(only.high.magnitude)
    assert "outside a validity domain: 25" in str(lost)
    kept = propagate(
        ice, near, given, method="monte-carlo", draws=50_000, outside="ignore"
    ).outputs[ice.output.identifier]
    assert kept.outside == pytest.approx(0.2525, abs=0.01)
    assert kept.lost == 0
    assert kept.high.magnitude > kept.value.magnitude
    assert kept.standard.magnitude > 1.2 * only.standard.magnitude
    # A small share lost: the interval is there, no narrower than without.
    far = {"T": Q_(272.50, "K")}
    some, every = (
        propagate(ice, far, given, method="monte-carlo", draws=50_000, outside=o)
        for o in ("nan", "ignore")
    )
    assert 0 < some.outputs[ice.output.identifier].lost < 0.025
    assert some.low.magnitude <= every.low.magnitude
    assert some.high.magnitude >= every.high.magnitude
    # The first order says that the domain is near.
    first = propagate(ice, near, given).outputs[ice.output.identifier]
    assert {r.kind for r in first.remarks} == {RemarkKind.OUTSIDE_DOMAIN}
    assert not first.linear
    with pytest.raises(OutOfDomainError):
        propagate(ice, near, given, outside="raise")


@pytest.mark.parametrize(
    ("given", "expected", "spread"),
    [
        (standard(Q_(1, "")), 1, 1),
        (Uncertainty.expanded(Q_(1, ""), k=2), 0.5, 0.5),
        (Uncertainty.interval(Q_(1, ""), probability=0.95), 0.5102, 0.5102),
        (Uncertainty.bounds(Q_(1, "")), 0.57735, 0.57735),
        (Uncertainty.triangular(Q_(1, "")), 0.40825, 0.40825),
        # The scale of Student's distribution, whose draws spread more.
        (standard(Q_(1, ""), degrees_of_freedom=10), 1, math.sqrt(10 / 8)),
    ],
)
def test_what_each_statement_means(given: Any, expected: float, spread: float) -> None:
    assert given.standard_uncertainty.magnitude == pytest.approx(expected, rel=1e-4)
    same = Model(lambda a: 1 * a, "", a="")
    found = propagate(same, {"a": Q_(5, "")}, {"a": given}, method="monte-carlo")
    assert found.standard.magnitude == pytest.approx(spread, rel=0.01)


def test_few_degrees_of_freedom_widen_the_interval() -> None:
    same = Model(lambda a: 1 * a, "", a="")
    given = {"a": standard(Q_(1, ""), degrees_of_freedom=5)}
    found = propagate(same, {"a": Q_(0, "")}, given, method="monte-carlo")
    assert found.first_order is not None
    # Student's t at 97.5 % with 5 degrees of freedom: 2.571.
    assert found.first_order.high.magnitude == pytest.approx(2.571, abs=5e-4)
    assert found.high.magnitude == pytest.approx(2.571, rel=0.02)
    stated = Uncertainty.interval(Q_(2.571, ""), probability=0.95, degrees_of_freedom=5)
    assert stated.standard_uncertainty.magnitude == pytest.approx(1, abs=5e-4)


def test_coverage_factors_of_an_array() -> None:
    freedoms = np.array([1, 1.3, 2, 5, 16, 50, 1e3, 1e9, math.inf])
    for p in (0.5, 0.95, 0.99):
        exact = [module._coverage(p, float(one)) for one in freedoms]
        assert module._coverage_of(p, freedoms) == pytest.approx(exact, rel=1e-8)
    # GUM, table G.2.
    assert module._coverage(0.95, 1) == pytest.approx(12.71, abs=5e-3)
    assert module._coverage(0.99, 16) == pytest.approx(2.92, abs=5e-3)
    below, above = module._coverage(0.95, 999.9), module._coverage(0.95, 1000.1)
    assert below == pytest.approx(above, rel=1e-6)


@pytest.mark.parametrize("count", [1, 2, 3, 4, 5, 6, 8, 11, 20])
def test_pairs_are_told_apart_where_the_line_is_checked(count: int) -> None:
    signs = module._directions(count)[2 * count :]
    assert set(np.unique(signs)) == {-1.0, 1.0}
    assert len(signs) <= 2**count
    columns = [signs[:, i] for i in range(count)]
    columns += [
        signs[:, i] * signs[:, j] for i, j in itertools.combinations(range(count), 2)
    ]
    table = np.stack(columns)
    assert np.array_equal(table @ table.T, len(signs) * np.eye(len(columns)))


def test_values_and_uncertainties_may_be_arrays() -> None:
    at = {"T": Q_([0.0, 20.0, 40.0], "degC"), "RH": Q_(50, "percent")}
    given = {"T": standard(Q_(0.2, "K")), "RH": standard(Q_([[1.0], [2.0]], "percent"))}
    for method in ("first-order", "monte-carlo"):
        found = propagate(HA, at, given, method=method, draws=20_000)
        assert np.shape(found.standard.magnitude) == (2, 3)
        one = propagate(
            HA,
            {**at, "T": Q_(20, "degC")},
            {**given, "RH": standard(Q_(2, "percent"))},
            method=method,
            draws=20_000,
        )
        for name in ("standard", "low", "high"):
            there = getattr(found, name).magnitude[1, 1]
            assert there == pytest.approx(getattr(one, name).magnitude, rel=1e-9)
        assert "medians of 6 values" in str(found)
    with pytest.raises(ValueError, match="read-only"):
        found.standard.magnitude[0, 0] = 1


def test_a_seed_gives_one_result() -> None:
    def drawn(seed: int) -> Any:
        return propagate(
            HA, ROOM, INSTRUMENTS, method="monte-carlo", draws=20_000, seed=seed
        ).standard.magnitude

    assert drawn(1) == drawn(1) != drawn(2)
    short = propagate(HA, ROOM, INSTRUMENTS, method="monte-carlo", draws=20_000)
    assert short.outputs["rho_v"].stable is False
    assert short.validated() is False
    assert np.isfinite([short.standard.magnitude, short.low.magnitude]).all()
    assert "take more draws" in str(short)


def test_an_exact_input_brings_nothing() -> None:
    given = {"T": standard(Q_(0, "K")), "RH": standard(Q_(0, "percent"))}
    found = propagate(HA, ROOM, given)
    assert found.standard.magnitude == 0
    assert found.low == found.value == found.high
    assert found.outputs["rho_v"].linear is True
    alone = propagate(HA, ROOM, {"T": INSTRUMENTS["T"]})
    assert alone.exact == ("RH",)
    drawn = propagate(HA, ROOM, given, method="monte-carlo", draws=20_000)
    assert drawn.standard.magnitude == pytest.approx(0, abs=1e-15)


def test_finite_degrees_of_freedom_and_correlations_have_no_rule() -> None:
    given = {**INSTRUMENTS, "T": standard(Q_(0.1, "K"), degrees_of_freedom=4)}
    found = propagate(HA, ROOM, given, correlation={("T", "RH"): 0.5})
    assert math.isnan(found.low.magnitude)
    assert found.standard.magnitude > 0


def test_the_table_says_what_is_left_out() -> None:
    text = str(propagate(HA, ROOM, INSTRUMENTS, correlation={("T", "RH"): 0.5}))
    assert "T and RH 0.5" in text
    assert "the formula itself" in text
    assert "3 coefficients" in text
    bent = str(
        propagate(
            THRESHOLD,
            {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")},
            {"G": standard(Q_(0.1, "Pa/K"))},
        )
    )
    assert "Not linear" in bent
    assert "inputs U" in bent


@pytest.mark.parametrize(
    ("changes", "error", "said"),
    [
        ({"uncertainty": {}}, ValueError, "at least one input"),
        ({"uncertainty": {"T": Q_(0.2, "K")}}, TypeError, "say what the uncertainty"),
        ({"uncertainty": {"x": INSTRUMENTS["T"]}}, ValueError, "no input"),
        (
            {"uncertainty": {"sonntag1990_magnus.A": standard(Q_(1, "Pa"))}},
            ValueError,
            "fitted together",
        ),
        ({"uncertainty": {"T": standard(Q_(0.2, "degC"))}}, ValueError, "K or delta"),
        ({"uncertainty": {"T": standard(Q_(0.2, "Pa"))}}, ValueError, "cannot change"),
        ({"correlation": {("T", "RH"): 1.5}}, ValueError, "between -1 and 1"),
        ({"correlation": {("T", "T"): 0.5}}, ValueError, "two inputs"),
        ({"correlation": {("T", "z"): 0.5}}, ValueError, "no uncertainty given"),
        (
            {"correlation": {("T", "RH"): 0.5, ("RH", "T"): 0.5}},
            ValueError,
            "two correlations",
        ),
        ({"probability": 95}, ValueError, "between 0 and 1"),
        ({"method": "second-order"}, ValueError, "first-order or monte-carlo"),
        ({"method": "monte-carlo", "draws": 100}, ValueError, "draws or more"),
        ({"method": "monte-carlo", "probability": 0.999}, ValueError, "too few draws"),
        (
            {
                "method": "monte-carlo",
                "uncertainty": {
                    **INSTRUMENTS,
                    "T": Uncertainty.bounds(Q_(0.2, "K")),
                },
                "correlation": {("T", "RH"): 0.5},
            },
            ValueError,
            "rectangular and correlated",
        ),
        (
            {
                "method": "monte-carlo",
                "uncertainty": {"T": standard(Q_(1, "K"), degrees_of_freedom=2)},
            },
            ValueError,
            "fewer than 3 degrees",
        ),
        (
            {
                "method": "monte-carlo",
                "at": {"T": Q_(np.zeros(10_000), "degC"), "RH": Q_(50, "percent")},
            },
            ValueError,
            "too many values",
        ),
    ],
)
def test_what_is_refused(changes: Any, error: type[Exception], said: str) -> None:
    given: dict[str, Any] = {"at": ROOM, "uncertainty": INSTRUMENTS, **changes}
    with pytest.raises(error, match=said):
        propagate(HA, **given)


def test_correlations_that_cannot_hold_together() -> None:
    total = Model(lambda a, b, c: a + b + c, "", a="", b="", c="")
    given = dict.fromkeys("abc", standard(Q_(1, "")))
    with pytest.raises(ValueError, match="cannot hold together"):
        propagate(
            total,
            dict.fromkeys("abc", Q_(1, "")),
            given,
            correlation={("a", "b"): 0.9, ("b", "c"): 0.9, ("a", "c"): -0.9},
        )


@pytest.mark.parametrize(
    ("make", "error"),
    [
        (lambda: standard(0.2), TypeError),
        (lambda: standard(Q_(-1, "K")), ValueError),
        (lambda: standard(Q_(math.nan, "K")), ValueError),
        (lambda: standard(Q_(1, "K"), degrees_of_freedom=0), ValueError),
        (lambda: Uncertainty.expanded(Q_(1, "K"), k=0), ValueError),
        (lambda: Uncertainty.interval(Q_(1, "K"), probability=95), ValueError),
        (lambda: Uncertainty(1, "normal"), TypeError),
        (
            lambda: Uncertainty(Q_(1, "K"), "uniform"),  # type: ignore[arg-type]
            ValueError,
        ),
    ],
    ids=[
        "no quantity",
        "negative",
        "not finite",
        "no freedom",
        "no factor",
        "per cent",
        "no quantity given by hand",
        "unknown distribution",
    ],
)
def test_statements_refused(make: Any, error: type[Exception]) -> None:
    with pytest.raises(error):
        make()


def test_only_draws_validate_the_first_order() -> None:
    found = propagate(HA, ROOM, INSTRUMENTS)
    assert isinstance(found, UncertaintyBudget)
    with pytest.raises(ValueError, match="Monte Carlo"):
        found.validated()


def test_the_guide_gives_the_values_it_states(
    capsys: pytest.CaptureFixture[str],
) -> None:
    guide = Path(__file__).parents[1] / "docs" / "uncertainty.md"
    text = guide.read_text(encoding="utf-8")
    names: dict[str, Any] = {}
    for block in re.findall(r"```python\n(.*?)```", text, flags=re.DOTALL):
        exec(compile(block, str(guide), "exec"), names)  # noqa: S102
    assert "first order of the GUM" in capsys.readouterr().out
    found = names["found"]
    low, high = grams(found.low), grams(found.high)
    assert f"{grams(found.value):.2f} g/m³" in text
    assert f"standard uncertainty {grams(found.standard):.2f} g/m³" in text
    assert f"from {low:.2f} to {high:.2f} g/m³" in text
    for name in ("T", "RH"):
        one = found[name]
        row = f"{grams(one.standard):.3f} | {100 * one.share:.0f} %"
        assert re.search(rf"\| {name} \|.*\| {re.escape(row)} \|", text)
    opposed = propagate(HA, ROOM, names["given"], correlation={("T", "RH"): -1})
    ends = [grams(one.standard) for one in (opposed, names["tied"])]
    assert f"from {ends[0]:.2f} to {ends[1]:.2f} g/m³" in " ".join(text.split())
    cold = names["cold"]
    (only,) = cold.outputs.values()
    assert not only.linear
    assert cold.validated() is False
    assert f"{grams(only.standard):.1f} g/m³" in text
    assert grams(only.value - only.mean) == pytest.approx(2, abs=0.1)


def test_correlated_inputs_are_checked_within_their_uncertainty() -> None:
    """(a + b)^2 with r = 1 is the same problem as (2 a)^2."""
    u = standard(Q_(0.03, ""))
    one = propagate(Model(lambda a: (2 * a) ** 2, "", a=""), {"a": Q_(1, "")}, {"a": u})
    two = propagate(
        Model(lambda a, b: (a + b) ** 2, "", a="", b=""),
        dict.fromkeys("ab", Q_(1, "")),
        dict.fromkeys("ab", u),
        correlation={("a", "b"): 1},
    )
    gaps = [found.outputs["y"].departure.magnitude for found in (one, two)]
    assert gaps[0] == pytest.approx(gaps[1], rel=1e-6)
    assert one.outputs["y"].linear == two.outputs["y"].linear


def test_errors_that_cancel_are_linear() -> None:
    found = propagate(
        Model(lambda a, b: a - b, "", a="", b=""),
        dict.fromkeys("ab", Q_(1, "")),
        dict.fromkeys("ab", standard(Q_(0.3, ""))),
        correlation={("a", "b"): 1},
        method="monte-carlo",
    )
    assert found.outputs["y"].linear is True
    assert found.validated() is True


@pytest.mark.parametrize("u", [1.0, 5.5, 8.8])
def test_a_line_is_validated_by_default(u: float) -> None:
    same = Model(lambda a: 1 * a, "", a="")
    given = {"a": standard(Q_(u, ""))}
    found = propagate(same, {"a": Q_(0, "")}, given, method="monte-carlo")
    assert found.outputs["y"].stable is True
    assert found.validated() is True


def test_no_more_draws_are_made_when_none_would_help() -> None:
    ice = F["sonntag1990_ice"]
    at = {"T": Q_([272.96, np.nan], "K")}
    given = {"T": standard(Q_(0.3, "K"))}
    found = propagate(ice, at, given, method="monte-carlo")
    assert found.draws is not None
    assert found.draws < 500_000
    assert "more draws" not in str(found)


def test_infinite_draws_are_remarked() -> None:
    def far(a: Any) -> Any:
        return np.where(a > 3, np.inf, a)

    found = propagate(
        Model(far, "", a=""),
        {"a": Q_(0, "")},
        {"a": standard(Q_(1, ""))},
        method="monte-carlo",
        draws=20_000,
    )
    assert RemarkKind.INFINITE in {r.kind for r in found.outputs["y"].remarks}


def test_a_probability_close_to_one() -> None:
    # Cauchy's distribution: tan(pi p / 2), or 2 / (pi (1 - p)).
    factor = module._coverage(1 - 1e-9, 1)
    assert factor == pytest.approx(2 / math.pi / 1e-9, rel=1e-6)


@pytest.mark.parametrize(
    ("distribution", "freedom"), [("normal", 5), ("student", math.inf)]
)
def test_degrees_of_freedom_are_those_of_student(
    distribution: Any, freedom: float
) -> None:
    with pytest.raises(ValueError, match="Student's distribution"):
        Uncertainty(Q_(1, "K"), distribution, freedom)


def test_numbers_of_draws_are_whole() -> None:
    wrong: Any = 2e5
    with pytest.raises(TypeError, match="whole number"):
        propagate(HA, ROOM, INSTRUMENTS, method="monte-carlo", draws=wrong)
