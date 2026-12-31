# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The guides on the rain of ten years and on the variables of the ECMWF."""

import importlib.util
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.semantics import semantic_catalog
from nomogram.units import Q_

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "docs" / "examples" / "extreme_rainfall.py"
RAIN = (ROOT / "docs" / "extreme-rainfall.md").read_text(encoding="utf-8")
VARIABLES = (ROOT / "docs" / "ecmwf-variables.md").read_text(encoding="utf-8")
CATALOG = catalog()
F = CATALOG.formulations


@pytest.fixture(scope="module")
def rain() -> Any:
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_table_of_the_rain_of_ten_years(rain: Any) -> None:
    for name, value in rain.intensities([1, 6, 24]).items():
        cells = " | ".join(f"{v:.1f}" for v in (*value, value[0] / value[2]))
        assert f"| {name} | `{rain.RELATIONS[name]}` | {cells} |" in RAIN, name
    assert "8.8 times" in RAIN
    assert float(rain.spanish_shape(1, 10)) == pytest.approx(8.8, abs=0.05)


def test_the_two_studies_of_india_differ_at_24_hours(rain: Any) -> None:
    day = {n: v[0] for n, v in rain.intensities([24]).items() if "Ram Babu" in n}
    whole = rain.intensities([24])["India (Kothyari et al. 1990)"][0]
    ratios = [whole / v for v in day.values()]
    assert (round(min(ratios), 1), round(max(ratios), 1)) == (1.6, 1.8)


def test_the_return_periods_and_depths_of_the_page(rain: Any) -> None:
    partial = F["chow1953_return_period_partial_from_annual"]
    for years in (2, 5, 10, 50):
        found = partial.evaluate(T_M=Q_(years, "year")).to("year").magnitude
        assert f"| {years} years | {found:.2f} years |" in RAIN
    annual = F["chow1953_return_period_annual_from_partial"]
    assert annual.evaluate(T_E=Q_(1, "year")).to("year").magnitude == pytest.approx(
        1.58, abs=0.005
    )
    day = Q_(100, "mm")
    any_24 = F["hershfield1961_24_hour_depth_from_day"].evaluate(P_d=day)
    assert any_24.to("mm").magnitude == pytest.approx(113)
    hour = F["al_mamun2018_depth_one_third_rule"].evaluate(P_24=day, t=Q_(1, "hour"))
    assert hour.to("mm").magnitude == pytest.approx(34.7, abs=0.05)
    hours = np.linspace(1, 24, 2301)
    depth = rain.intensities(hours)["Southern India (Ram Babu et al. 2006)"] * hours
    top = int(np.argmax(depth))
    stated = (hours[top], depth[top], depth[-1])
    assert [round(float(v), 1) for v in stated] == [10.4, 95.1, 93.2]


def test_the_example_writes_its_plot(rain: Any, tmp_path: Path) -> None:
    output = tmp_path / "plot.png"
    rain.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


def rows() -> list[list[str]]:
    table = VARIABLES.split("## The table")[1].split("\n## ")[0]
    lines = [line for line in table.splitlines() if re.match(r"\| \d", line)]
    return [[cell.strip(" `") for cell in line.split("|")[1:-1]] for line in lines]


def unit_of(kind: str) -> str:
    """The unit of a variable of this kind in the catalog, for pint."""
    variables = (v for f in F.values() for v in (f.output, *f.inputs))
    unit = next(v.unit for v in variables if v.kind == kind)
    return semantic_catalog().units[unit].pint


def test_each_variable_of_the_ecmwf_has_the_dimension_of_its_kind() -> None:
    steps = {
        "none": Q_(1, ""),
        "÷ duration": Q_(1, "1/s"),
        "÷ density": 1 / Q_(1000, "kg/m**3"),
    }
    found = rows()
    assert len(found) >= 25
    assert len({row[0] for row in found}) == len(found)
    for number, name, _, unit, _, step, kind in found:
        file_unit = "" if unit in ("Numeric", "(0 - 1)") else unit
        value: Any = Q_(1, file_unit) * steps[step]
        assert value.check(Q_(1, unit_of(kind)).dimensionality), (number, name)


def test_an_accumulated_value_is_divided_only_when_its_kind_is_a_flux() -> None:
    for number, _, _, unit, value, step, _ in rows():
        if step == "÷ duration":
            assert (unit, value) == ("J m**-2", "accumulated"), number


def test_the_values_of_the_page_of_the_ecmwf() -> None:
    water = Q_(1000, "kg/m**3")
    rate = F["precipitation_rate_from_mass_flux"].evaluate(
        F=Q_(0.001, "kg/m**2/s"), rho_w=water
    )
    assert rate.to("mm/h").magnitude == pytest.approx(3.6)
    depth = F["precipitation_depth_from_mass"].evaluate(m=Q_(5, "kg/m**2"), rho_w=water)
    assert depth.to("mm").magnitude == pytest.approx(5)
    assert (Q_(3.6e6, "J/m**2") / Q_(1, "hour")).to("W/m**2").magnitude == (
        pytest.approx(1000)
    )
    (block,) = re.findall(r"```python\n(.*?)```", VARIABLES, flags=re.DOTALL)
    exec(compile(block, "ecmwf-variables.md", "exec"), {})  # noqa: S102
