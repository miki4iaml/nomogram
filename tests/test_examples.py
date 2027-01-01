# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The documentation examples run, so that they never go stale."""

import ast
import importlib.util
import math
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "docs" / "examples" / "saturation_vapour_pressure.py"
HUMIDITY = ROOT / "docs" / "examples" / "humidity_between_levels.py"
ALOFT = ROOT / "docs" / "examples" / "humidity_aloft.py"
READMES = [ROOT / "README.md", ROOT / "README.fr.md"]
DISPLAY = ROOT / "docs" / "display.md"


def python_blocks(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8")
    return re.findall(r"```python\n(.*?)```", text, flags=re.DOTALL)


def code_lines(block: str) -> list[str]:
    lines = (line.split("  #", 1)[0].strip() for line in block.splitlines())
    return [line for line in lines if line]


@pytest.mark.parametrize("script", [SCRIPT, HUMIDITY, ALOFT], ids=lambda p: p.stem)
def test_a_plain_example_writes_its_plot(script: Path, tmp_path: Path) -> None:
    spec = importlib.util.spec_from_file_location(script.stem, script)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    output = tmp_path / "plot.png"
    module.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


@pytest.mark.parametrize("readme", READMES, ids=lambda p: p.name)
def test_readme_example_is_the_script_that_draws_the_image(readme: Path) -> None:
    script = code_lines(SCRIPT.read_text(encoding="utf-8"))
    for line in code_lines(python_blocks(readme)[0]):
        assert any(line in candidate for candidate in script), line


@pytest.mark.parametrize("readme", READMES, ids=lambda p: p.name)
def test_readme_code_runs(readme: Path) -> None:
    import matplotlib.pyplot as plt

    namespace: dict[str, object] = {}
    for block in python_blocks(readme):
        exec(compile(block, str(readme), "exec"), namespace)  # noqa: S102
    plt.close("all")
    assert "table" in namespace
    assert "ha" in namespace
    # The interpolation scheme, its levels fixed: a function of p alone.
    in_ln_p = namespace["in_ln_p"]
    at_700 = in_ln_p.evaluate(p=namespace["Q_"](700, "hPa"))  # type: ignore[attr-defined, operator]
    assert magnitude(at_700.to("K")) == pytest.approx(268.49, abs=0.005)


def test_display_guide_code_runs() -> None:
    namespace: dict[str, object] = {}
    for block in python_blocks(DISPLAY):
        exec(compile(block, str(DISPLAY), "exec"), namespace)  # noqa: S102
    assert namespace["label"] == r"$e_{\mathrm{w}}$/hPa"
    assert namespace["simple"] == "Celsius temperature $t$ [°C]"
    assert "6{,}112" in str(namespace["french"])


def test_vertical_guide_code_gives_the_values_it_states() -> None:
    import matplotlib.pyplot as plt

    guide = ROOT / "docs" / "vertical.md"
    namespace: dict[str, object] = {}
    for block in python_blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)  # noqa: S102
    plt.close("all")
    assert magnitude(namespace["at_500_hPa"]) == pytest.approx(5574.44, abs=0.005)
    # MetPy's mixed parcel: its docstring prints 28.750033 and 18.1504239 degC.
    parcel_t = namespace["parcel_t"].to("degC")  # type: ignore[attr-defined]
    parcel_t_d = namespace["parcel_t_d"].to("degC")  # type: ignore[attr-defined]
    assert magnitude(parcel_t) == pytest.approx(28.750033, abs=5e-7)
    assert magnitude(parcel_t_d) == pytest.approx(18.1504235, abs=5e-8)
    assert magnitude(parcel_t_d) == pytest.approx(18.1504239, abs=5e-7)
    # The relative humidity at 700 hPa, by each practice.
    relative = namespace["tables"][2]  # type: ignore[index]
    at_700 = 60  # 850 to 500 hPa by steps of 2.5 hPa
    values = {
        key.split("(")[0]: 100 * float(value.to("").magnitude[at_700])
        for key, value in relative.values.items()
    }
    assert values.pop(relative.reference) == pytest.approx(47.34, abs=0.005)
    assert values == pytest.approx(
        {
            "metpy171_relative_humidity_dew_point_log_pressure": 50.01,
            "metpy171_relative_humidity_dew_point_pressure": 49.76,
            "pressure_interpolation_relative_humidity": 49.76,
            "metpy171_relative_humidity_isentropic": 59.54,
            "metpy171_relative_humidity_specific_humidity_log_pressure": 60.72,
            "relative_humidity_log_specific_humidity_log_pressure": 47.36,
        },
        abs=0.005,
    )


def test_humidity_example_is_the_script_that_draws_the_image() -> None:
    script = code_lines(HUMIDITY.read_text(encoding="utf-8"))
    blocks = python_blocks(ROOT / "docs" / "vertical.md")
    shown = next(b for b in blocks if "plot_profiles(tables" in b)
    for line in code_lines(shown):
        assert any(line in candidate for candidate in script), line


def test_search_guide_code_runs() -> None:
    guide = ROOT / "docs" / "search.md"
    namespace: dict[str, object] = {}
    for block in python_blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)  # noqa: S102
    assert "c" in namespace


#: A number at the start of a comment: the value the line gives, to its last
#: digit (rounded, or truncated when "..." follows).
COMMENTED_VALUE = re.compile(r"#\s*\(?(-?\d+(?:\.\d+)?)")


def magnitude(value: object) -> float:
    """The number a commented line shows: a magnitude, or a tuple's first item."""
    if isinstance(value, tuple):
        value = value[0]
    return float(getattr(value, "magnitude", value))  # type: ignore[arg-type]


def test_sea_water_guide_code_gives_the_values_it_states() -> None:
    guide = ROOT / "docs" / "sea-water.md"
    namespace: dict[str, object] = {}
    checked = []
    for block in python_blocks(guide):
        lines = block.splitlines()
        for statement in ast.parse(block).body:
            code = compile(ast.Module([statement], []), str(guide), "exec")
            if not isinstance(statement, ast.Expr):
                exec(code, namespace)  # noqa: S102
                continue
            value = eval(
                compile(ast.Expression(statement.value), str(guide), "eval"),
                namespace,
            )
            found = COMMENTED_VALUE.search(lines[statement.lineno - 1])
            if found is None:
                continue
            stated = found.group(1)
            digits = len(stated.partition(".")[2])
            assert magnitude(value) == pytest.approx(
                float(stated), abs=10.0**-digits
            ), lines[statement.lineno - 1]
            checked.append(stated)
    assert checked == [
        "34.99997",
        "0.981205",
        "0.98",
        "0.98",
        "3110.56",
        "0.351",
        "0.03516504",
        "1036.90",
        "1499.8",
        "1974.3",
        "-1.92",
    ]


def test_catalog_guide_personal_catalog_code_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from nomogram.catalog import catalog

    # The file the guide assumes: a family of one formulation, my_key.
    (tmp_path / "my_family.toml").write_text(
        """
[catalog]
name = "my_family"
format = 2
requires = ["water-vapour"]

[references."my_family:src"]
authors = "A"
title = "T"
status = "verified"

[formulations."my_family:my_key"]
label = "A Magnus form"
expression = "C * exp(A * t / (B + t))"
fixed_units = true
output = { identifier = "e_s", kind = "SaturationVapourPressureOverWater", unit = "HectoPA", description = "e_s" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "t" }]
coefficients = { A = 17.0, B = 240.0, C = 6.0 }

[[formulations."my_family:my_key".citations]]
reference = "my_family:src"
""",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    guide = ROOT / "docs" / "catalog.md"
    blocks = python_blocks(guide)
    assert len(blocks) == 1
    namespace: dict[str, object] = {}
    exec(compile(blocks[0], str(guide), "exec"), namespace)  # noqa: S102
    mine = namespace["mine"]
    assert "my_family:my_key" in mine.formulations  # type: ignore[attr-defined]
    assert "my_family:my_key" not in catalog().formulations


ALOFT_GUIDE = ROOT / "docs" / "humidity-aloft.md"


def test_humidity_aloft_example_is_the_script_that_draws_the_image() -> None:
    script = code_lines(ALOFT.read_text(encoding="utf-8"))
    (shown,) = python_blocks(ALOFT_GUIDE)
    for line in code_lines(shown):
        assert any(line in candidate for candidate in script), line


def test_humidity_aloft_guide_gives_the_values_it_states() -> None:
    import matplotlib.pyplot as plt

    namespace: dict[str, Any] = {}
    for block in python_blocks(ALOFT_GUIDE):
        exec(compile(block, str(ALOFT_GUIDE), "exec"), namespace)  # noqa: S102
    plt.close("all")
    at_11_km = 110  # 0 to 12 km by steps of 0.1 km

    def at_11(mapping: Any) -> dict[str, Any]:
        return {key.split("[")[0]: value[at_11_km] for key, value in mapping.items()}

    def percent(table: Any) -> dict[str, float]:
        deviations = at_11(table.relative_deviations)
        return {key: round(100 * float(value), 2) for key, value in deviations.items()}

    def pascals(table: Any) -> dict[str, float]:
        return {
            key: value.to("Pa").magnitude for key, value in at_11(table.values).items()
        }

    saturation = percent(namespace["saturation"])
    assert saturation["hardy1998_water"] == -0.02
    assert saturation["metpy171_saturation_vapour_pressure"] == -0.64
    assert saturation["bolton1980"] == -2.33
    assert saturation["tetens1930"] == -7.75
    assert saturation["buck1996"] == -1.11
    assert saturation["murphy_koop2005_water"] == -3.36
    # Each curve stops where its source does: below 0, -45 and -50 degC.
    stopped = ("hyland_wexler1983", "sonntag1990_magnus", "goff_gratch1946")
    assert all(math.isnan(saturation[key]) for key in stopped)
    saturated = {
        key: round(value, 3) for key, value in pascals(namespace["saturation"]).items()
    }
    assert saturated["sonntag1990"] == 3.001
    assert saturated["hardy1998_water"] == 3.001
    assert saturated["metpy171_saturation_vapour_pressure"] == 2.982
    assert saturated["bolton1980"] == 2.931
    assert saturated["tetens1930"] == 2.769
    assert saturated["buck1996"] == 2.968
    assert saturated["murphy_koop2005_water"] == 2.900
    # Hyland and Wexler, extrapolated below 0 degC, gives 0.17 % more.
    f, Q_ = namespace["f"], namespace["Q_"]
    cold = Q_(-56.5, "degC").to("K")
    extrapolated = f["hyland_wexler1983"].evaluate(T=cold, outside="ignore")
    sonntag = f["sonntag1990"].evaluate(T=cold)
    assert round(100 * float(extrapolated / sonntag - 1), 2) == 0.17

    # The round trip: e = 0.50 f(T), Td = f^-1(e), then g(Td) and g(Td)/g(T).
    start = 0.5 * pascals(namespace["saturation"])["sonntag1990"]
    dew_point = namespace["inverse"].evaluate(e=Q_(start, "Pa"))
    assert round(dew_point.to("degC").magnitude, 1) == -62.1
    back = pascals(namespace["decoded"])
    assert abs(back["sonntag1990"] / start - 1) < 1e-9  # the strict round trip
    taken = {key: round(value, 3) for key, value in back.items()}
    assert taken["sonntag1990"] == 1.501
    assert taken["hardy1998_water"] == 1.500
    assert taken["metpy171_saturation_vapour_pressure"] == 1.488
    assert taken["bolton1980"] == 1.449
    assert taken["tetens1930"] == 1.349
    assert math.isnan(taken["sonntag1990_magnus"])
    decoded = percent(namespace["decoded"])
    assert decoded["hardy1998_water"] == -0.02
    assert decoded["metpy171_saturation_vapour_pressure"] == -0.84
    assert decoded["bolton1980"] == -3.46
    assert decoded["tetens1930"] == -10.07
    # The round trip widens the gap of the saturation 1.3 to 1.5 times.
    names = ("hardy1998_water", "metpy171_saturation_vapour_pressure", "bolton1980")
    gap_back = at_11(namespace["decoded"].relative_deviations)
    gap_air = at_11(namespace["saturation"].relative_deviations)
    widening = [gap_back[key] / gap_air[key] for key in (*names, "tetens1930")]
    assert (round(min(widening), 1), round(max(widening), 1)) == (1.3, 1.5)

    def humidity_back(table: Any, humidity: float) -> dict[str, float]:
        """g(Td)/g(T) in %, from the deviations of g(Td) and of g(T)."""
        at_dew_point = at_11(table.relative_deviations)
        at_air = at_11(namespace["saturation"].relative_deviations)
        return {
            key: round(100 * humidity * (1 + at_dew_point[key]) / (1 + at_air[key]), 2)
            for key in at_dew_point
            if key in at_air
        }

    humidities = humidity_back(namespace["decoded"], 0.5)
    assert humidities["sonntag1990"] == 50.00
    assert humidities["hardy1998_water"] == 50.00
    assert humidities["metpy171_saturation_vapour_pressure"] == 49.90
    assert humidities["bolton1980"] == 49.42
    assert humidities["tetens1930"] == 48.74
    # With Tetens' form, wider on e' in drier air, about the same in %RH.
    tetens = namespace["along"]("tetens1930", "Tetens (1930)", namespace["dew_point"])
    reference = namespace["back"]

    def tetens_at(humidity: float) -> Any:
        inputs = {
            **namespace["grid"],
            "RelativeHumidity": namespace["Q_"](humidity, ""),
        }
        return namespace["compare"]([reference, tetens], reference, inputs)

    assert percent(tetens_at(0.2))["tetens1930"] == -13.66
    assert percent(tetens_at(0.05))["tetens1930"] == -20.11
    gaps = [
        round(humidity_back(tetens_at(h), h)["tetens1930"] - 100 * h, 1)
        for h in (0.2, 0.3, 0.4, 0.6)
    ]
    assert (min(gaps), max(gaps)) == (-1.4, -1.1)
    junctions = percent(namespace["junctions"])
    assert junctions["iapws_r14_08_sublimation"] == -42.59
    assert junctions["metpy171_saturation_vapour_pressure_auto"] == -43.03
    assert junctions["ecmwf_ifs_saturation_mixed_phase"] == -42.66


DUCT = ROOT / "docs" / "examples" / "evaporation_duct.py"
DUCT_GUIDE = ROOT / "docs" / "evaporation-duct.md"


@pytest.fixture(scope="module")
def duct() -> Any:
    spec = importlib.util.spec_from_file_location("evaporation_duct", DUCT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def duct_results(duct: Any) -> dict[str, Any]:
    """The chain computed once for the module (some seconds)."""
    results: dict[str, Any] = duct.compute()
    return results


def test_evaporation_duct_guide_shows_lines_of_its_script() -> None:
    script = code_lines(DUCT.read_text(encoding="utf-8"))
    blocks = python_blocks(DUCT_GUIDE)
    assert len(blocks) == 3
    for block in blocks:
        # Whole statements, not a truncated call.
        ast.parse(block)
        for line in code_lines(block):
            assert any(line in candidate for candidate in script), line


def test_evaporation_duct_example_writes_its_plot(
    duct: Any,
    duct_results: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(duct, "compute", lambda: duct_results)
    output = tmp_path / "plot.png"
    duct.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


def test_evaporation_duct_guide_gives_the_values_it_states(
    duct_results: dict[str, Any],
) -> None:
    import numpy as np

    m, by_coare, by_ifs = (duct_results[k] for k in ("m", "coare", "ifs"))
    assert m["u"].size == 109
    assert (round(m["lat"].min()), round(m["lat"].max())) == (13, 16)
    assert round(float(np.median(m["tsnk"] - m["ta"])), 1) == 1.1
    assert (round(m["L"].min()), round(m["L"].max(), 1)) == (-326, -4.5)
    assert (round(m["u"].min(), 1), round(m["u"].max(), 1)) == (2.3, 12.4)

    def deviation(mine: Any, theirs: Any) -> float:
        return 100 * float(np.median(np.abs(mine / theirs - 1)))

    # The system of the catalog against the outputs of COARE.
    assert round(deviation(by_coare["u_s"], m["usr"]), 2) == 0.02
    assert round(deviation(by_coare["z_0M"], m["zo"]), 2) == 0.04
    assert round(deviation(by_coare["L"], m["L"]), 1) == 0.5
    assert round(deviation(by_coare["q_s"], m["qsr"]), 1) == 0.8
    assert round(deviation(by_coare["T_s"], m["tsr"]), 2) == 0.01
    assert round(float(np.max(np.abs(by_coare["T_s"] - m["tsr"]))), 6) == 2.3e-5

    def median(ratio: Any) -> int:
        return round(100 * float(np.median(ratio - 1)))

    # The IFS against COARE, on the same measurements.
    assert round(float(np.median(by_ifs["z_0M"] / by_coare["z_0M"]))) == 2
    assert median(by_ifs["u_s"] / by_coare["u_s"]) == 6
    assert median(by_ifs["L"] / by_coare["L"]) == 20
    assert median(by_ifs["T_s"] / by_coare["T_s"]) == -6
    assert median(by_ifs["q_s"] / by_coare["q_s"]) == -3
    # The Charnock coefficients the comparison states.
    from nomogram.catalog import catalog
    from nomogram.units import Q_

    formulations = catalog().formulations
    edson = formulations["edson2013_charnock_coefficient"]
    assert round(float(edson.evaluate(U_10N=Q_(10.0, "m/s")).magnitude), 3) == 0.012
    roughness = formulations["ecmwf_ifs_roughness_length_momentum_sea"]
    assert {c.identifier: c.value for c in roughness.coefficients}["alpha_Ch"] == 0.018

    heights = duct_results["heights"]
    lowest = heights["minimum of M, COARE 3.6"]
    assert (round(lowest.min(), 1), round(lowest.max(), 1)) == (7.7, 19.0)
    fairall = heights["z* of Fairall et al., COARE 3.6"]
    assert median(fairall / lowest) == 11
    assert median(heights["z* of Frederickson et al., COARE 3.6"] / lowest) == 9
    with_ifs = heights["z* of Fairall et al., IFS"]
    assert median(with_ifs / lowest) == 13
    assert median(with_ifs / fairall) == 1
    paulus_jeske = heights["Paulus-Jeske, measurements at 6 m"] / lowest
    assert median(paulus_jeske) == 64
    assert (
        round(100 * (paulus_jeske.min() - 1)),
        round(100 * (paulus_jeske.max() - 1)),
    ) == (
        46,
        75,
    )


def test_evaporation_duct_guide_lists_the_references_of_its_chain(
    duct: Any, duct_results: dict[str, Any]
) -> None:
    text = DUCT_GUIDE.read_text(encoding="utf-8")
    section = text.split("\n## References\n", 1)[1]
    listed = [line for line in section.splitlines() if line.startswith("- ")]
    assert listed == duct.bibliography(duct_results["called"])
    assert any("COARE 3.6 bulk flux algorithm" in line for line in listed)


SEA_SCRIPT = ROOT / "docs" / "examples" / "duct_sea_state.py"
SEA_GUIDE = ROOT / "docs" / "duct-sea-state.md"


@pytest.fixture(scope="module")
def sea() -> Any:
    spec = importlib.util.spec_from_file_location("duct_sea_state", SEA_SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def sea_results(sea: Any) -> dict[str, Any]:
    """The cases solved once for the module."""
    results: dict[str, Any] = sea.compute()
    return results


def test_sea_state_guide_shows_lines_of_its_script() -> None:
    script = code_lines(SEA_SCRIPT.read_text(encoding="utf-8"))
    (block,) = python_blocks(SEA_GUIDE)
    ast.parse(block)
    for line in code_lines(block):
        assert any(line in candidate for candidate in script), line


def test_sea_state_guide_gives_the_tables_it_states(
    sea: Any, sea_results: dict[str, Any]
) -> None:
    """Every row of the four tables, written from the values computed."""
    text = SEA_GUIDE.read_text(encoding="utf-8")
    young, developed, swell = 0, -2, -1
    assert (sea.AGES[0], sea.AGES[-1]) == (0.4, 1.2)
    rows = []
    for wind in sea.WINDS:
        waves = sea_results["seas"][wind]
        for name, at in (("young", young), ("developed", developed), ("swell", swell)):
            speed, height = waves["c_p"][at], waves["H_m0"][at]
            rows.append(
                f"| {name} | {wind:.0f} | {speed / wind:.1f} | {height:.2f} "
                f"| {speed:.1f} |"
            )
    for law in sea_results["laws"][6.0]:
        values = [
            1e3 * sea_results["laws"][wind][law][at]
            for wind in sea.WINDS
            for at in (young, developed)
        ]
        rows.append(f"| {law} | " + " | ".join(f"{v:.3f}" for v in values) + " |")
    airs = {
        "cooler air": "1 K cooler than the sea",
        "same": "as warm as the sea",
        "warmer air": "1 K warmer than the sea",
    }
    for (wind, name), case in sea_results["cases"].items():
        where = f"| {wind:.0f} m/s, {airs[name]} | "
        heights = case["heights"]
        rows.append(
            where
            + " | ".join(
                f"{heights[way][young]:.1f} → {heights[way][developed]:.1f}"
                for way in ("minimum of M", "fairall", "frederickson")
            )
            + " |"
        )
        rows.append(
            where + f"{heights['minimum of M'][developed]:.1f} "
            f"| {case['cooler skin'][developed]:.1f} |"
        )
    for row in rows:
        assert row in text, row


def test_sea_state_guide_gives_the_values_it_states(
    sea_results: dict[str, Any],
) -> None:
    import numpy as np

    def change(values: Any) -> float:
        """From the young sea to the developed one, in per cent."""
        return 100 * float(values[-2] / values[0] - 1)

    for laws in sea_results["laws"].values():
        for z_0 in laws.values():
            assert 2 < z_0[0] / z_0[-2] < 5
    cases = sea_results["cases"]
    for (_, air), case in cases.items():
        scales = case["scales"]
        assert -11 < change(scales["u_s"]) < -8
        assert 6 < change(scales["q_s"]) < 8.2
        assert -25.2 < change(scales["L"]) < -21
        assert 2.5 < scales["z_0M"][0] / scales["z_0M"][-2] < 3.2
        assert (scales["L"][0] > 0) == (air == "warmer air")
        if air != "warmer air":
            assert all(abs(change(h)) < 4.05 for h in case["heights"].values())
    lowest = {k: c["heights"]["minimum of M"] for k, c in cases.items()}
    assert round(change(lowest[6.0, "warmer air"])) == 21
    assert round(change(lowest[10.0, "warmer air"])) == 10
    # The swell.
    airs = ("cooler air", "same", "warmer air")
    assert [round(lowest[6.0, a][-1], 1) for a in airs] == [11.4, 11.6, 34.3]
    assert [round(lowest[10.0, a][-1], 1) for a in airs] == [14.7, 13.3, 19.4]
    ages = [
        sea_results["seas"][wind]["c_p"][-1] / case["scales"]["u_s"][-1]
        for (wind, _), case in cases.items()
    ]
    assert (int(min(ages)), round(max(ages))) == (54, 103)
    assert max(c["scales"]["z_0M"][-1] for c in cases.values()) < 7e-5
    # The cooling of the skin in the test cases of COARE 3.6.
    path = ROOT / "docs" / "examples" / "data" / "coare36_cool_skin_test.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    header, *data = [x.split(",") for x in lines if not x.startswith("#")]
    cooling = np.array([float(row[header.index("dT_skinx")]) for row in data])
    assert cooling.size == 10
    assert f"{cooling.min():.2f} to {cooling.max():.2f} K" in SEA_GUIDE.read_text(
        encoding="utf-8"
    )


def test_sea_state_example_writes_its_plot(
    sea: Any,
    sea_results: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(sea, "compute", lambda: sea_results)
    output = tmp_path / "plot.png"
    sea.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


def test_sea_state_guide_lists_the_references_of_its_chain(
    sea: Any, sea_results: dict[str, Any]
) -> None:
    section = SEA_GUIDE.read_text(encoding="utf-8").split("\n## References\n", 1)[1]
    listed = [line for line in section.splitlines() if line.startswith("- ")]
    assert listed == sea.duct.bibliography(sea_results["called"])


COARE_SCRIPT = ROOT / "docs" / "examples" / "coare_system.py"
COARE_GUIDE = ROOT / "docs" / "coare-system.md"
SUPERSCRIPTS = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


def scientific(value: float) -> str:
    """A value as the guide writes it, two significant digits: 5.6 × 10⁻⁷."""
    mantissa, exponent = f"{value:.1e}".split("e")
    return f"{mantissa} × 10{str(int(exponent)).translate(SUPERSCRIPTS)}"


@pytest.fixture(scope="module")
def coare() -> Any:
    spec = importlib.util.spec_from_file_location("coare_system", COARE_SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def coare_results(coare: Any) -> dict[str, Any]:
    """The system solved once for the module."""
    results: dict[str, Any] = coare.compute()
    return results


def test_coare_guide_gives_the_values_it_states(
    coare: Any, coare_results: dict[str, Any]
) -> None:
    import numpy as np

    from nomogram.systems import TOLERANCE

    text = COARE_GUIDE.read_text(encoding="utf-8")
    # The equations of the table, in the order of the system, as nomogram
    # writes them in the notation of the page.
    rows = re.findall(r"\| `([a-z0-9_]+)` \|$", text, flags=re.MULTILINE)
    assert rows == [e.formulation.key for e in coare.SYSTEM.equations]
    for equation in coare.equations():
        assert f"$`{equation}`$" in text, equation
    assert len(coare.SYSTEM.unknowns) == 5
    assert text.count("**unknown**") == 5
    assert len(coare.SYSTEM.inputs) == 11
    m, solution = coare_results["m"], coare_results["solution"]
    assert m["u"].size == 109
    assert round(float(m["u"][coare.EXAMPLE]), 1) == 12.1
    # Three or four steps.
    steps = np.asarray(solution.iterations)
    assert (int(steps.min()), int(steps.max())) == (3, 4)
    assert float(np.max(solution.residual)) <= TOLERANCE
    assert round(math.log10(coare_results["passes"][-1])) == -10
    for name, (column, _) in coare.COMPARED.items():
        largest, median = coare_results["deviations"][name]
        code, mine = (v.replace("-", "\u2212") for v in coare_results["example"][name])
        row = (
            f"| `{column}` | {code} | {mine} | {scientific(largest)} | "
            f"{scientific(median)} |"
        )
        assert row in text, row
    assert (round(float(m["tsr"].min()), 2), round(float(m["tsr"].max()), 3)) == (
        -0.10,
        -0.002,
    )
    assert (round(m["L"].min()), round(m["L"].max(), 1)) == (-326, -4.5)


def test_coare_guide_points_to_its_script_and_figure() -> None:
    text = COARE_GUIDE.read_text(encoding="utf-8")
    assert "(examples/coare_system.py)" in text
    assert re.search(r"!\[[^]]+\]\(images/coare-system\.png\)", text)
    assert (ROOT / "docs" / "images" / "coare-system.png").exists()
    assert python_blocks(COARE_GUIDE) == []


def test_coare_example_writes_its_plot(
    coare: Any,
    coare_results: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(coare, "compute", lambda: coare_results)
    output = tmp_path / "plot.png"
    coare.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


RADIATION_SCRIPT = ROOT / "docs" / "examples" / "radiation_day.py"
RADIATION_GUIDE = ROOT / "docs" / "radiation-day.md"


@pytest.fixture(scope="module")
def radiation() -> Any:
    spec = importlib.util.spec_from_file_location("radiation_day", RADIATION_SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_radiation_guide_gives_the_values_it_states(radiation: Any) -> None:
    import numpy as np

    text = RADIATION_GUIDE.read_text(encoding="utf-8")
    results = radiation.compute()
    m, lit = results["m"], results["sunlit"]
    assert m["zen"].size == 144
    assert int(lit.sum()) == 86
    # The position of the Sun, with the refraction and without.
    deviation = {
        name: np.abs(results["sun"][name].to("degree").magnitude - m["zen"])
        for name in ("true", "apparent")
    }
    assert np.max(deviation["true"][lit]) == pytest.approx(0.33, abs=0.005)
    assert 0.05 < np.max(deviation["apparent"][lit]) < 0.06
    assert m["zen"][np.nanargmax(deviation["apparent"])] == 88.0
    # The solar radiation: its maximum, then the table.
    shortwave = results["shortwave"]
    top = int(np.argmax(shortwave))
    assert (m["hour"][top], m["minute"][top]) == (19, 40)
    assert round(float(shortwave[top])) == 1052
    assert round(float(m["zen"][top]), 1) == 13.4
    irradiance = results["sun"]["irradiance"].magnitude
    assert {round(float(v)) for v in irradiance} == {1319}
    for name, values in radiation.solar_deviations(results).items():
        cells = " | ".join(f"{v:+.1f} %" for v in values).replace("-", "\u2212")
        assert f"| {name} | `{radiation.SOLAR[name]}` | {cells} |" in text, name
    # The longwave radiation.
    vapour = results["vapour_pressure"]
    assert (round(vapour.min(), 1), round(vapour.max(), 1)) == (3.5, 6.2)
    assert (round(m["rh"].min()), round(m["rh"].max())) == (7, 16)
    assert (round(m["dw_ir"].min()), round(m["dw_ir"].max())) == (315, 359)
    spread = []
    for name, values in radiation.longwave_deviations(results).items():
        key = radiation.LONGWAVE[name]
        humid = "yes" if len(radiation.F[key].inputs) > 1 else "no"
        cells = " | ".join(f"{v:+.0f}" for v in values).replace("-", "\u2212")
        assert f"| {name} | `{key}` | {humid} | {cells} |" in text, name
        spread.append(values[1] - values[0])
    assert (round(min(spread)), round(max(spread))) == (15, 33)
    black = 5.670374419e-8 * (m["temp"] + 273.15) ** 4
    assert round(float(np.ptp(black))) == 111
    assert round(float(np.ptp(m["dw_ir"]))) == 44
    # The balance, against that of the station.
    net = results["net"]
    assert 0.7 < np.max(np.abs(net - m["totalnet"])) < 0.8
    assert [round(float(v)) for v in (net.min(), net.max(), net.mean())] == [
        -132,
        555,
        130,
    ]
    albedo = results["albedo"].to("").magnitude
    assert round(100 * float(albedo[top])) == 21
    assert python_blocks(RADIATION_GUIDE) == []


def test_radiation_example_writes_its_plot(radiation: Any, tmp_path: Path) -> None:
    output = tmp_path / "plot.png"
    radiation.main(str(output))
    assert output.read_bytes().startswith(b"\x89PNG")


GRAPH_DOCUMENTS = ROOT / "docs" / "examples" / "graph_documents.py"
GRAPH_DATA = ROOT / "docs" / "examples" / "data" / "graphs"
IMAGES = ROOT / "docs" / "images"
FIGURES = {
    "coare-loop": ROOT / "docs" / "coare-system.md",
    "kinds-relative-humidity": ROOT / "docs" / "graphs.md",
    "kinds-contrail": ROOT / "docs" / "contrails.md",
    "contrail-chain": ROOT / "docs" / "contrails.md",
}
#: The document each figure is drawn from, when the figure keeps the labels
#: of its nodes (the loop relabels its equations: see its own test).
DRAWN_FROM = {
    "kinds-relative-humidity": "kinds-relative-humidity",
    "kinds-contrail": "kinds-contrail",
    "contrail-chain": "contrail-chain",
}


def _svg_texts(root: Any) -> set[str]:
    """The texts and titles of an SVG: what it writes and what it shows on hover."""
    titles = {e.get("{http://www.w3.org/1999/xlink}title") for e in root.iter()}
    texts = {
        (e.text or "").strip()
        for e in root.iter()
        if e.tag.endswith("}text") or e.tag.endswith("}title")
    }
    return {s for s in titles | texts if s}


@pytest.fixture(scope="module")
def graph_documents() -> Any:
    spec = importlib.util.spec_from_file_location("graph_documents", GRAPH_DOCUMENTS)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_figure_of_the_contrail_kinds_holds_every_kind_of_the_family(
    graph_documents: Any,
) -> None:
    import tomllib

    family = ROOT / "src" / "nomogram" / "data" / "catalog" / "contrail.toml"
    declared = tomllib.loads(family.read_text(encoding="utf-8"))["kinds"]
    assert set(declared) <= set(graph_documents.CONTRAIL)


def test_documents_of_the_graph_figures_follow_the_catalog(
    graph_documents: Any,
) -> None:
    # The figures are drawn from these files by graph_figures.py, with
    # protee, outside nomogram's lock: a file out of date asks to run
    # graph_documents.py, then to draw the figures again (CONTRIBUTING). The
    # version of the producer counts: a new version writes them again.
    import json

    documents = graph_documents.documents()
    assert sorted(p.stem for p in GRAPH_DATA.glob("*.json")) == sorted(documents)
    for name, document in documents.items():
        written = json.loads((GRAPH_DATA / f"{name}.json").read_text(encoding="utf-8"))
        fresh = json.loads(graph_documents.text(document))
        assert written == fresh, (
            f"{name}.json is out of date: run docs/examples/graph_documents.py, "
            "then draw the figures again (CONTRIBUTING)"
        )


@pytest.mark.parametrize("name", sorted(FIGURES))
@pytest.mark.parametrize("suffix", ["", "-dark"])
def test_figures_of_the_graphs_are_shown_by_their_guide(name: str, suffix: str) -> None:
    from xml.etree import ElementTree

    file = f"{name}{suffix}.svg"
    root = ElementTree.fromstring((IMAGES / file).read_text(encoding="utf-8"))
    assert root.tag.endswith("}svg")
    # The logo is embedded below the figure, never linked.
    assert any(
        e.tag.endswith("}image")
        and e.get("{http://www.w3.org/1999/xlink}href", e.get("href", "")).startswith(
            "data:image/svg+xml;base64,"
        )
        for e in root.iter()
    )
    assert f"images/{file}" in FIGURES[name].read_text(encoding="utf-8")


@pytest.mark.parametrize("name", sorted(DRAWN_FROM))
def test_figures_of_the_graphs_show_their_documents(name: str) -> None:
    # A figure drawn again after its document: every node it shows (the
    # sources left aside) has its label in the SVG.
    import json
    from xml.etree import ElementTree

    document = json.loads(
        (GRAPH_DATA / f"{DRAWN_FROM[name]}.json").read_text(encoding="utf-8")
    )
    shown = _svg_texts(
        ElementTree.fromstring((IMAGES / f"{name}.svg").read_text(encoding="utf-8"))
    )
    missing = [
        node["label"]
        for node in document["nodes"]
        if node["type"] != "nomogram:reference"
        and not any(node["label"] in text for text in shown)
    ]
    assert missing == [], f"draw the figures again (CONTRIBUTING): {missing}"


def test_the_loop_figure_follows_the_table_of_the_guide() -> None:
    from xml.etree import ElementTree

    from nomogram.catalog import catalog
    from nomogram.graph import system_graph

    system = catalog().systems["coare36_surface_layer"]
    root = ElementTree.fromstring(
        (IMAGES / "coare-loop.svg").read_text(encoding="utf-8")
    )
    texts = [(e.text or "").strip() for e in root.iter() if e.tag.endswith("}text")]
    # Each equation numbered as the row of the table that gives its variable.
    for rank, equation in enumerate(system.equations, start=1):
        assert any(t.startswith(f"({rank}) {equation.output}") for t in texts), rank
    # The driver as the export labels it, then the unknowns it iterates.
    driver = system_graph(system)["nodes"][0]
    assert driver["type"] == "nomogram:driver"
    assert driver["label"] in texts
    iterated = next(t for t in texts if t.startswith("iterates "))
    assert set(iterated.removeprefix("iterates ").split(", ")) == set(system.unknowns)
    # The seven reads that close the loop are dashed; the links of the
    # driver to the unknowns, dotted (the legend left aside).
    edges = [
        group
        for group in root.iter()
        if group.get("class") == "edge"
        and not group.get("id", "").startswith("protee-legend")
    ]

    def dashes(group: Any) -> set[str]:
        return {e.get("stroke-dasharray", "") for e in group} - {""}

    assert len([g for g in edges if "5,2" in dashes(g)]) == 7
    assert len([g for g in edges if "1,5" in dashes(g)]) == len(system.unknowns)


CONTRAILS = ROOT / "docs" / "examples" / "contrails.py"
CONTRAILS_GUIDE = ROOT / "docs" / "contrails.md"


@pytest.fixture(scope="module")
def contrails() -> Any:
    spec = importlib.util.spec_from_file_location("contrails", CONTRAILS)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def contrail_results(contrails: Any) -> dict[str, Any]:
    """The values computed once for the module (some seconds)."""
    before = list(warnings.filters)
    results: dict[str, Any] = contrails.compute()
    # No filter of warnings left behind: the rule of the tests holds.
    assert list(warnings.filters) == before
    return results


def test_contrails_guide_shows_lines_of_its_script() -> None:
    script = code_lines(CONTRAILS.read_text(encoding="utf-8"))
    blocks = python_blocks(CONTRAILS_GUIDE)
    assert len(blocks) == 4
    for block in blocks:
        ast.parse(block)
        for line in code_lines(block):
            assert any(line in candidate for candidate in script), line


def test_contrails_example_writes_its_plots(
    contrails: Any,
    contrail_results: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(contrails, "compute", lambda: contrail_results)
    contrails.main(str(tmp_path))
    for name in ("diagram", "profile", "persistence", "appleman"):
        figure = tmp_path / f"contrails-{name}.png"
        assert figure.read_bytes().startswith(b"\x89PNG")
        assert f"images/contrails-{name}.png" in CONTRAILS_GUIDE.read_text(
            encoding="utf-8"
        )


def test_contrails_guide_gives_the_values_it_states(
    contrail_results: dict[str, Any],
) -> None:
    import numpy as np

    d = contrail_results["diagram"]
    stated = {
        "T_LM": -42.91,
        "T_LC": -50.64,
        "T_IM": -39.76,
        "T_IC": -45.67,
        "L1": -32.42,
        "L2": -57.93,
        "I1": -27.88,
        "I2": -58.77,
    }
    assert {name: round(d[name], 2) for name in stated} == stated
    text = CONTRAILS_GUIDE.read_text(encoding="utf-8")
    written = (
        "\u221242.91 \u00b0C",
        "\u221250.64 \u00b0C",
        "\u221239.76 \u00b0C",
        "\u221245.67 \u00b0C",
        "\u221232.42",
        "\u221257.93",
        "\u221227.88",
        "\u221258.77",
        "10.1 to 14.0 km",
        "9.9 km",
        "9.6 km",
        "8.2 km",
        "74.5 %",
        "67.4 %",
        "61.1 %",
        "\u221249.5 \u00b0C",
        "\u221252.3 \u00b0C",
        "0.23 K",
        "0.18 K",
        "0.22 K",
    )
    assert [value for value in written if value not in text] == []
    layers = contrail_results["profile"]["layers"]
    assert tuple(round(v, 1) for v in layers[0.0]) == (10.1, 14.0)
    assert {u: round(layers[u][0], 1) for u in (0.3, 0.6, 1.0)} == {
        0.3: 9.9,
        0.6: 9.6,
        1.0: 8.2,
    }
    s = contrail_results["persistence"]
    assert {t: round(100 * u, 1) for t, u in s["ice_saturation_at"].items()} == {
        -30.0: 74.5,
        -40.0: 67.4,
        -50.0: 61.1,
    }
    assert (round(s["meet"], 1), round(s["dry"], 1)) == (-49.5, -52.3)
    a = contrail_results["appleman"]
    gap = {f_w: a["highest"][f_w] - a["tangent"][f_w] for f_w in (0, 60, 90, 100)}
    assert max(float(np.abs(v).max()) for v in gap.values()) < 0.23
    below = max(float(gap[f_w].max()) for f_w in (0, 60, 90))
    assert round(below, 2) == 0.18
    assert round(float(gap[100].min()), 2) == -0.22
    assert (gap[100] < 0).all()


def test_contrails_guide_lists_the_references_of_its_formulations(
    contrails: Any, contrail_results: dict[str, Any]
) -> None:
    text = CONTRAILS_GUIDE.read_text(encoding="utf-8")
    section = text.split("\n## References\n", 1)[1]
    listed = [line for line in section.splitlines() if line.startswith("- ")]
    assert listed == contrails.bibliography(contrail_results["called"])
    for author in (
        "Appleman, H. (1953)",
        "Douglas, T. B. (1969)",
        "Preston-Thomas, H. (1990)",
        "Schumann, U. (1996)",
    ):
        assert any(line.startswith(f"- {author}") for line in listed), author


COLUMN = ROOT / "docs" / "examples" / "sounding_column.py"
COLUMN_GUIDE = ROOT / "docs" / "sounding-column.md"


@pytest.fixture(scope="module")
def column() -> Any:
    spec = importlib.util.spec_from_file_location("sounding_column", COLUMN)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_sounding_guide_shows_lines_of_its_script() -> None:
    script = code_lines(COLUMN.read_text(encoding="utf-8"))
    blocks = python_blocks(COLUMN_GUIDE)
    assert len(blocks) == 3
    for block in blocks:
        for line in code_lines(block):
            assert any(line in candidate for candidate in script), line


def test_sounding_guide_gives_the_values_it_states(
    column: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    found = column.compute()
    table = {
        name: (round(c["cape"]), round(c["cin"], 1), round(c["water"], 1))
        for name, c in found.items()
        if "cin" in c
    }
    assert table == {
        "fine": (2445, -43.4, 26.4),
        "sounding": (2440, -42.8, 26.5),
        "sounding, not cut": (2440, -42.3, 26.5),
        "standard": (2362, -29.5, 30.2),
        "standard, not cut": (2351, -20.5, 30.2),
    }
    text = COLUMN_GUIDE.read_text(encoding="utf-8")
    for name in ("fine", "sounding", "standard", "standard, not cut"):
        assert "| {} | {} | {} |".format(*table[name]) in text
    fine, coarse = found["fine"], found["standard"]
    assert round(100 * (coarse["cape"] / fine["cape"] - 1)) == -3
    assert round(100 * (coarse["water"] / fine["water"] - 1)) == 14
    assert round(fine["p_lcl"]) == 915
    assert round(fine["w_max"]) == 70
    by_theta = found["theta-e"]["cape"]
    assert round(by_theta) == 3446
    assert round(100 * (by_theta / fine["cape"] - 1)) == 41
    # MetPy 1.7.1, surface_based_cape_cin and precipitable_water.
    here = found["sounding"]
    assert here["cape"] == pytest.approx(2470.5, rel=0.015)
    assert here["cin"] == pytest.approx(-41.4, rel=0.04)
    assert here["water"] == pytest.approx(26.72, rel=0.01)
    monkeypatch.setattr(column, "compute", lambda: found)
    column.main()
    assert capsys.readouterr().out.count("\n") == len(found)


def test_the_cin_stops_at_the_free_convection(column: Any) -> None:
    p = np.array([1000.0, 900.0, 800.0, 500.0, 200.0, 100.0])
    layers = np.array([5.0, -40.0, 300.0, 900.0, -5000.0])
    assert column.sorted_by_sign(p, layers, 850.0) == (1200.0, -40.0)
    # No buoyant layer above the condensation level: no free convection.
    cape, cin = column.sorted_by_sign(p, -np.abs(layers), 850.0)
    assert cape == 0
    assert np.isnan(cin)


DIAGRAMS = ROOT / "docs" / "examples" / "thermodynamic_diagrams.py"
DIAGRAMS_GUIDE = ROOT / "docs" / "thermodynamic-diagrams.md"


@pytest.fixture(scope="module")
def diagrams() -> Any:
    pytest.importorskip("matplotlib")
    spec = importlib.util.spec_from_file_location("thermodynamic_diagrams", DIAGRAMS)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_diagrams_guide_gives_the_values_it_states(
    diagrams: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    script = code_lines(DIAGRAMS.read_text(encoding="utf-8"))
    for block in python_blocks(DIAGRAMS_GUIDE):
        for line in code_lines(block):
            assert any(line in candidate for candidate in script), line
    text = DIAGRAMS_GUIDE.read_text(encoding="utf-8")
    found = diagrams.compute()
    for name, ratios in found["areas"].items():
        row = next(r for r in text.splitlines() if r.startswith(f"| {name[:8]}"))
        assert row.endswith("| {:.2f}, {:.2f}, {:.2f}, {:.2f} |".format(*ratios))
    here, model = found["sounding"], found["model"]
    for label, key, digits in (
        ("Condensation level, hPa", "lcl", 0),
        ("Free convection, hPa", "lfc", 0),
        ("Equilibrium level, hPa", "el", 0),
        ("CAPE, J/kg", "cape", 0),
        ("CIN, J/kg", "cin", 0),
        ("Precipitable water, kg/m²", "water", 1),
    ):
        row = f"| {label} | {here[key]:.{digits}f} | {model[key]:.{digits}f} |"
        assert row in text
    assert here["profile"][0].size == 53
    assert model["profile"][0].size == 23
    sounded, modelled = found["march"].values()
    for steps, label in ((16, "16 steps between two levels"), (4, "4 steps")):
        row = f"| Lapse rate, {label} | {sounded[steps]:.0f} | {modelled[steps]:.0f} |"
        assert row in text
    assert f"| Lapse rate, 1 step | {sounded[1]:.0f} | {modelled[1]:.0f} |" in text
    assert round(100 * (sounded[1] / here["cape"] - 1)) == 9
    assert round(100 * (modelled[1] / model["cape"] - 1)) == 16
    assert modelled[16] / model["cape"] == pytest.approx(1.014, abs=5e-4)
    wind = found["winds"]
    assert f"| {wind['0-6 km']:.1f} |" in text
    assert f"| {wind['total']:.1f} |" in text
    assert f"| {wind['shear']:.1f} |" in text
    assert f"| {wind['brn']:.0f} |" in text
    # MetPy 1.7.1: surface_based_cape_cin, el and precipitable_water.
    for ours, cape, top, water in (
        (here, 2666.6, 190.0, 41.39),
        (model, 2802.9, 190.3, 39.23),
    ):
        assert ours["cape"] == pytest.approx(cape, rel=0.015)
        assert ours["el"] == pytest.approx(top, abs=1)
        assert ours["water"] == pytest.approx(water, rel=0.01)
    # IGRA 2.2 publishes the pressure of the condensation level: 852.75 hPa.
    assert here["lcl"] == pytest.approx(852.75, abs=0.3)
    monkeypatch.setattr(diagrams, "compute", lambda: found)
    diagrams.main(str(tmp_path))
    for figure in (
        "thermodynamic-diagrams",
        "thermodynamic-diagrams-model",
        "hodograph",
    ):
        assert (tmp_path / f"{figure}.png").read_bytes().startswith(b"\x89PNG")


DUCTS = ROOT / "docs" / "examples" / "sound_ducts.py"
DUCTS_GUIDE = ROOT / "docs" / "sound-ducts.md"


@pytest.fixture(scope="module")
def sound_ducts() -> Any:
    spec = importlib.util.spec_from_file_location("sound_ducts", DUCTS)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_sound_ducts_guide_shows_lines_of_its_script() -> None:
    script = code_lines(DUCTS.read_text(encoding="utf-8"))
    blocks = python_blocks(DUCTS_GUIDE)
    assert len(blocks) == 2
    for block in blocks:
        for line in code_lines(block):
            assert any(line in candidate for candidate in script), line


def test_sound_ducts_guide_gives_the_values_it_states(
    sound_ducts: Any,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    found = sound_ducts.compute()
    text = DUCTS_GUIDE.read_text(encoding="utf-8")
    minima = [(round(z), f"{c:.2f}") for z, c in found["minima"]]
    assert minima == [
        (6, "1514.48"),
        (84, "1507.18"),
        (123, "1507.43"),
        (151, "1507.73"),
    ]
    assert all(f"| {c} m/s |" in text for _, c in minima)
    assert round(found["levels"]["base"], 2) == 1514.98
    surface = found["surface"]
    assert round(surface["thickness"]) == 36
    assert f"| {surface['gradient']:.4f} s⁻¹ |" in text
    assert f"| {surface['cutoff']:.0f} Hz |" in text
    assert f"| {surface['angle']:.2f}° |" in text
    assert f"| {surface['skip'] / 1000:.1f} km |" in text
    assert round(surface["transition"], -1) == 750
    assert round(found["critical"]) == 558
    assert f"| {found['zone'] / 1000:.1f} km |" in text
    assert f"| {found['zone by rule'] / 1000:.1f} km |" in text
    assert round(100 * (1 - found["zone by rule"] / found["zone"])) == 14
    losses = {f: (round(a, 2), round(loss)) for f, (a, loss) in found["losses"].items()}
    assert losses == {1.0: (0.07, 79), 10.0: (0.99, 101)}
    assert [round(z, 1) for z in found["winter"]] == [5.4]
    assert [round(c, 1) for c in found["winter speeds"]] == [1504.3, 1521.3]
    assert [round(z, 1) for z in found["warm"]] == [10.5, 83.8, 123.5, 151.1]
    autumn = sound_ducts.read(7)
    assert autumn[0].shape == (227,)
    monkeypatch.setattr(sound_ducts, "compute", lambda: found)
    sound_ducts.main()
    assert capsys.readouterr().out.count("\n") == len(found)


@pytest.mark.parametrize(("least", "minima"), [(0.1, 6), (0.2, 4), (0.3, 4)])
def test_sound_ducts_guide_counts_the_minima(
    sound_ducts: Any, least: float, minima: int
) -> None:
    _, c = sound_ducts.sound(*sound_ducts.read(7), 43.38)
    assert len(sound_ducts.ducts(c, least)) == minima


def test_a_profile_of_two_minima_has_two_ducts(sound_ducts: Any) -> None:
    c = np.array([1510.0, 1505.0, 1508.0, 1503.0, 1507.0, 1520.0])
    assert sound_ducts.ducts(c) == [(1, 2), (3, 5)]
    assert sound_ducts.ducts(np.linspace(1520.0, 1500.0, 5)) == []
    # A very thin warm layer does not hide the duct below the surface.
    c = np.array([1500.1, 1500.0, 1505.0, 1510.0, 1490.0, 1520.0])
    assert sound_ducts.ducts(c) == [(1, 3), (4, 5)]
