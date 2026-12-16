"""Physics-based FEHM zeol regression checks, independent of debug prints."""
from pathlib import Path
import json
import math
import re
import sys

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?"


def numbers_after_label(text, label):
    pattern = r"(?m)^\s*" + re.escape(label) + r"\s*(" + NUMBER + r")"
    return [float(m.replace("D", "E").replace("d", "e"))
            for m in re.findall(pattern, text)]


def require_close(label, actual, expected, tolerance):
    if not math.isfinite(actual) or abs(actual - expected) > tolerance:
        raise AssertionError(
            f"{label}: got {actual:.10g}; expected {expected:.10g} +/- {tolerance:.10g}"
        )
    print(f"  PASS {label}: {actual:.10g}")


def required(values, label):
    if not values:
        raise AssertionError(f"Required FEHM output not found: {label}")
    return values


def final_node_1_temperature(text):
    """Read node-1 temperature from the last standard water output table."""
    blocks = re.findall(
        r"Nodal Information \(Water\)(.*?)Nodal Information \(Gas\)",
        text, flags=re.DOTALL)
    for block in reversed(blocks):
        m = re.search(
            r"(?m)^\s*1\s+" + NUMBER + r"\s+" + NUMBER +
            r"\s+" + NUMBER + r"\s+(" + NUMBER + r")\s+", block)
        if m:
            return float(m.group(1).replace("D", "E"))
    raise AssertionError("Node-1 temperature not found in standard FEHM output")


def check(output_file, expected_file):
    text = Path(output_file).read_text(errors="replace")
    cfg = json.loads(Path(expected_file).read_text())
    exp = cfg["expected"]
    tol = cfg["absolute_tolerances"]

    if "End Date" not in text or not re.search(r"simulation ended:\s*days", text):
        raise AssertionError("FEHM did not report normal simulation completion")
    if not re.search(r"input title\s*:\s*zeol\b", text, flags=re.I):
        raise AssertionError("FEHM did not read the zeol macro")

    match = re.search(r"simulation ended:\s*days\s*(" + NUMBER + r")", text)
    final_day = float(match.group(1))
    masses = required(numbers_after_label(text, "Total mass in system at this time:"),
                      "fluid-water mass")
    energies = required(numbers_after_label(text, "Total enthalpy in system at this time:"),
                        "fluid/rock enthalpy")
    input_heat = required(numbers_after_label(text, "Total enthalpy input:"),
                          "cumulative heat supplied")[-1]
    final_step_heat = required(numbers_after_label(text, "Enthalpy input this time step:"),
                               "last-step heat input")[-1]
    final_temperature = final_node_1_temperature(text)
    released_water = masses[-1] - masses[0]
    inferred_mineral_heat = input_heat - (energies[-1] - energies[0])

    print("FEHM zeol dehydration regression:")
    require_close("end day", final_day, exp["end_day"], tol["end_day"])
    require_close("final node-1 temperature (C)", final_temperature,
                  exp["final_node_1_temperature_C"], tol["temperature_C"])
    require_close("final fluid-water inventory (kg)", masses[-1],
                  exp["final_fluid_water_kg"], tol["fluid_water_kg"])
    require_close("water released to pore fluid (kg)", released_water,
                  exp["released_water_kg"], tol["released_water_kg"])
    require_close("final fluid/rock enthalpy (MJ)", energies[-1],
                  exp["final_fluid_rock_enthalpy_MJ"], tol["enthalpy_MJ"])
    require_close("total external heat (MJ)", input_heat,
                  exp["total_external_heat_MJ"], tol["heat_MJ"])
    require_close("last-step external heat (MJ)", final_step_heat,
                  exp["last_step_external_heat_MJ"], tol["last_step_heat_MJ"])
    require_close("reaction energy inferred from balance (MJ)", inferred_mineral_heat,
                  exp["mineral_reaction_energy_MJ"], tol["mineral_energy_MJ"])

    # Optional diagnostic-only tests: do not require debug statements in FEHM.
    inventories = numbers_after_label(text, "Total water inventory (kg):")
    if inventories:
        require_close("initial zeolite inventory (kg)", inventories[0],
                      exp["initial_zeol_inventory_kg"], tol["initial_zeol_inventory_kg"])
    last = re.findall(
        r"ZEOL STEP ACCEPTED:\s*\d+\s*T=\s*(" + NUMBER +
        r")\s*theta=\s*(" + NUMBER + r")", text)
    if last:
        final_theta = float(last[-1][1].replace("D", "E"))
        require_close("final mineral water fraction (debug optional)", final_theta,
                      exp["final_theta"], tol["theta"])
        if inventories:
            initial_theta = numbers_after_label(text, "Node 1 fwater_old:")
            if initial_theta:
                predicted_release = inventories[0] * (initial_theta[0] - final_theta)
                require_close("mineral water balance using theta (kg)", released_water,
                              predicted_release, tol["released_water_kg"])


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python check_zeol.py RUN.OUT EXPECTED.JSON")
    check(sys.argv[1], sys.argv[2])

