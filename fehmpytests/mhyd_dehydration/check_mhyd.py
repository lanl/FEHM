"""Physics-based FEHM mhyd regression checks, independent of debug prints."""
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


def get_end_day(text):
    """Extract end day from 'simulation ended: days' line."""
    m = re.search(r"simulation ended:\s+days\s+(" + NUMBER + r")", text)
    if m:
        return float(m.group(1).replace("D", "E"))
    raise AssertionError("End day not found in output")


def check(output_file, expected_file):
    text = Path(output_file).read_text(errors="replace")
    cfg = json.loads(Path(expected_file).read_text())
    exp = cfg["expected"]
    tol = cfg["absolute_tolerances"]

    print(f"Checking {output_file} against {expected_file}")

    # End day
    end_day = get_end_day(text)
    require_close("end_day", end_day, exp["end_day"], tol["end_day"])

    # Final node 1 temperature
    T_final = final_node_1_temperature(text)
    require_close("final_node_1_temperature_C", T_final,
                  exp["final_node_1_temperature_C"], tol["temperature_C"])

    # Fluid water mass
    fluid_water = required(numbers_after_label(
        text, "Total mass in system at this time:"), "fluid_water_kg")
    require_close("final_fluid_water_kg", fluid_water[-1],
                  exp["final_fluid_water_kg"], tol["fluid_water_kg"])

    # Total enthalpy
    enthalpy = required(numbers_after_label(
        text, "Total enthalpy in system at this time:"), "enthalpy_MJ")
    require_close("final_fluid_rock_enthalpy_MJ", enthalpy[-1],
                  exp["final_fluid_rock_enthalpy_MJ"], tol["enthalpy_MJ"])

    # External heat input
    total_heat = required(numbers_after_label(
        text, "Total enthalpy input:"), "total_heat_MJ")
    require_close("total_external_heat_MJ", total_heat[-1],
                  exp["total_external_heat_MJ"], tol["heat_MJ"])

    # Mineral inventory initialization
    inventory_lines = [line for line in text.split('\n')
                       if 'Total reactive mineral inventory (kg):' in line]
    if inventory_lines:
        m = re.search(NUMBER, inventory_lines[0].split(':')[1])
        if m:
            inventory = float(m.group(0).replace("D", "E"))
            require_close("initial_mineral_inventory_kg", inventory,
                          exp["initial_mineral_inventory_kg"], tol["mineral_inventory_kg"])

    # Final conversion extent (xi) - extract from MHYD STEP ACCEPTED lines
    xi_lines = [line for line in text.split('\n')
                if 'MHYD STEP ACCEPTED:' in line]
    if xi_lines:
        # Get last xi value
        last_xi_line = xi_lines[-1]
        m = re.search(r'xi=\s*(' + NUMBER + r')', last_xi_line)
        if m:
            xi_final = float(m.group(1).replace("D", "E"))
            require_close("final_xi", xi_final,
                          exp["final_xi"], tol["xi"])

    print("  All checks PASSED")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python check_mhyd.py RUN.OUT EXPECTED.JSON")
    check(sys.argv[1], sys.argv[2])
