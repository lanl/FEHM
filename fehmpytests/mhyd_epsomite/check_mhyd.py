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


def extract_mhyd_timeseries(text):
    """Extract temperature, xi, and time from MHYD output with actual FEHM times."""
    temperatures = []
    xi_values = []
    times_days = []
    
    # Split text into lines for sequential parsing
    lines = text.split('\n')
    
    current_time = 0.0  # Start at time = 0
    
    for i, line in enumerate(lines):
        # Look for Timing Information blocks to update current simulation time
        if 'Timing Information' in line:
            # Next two lines contain header and data
            if i + 2 < len(lines):
                data_line = lines[i + 2]
                # Parse: Years  Days  Step Size
                parts = data_line.split()
                if len(parts) >= 2:
                    try:
                        current_time = float(parts[1].replace('D', 'E').replace('d', 'e'))
                    except (ValueError, IndexError):
                        pass
        
        # Look for MHYD STEP ACCEPTED lines
        if 'MHYD STEP ACCEPTED:' in line:
            # Parse: MHYD STEP ACCEPTED:  <step>  T= <temp>  xi= <xi>
            m = re.search(r'MHYD STEP ACCEPTED:\s+(\d+)\s+T=\s*(' + NUMBER + 
                         r')\s+xi=\s*(' + NUMBER + r')', line)
            if m:
                temperatures.append(float(m.group(2).replace("D", "E")))
                xi_values.append(float(m.group(3).replace("D", "E")))
                times_days.append(current_time)
    
    return times_days, temperatures, xi_values


def extract_mass_timeseries(text):
    """Extract water mass and associated times from FEHM output."""
    mass_times = []
    water_mass = []
    
    # Split text into lines for sequential parsing
    lines = text.split('\n')
    
    current_time = 0.0
    for i, line in enumerate(lines):
        # Look for Timing Information blocks to get the current simulation time
        if 'Timing Information' in line:
            # Next two lines contain header and data
            if i + 2 < len(lines):
                data_line = lines[i + 2]
                # Parse: Years  Days  Step Size
                parts = data_line.split()
                if len(parts) >= 2:
                    try:
                        current_time = float(parts[1].replace('D', 'E').replace('d', 'e'))
                    except (ValueError, IndexError):
                        pass
        
        # Look for water mass output
        if 'Total mass in system at this time:' in line:
            parts = line.split(':')
            if len(parts) >= 2:
                mass_part = parts[1].split('kg')[0].strip()
                try:
                    mass_value = float(mass_part.replace('D', 'E').replace('d', 'e'))
                    mass_times.append(current_time)
                    water_mass.append(mass_value)
                except (ValueError, IndexError):
                    pass
    
    return mass_times, water_mass


def plot_dehydration_process(output_file, text):
    """Create plots showing temperature, water mass, and conversion extent."""
    try:
        import matplotlib
        matplotlib.use('Agg')  # Non-interactive backend
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("  WARNING: matplotlib not available, skipping plots")
        return
    
    # Extract timeseries data
    times_days, temperatures, xi_values = extract_mhyd_timeseries(text)
    
    if not times_days:
        print("  WARNING: No MHYD timeseries data found, skipping plots")
        return
    
    # Get water mass history with actual associated times from FEHM output
    mass_times, water_mass = extract_mass_timeseries(text)
    
    # Create figure with 3 subplots
    fig, axes = plt.subplots(3, 1, figsize=(10, 10))
    fig.suptitle('MHYD Dehydration Test: Epsomite → Starkeyite + 3H₂O', 
                 fontsize=14, fontweight='bold')
    
    # Plot 1: Temperature evolution
    ax1 = axes[0]
    ax1.plot(times_days, temperatures, 'r-', linewidth=2, label='Temperature')
    ax1.axhline(y=317, color='orange', linestyle='--', linewidth=1.5, 
                label='Dehydration onset (~317°C)')
    ax1.set_xlabel('Time (days)', fontsize=11)
    ax1.set_ylabel('Temperature (°C)', fontsize=11, color='r')
    ax1.tick_params(axis='y', labelcolor='r')
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc='lower right', fontsize=9)
    ax1.set_title('Temperature Evolution under 200W Heating', fontsize=12)
    
    # Plot 2: Conversion extent
    ax2 = axes[1]
    # Convert to percentage
    xi_percent = [100 * xi for xi in xi_values]
    ax2.plot(times_days, xi_percent, 'b-', linewidth=2, label='Conversion extent')
    ax2.set_xlabel('Time (days)', fontsize=11)
    ax2.set_ylabel('Conversion Extent ξ (%)', fontsize=11, color='b')
    ax2.tick_params(axis='y', labelcolor='b')
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc='upper left', fontsize=9)
    ax2.set_title('Dehydration Progress (MgSO₄·7H₂O → MgSO₄·4H₂O)', fontsize=12)
    
    # Annotate final conversion
    if xi_percent:
        ax2.annotate(f'Final: {xi_percent[-1]:.3f}%',
                    xy=(times_days[-1], xi_percent[-1]),
                    xytext=(-60, 10), textcoords='offset points',
                    fontsize=9, color='b',
                    bbox=dict(boxstyle='round,pad=0.5', fc='yellow', alpha=0.7),
                    arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0'))
    
    # Plot 3: Water mass evolution
    ax3 = axes[2]
    if len(water_mass) > 1 and len(mass_times) > 1:
        ax3.plot(mass_times, water_mass, 'g-', linewidth=2, marker='o', 
                markersize=6, label='Total water mass')
        
        # Calculate and show increase
        delta_mass = water_mass[-1] - water_mass[0]
        ax3.annotate(f'Δm = +{delta_mass*1000:.1f} g\n(from dehydration)',
                    xy=(mass_times[-1], water_mass[-1]),
                    xytext=(-80, -30), textcoords='offset points',
                    fontsize=9, color='g',
                    bbox=dict(boxstyle='round,pad=0.5', fc='lightgreen', alpha=0.7),
                    arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0'))
        
        ax3.set_xlabel('Time (days)', fontsize=11)
        ax3.set_ylabel('Water Mass (kg)', fontsize=11, color='g')
        ax3.tick_params(axis='y', labelcolor='g')
        ax3.grid(True, alpha=0.3)
        ax3.legend(loc='upper left', fontsize=9)
        ax3.set_title('Water Mass Increase from Mineral Dehydration', fontsize=12)
    
    plt.tight_layout()
    
    # Save as PDF and PNG
    output_path = Path(output_file).parent
    base_name = Path(output_file).stem
    
    pdf_file = output_path / f"{base_name}_dehydration.pdf"
    png_file = output_path / f"{base_name}_dehydration.png"
    
    fig.savefig(str(pdf_file), format='pdf', dpi=300, bbox_inches='tight')
    fig.savefig(str(png_file), format='png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    
    print(f"  Plot saved: {pdf_file}")
    print(f"  Plot saved: {png_file}")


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
    
    # Generate plots
    print("\nGenerating plots...")
    plot_dehydration_process(output_file, text)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python check_mhyd.py RUN.OUT EXPECTED.JSON")
    check(sys.argv[1], sys.argv[2])
