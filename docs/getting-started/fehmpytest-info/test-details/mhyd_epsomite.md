---
layout: page
title: mhyd_epsomite
---

# mhyd_epsomite

**Coupled air–water–heat regression test of the FEHM `mhyd` macro:** mineral hydrate initialization, state tracking, and verification that no spurious dehydration occurs below the equilibrium temperature threshold.

## Purpose and verification scope

This test verifies correct initialization and state management of the magnesium sulfate hydrate system (epsomite, MgSO₄·7H₂O) in FEHM's `mhyd` module. The system is heated to approximately 52°C, which is **below the dehydration onset temperature** of ~317°C for epsomite. The test confirms:

1. **Initialization.** The initial mineral inventory is correctly computed and stored. No artificial water source or sink appears at startup.
2. **Thermodynamic threshold.** At temperatures below 317°C, the equilibrium conversion extent (ξ) remains zero, and no dehydration water is released.
3. **Conservation.** Total fluid water mass remains constant throughout the simulation when no reaction occurs.
4. **State tracking.** The mineral state variables are properly maintained across timesteps.

**Classification:** This is a *numerical regression and initialization test*. It establishes that the `mhyd` module correctly identifies conditions where dehydration should **not** occur, complementing active-dehydration tests.

## Model setup

| Property | Test configuration |
|:--|:--|
| Geometry | Nominal 1 m³ homogeneous domain |
| Spatial discretization | 5 nodes; shared mesh `input/grid.inp` |
| Flow/thermal model | Coupled nonisothermal air–water–heat |
| Initial temperature | 25 °C, spatially uniform |
| Initial pressure | 0.10 MPa |
| Initial liquid saturation | 0.001 (nearly dry conditions) |
| Porosity | 0.35 |
| Rock density | 2165 kg m⁻³ |
| Rock specific heat | 931 J kg⁻¹ K⁻¹ |
| Thermal conductivity | 2 W m⁻¹ K⁻¹ |
| Mineral inventory | 140.73 kg epsomite (MgSO₄·7H₂O) |
| Initial conversion extent | ξ = 0.001 (0.1% pre-converted to test state initialization) |
| Heating schedule | 100 W from day 0 through day 15 |
| End time | 15 days |

The initial conversion extent of 0.001 is deliberately non-zero to verify that the state initialization correctly handles arbitrary starting values without triggering spurious mass sources.

## Expected behavior

**Temperature evolution:** The system heats from 25°C to approximately 51.9°C.

**Dehydration:** Since the epsomite dehydration reaction (MgSO₄·7H₂O → MgSO₄·4H₂O + 3H₂O) has an equilibrium temperature around 317°C under the test conditions, **no dehydration occurs** at 52°C. The conversion extent ξ remains at its initial value of 0.001.

**Water mass conservation:** The total fluid water mass should remain constant at approximately 69.78 kg. No water is added from mineral dehydration, and the system has closed boundaries.

**Energy accounting:** The applied heat (43.2 MJ over 15 days) increases the fluid/rock enthalpy without any contribution from endothermic mineral reactions.

## Expected results

| Quantity | Reference value | Tolerance | Physical meaning |
|:--|--:|--:|:--|
| `end_day` | 15.0 days | 1 × 10⁻⁷ days | Simulation completed |
| `final_node_1_temperature_C` | 51.93792 °C | 0.05 °C | Final temperature |
| `final_fluid_water_kg` | 69.7767 kg | 0.002 kg | Fluid water inventory (unchanged) |
| `final_fluid_rock_enthalpy_MJ` | 83.3824 MJ | 0.03 MJ | Final enthalpy |
| `total_external_heat_MJ` | 43.2 MJ | 0.002 MJ | Cumulative heat input |
| `initial_mineral_inventory_kg` | 140.725 kg | 0.001 kg | Initial epsomite mass |
| `final_xi` | 0.0 | 1 × 10⁻⁵ | Conversion extent (no reaction) |

## Automated comparison

The test runs via:

```console
python fehmpytests.py <FEHM_EXECUTABLE> mhyd_epsomite
```

The checker `check_mhyd.py` extracts values from `mhyd_simple.out` and compares against `compare/expected.json` using absolute-error tolerances.

| Quantity | Source in FEHM output |
|:--|:--|
| End time | `simulation ended: days` |
| Final temperature | Last `Nodal Information (Water)` block, node 1 |
| Fluid water mass | `Total mass in system at this time:` |
| Enthalpy | `Total enthalpy in system at this time:` |
| Heat input | `Total enthalpy input:` |
| Mineral inventory | `Total reactive mineral inventory (kg):` |
| Conversion extent | `MHYD STEP ACCEPTED:` lines, final ξ value |

## Significance

This test ensures the `mhyd` module does not produce spurious water sources or sinks when the system temperature is below the dehydration threshold. It validates:

- Correct thermodynamic equilibrium evaluation
- No numerical artifacts from the kinetic rate law at low temperatures
- Proper handling of non-zero initial conversion states
- Water mass conservation in the absence of reactions

Together with `mhyd_dehydration`, it provides comprehensive coverage of the epsomite hydrate transformation physics.

## References

- FEHM source: `mineral_reactions.f` (reaction rates and source terms), `geneqc.f` (coupled assembly)
- Companion test: `mhyd_dehydration` (active dehydration under hot, dry conditions)
