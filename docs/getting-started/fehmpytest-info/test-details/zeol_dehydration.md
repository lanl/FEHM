---
layout: page
title: zeol_dehydration
---

# zeol_dehydration

**Coupled air–water–heat regression test of the FEHM `zeol` macro:** mineral-water initialization, dehydration during a finite heating pulse, water and energy accounting, and correct advancement of the mineral state between accepted timesteps.

## Purpose and verification scope

The test uses a deliberately small, homogeneous, partially saturated domain to isolate the coupling between the zeolite water-balance calculation and FEHM's water-mass and thermal-energy equations. A uniform heat source operates for five days and is then switched off. FEHM continues to day 15 with no further applied heat.

The case is designed to catch regressions in four distinct behaviors:

1. **Initialization.** The initial equilibrium mineral-water fraction is computed and stored in both `fwater` and `fwater_old`. The first call to `zeolites` must therefore produce essentially zero artificial water or reaction-heat source at the initial state.
2. **Coupling.** Heating lowers the equilibrium mineral-water fraction; bound water is transferred to the pore fluid, and the associated reaction energy enters the thermal balance.
3. **Timestep bookkeeping.** `fwater_old` is updated to the accepted `fwater` value **only after** an accepted timestep. The mineral must not repeatedly release the same water at each subsequent nonlinear iteration or timestep.
4. **Source shutoff.** After the heat pulse ends, temperature and the equilibrium mineral-water fraction remain constant to numerical precision, so the reaction source terms approach zero.

**Classification:** this is a *numerical regression and conservation test*, not an independent experimental validation of zeolite dehydration thermodynamics. The expected temperature and fluid inventories are established reference outputs from the corrected FEHM implementation; the heat-pulse integral and mineral-water mass balance provide independent physical checks.

## Model setup and assumptions

| Property | Test configuration |
|:--|:--|
| Geometry | Nominal 1 m³ homogeneous test domain, based on the `grid.inp` mesh |
| Spatial discretization | 202 nodes; shared mesh `input/grid.inp` |
| Flow/thermal model | Coupled nonisothermal air–water–heat, with gas and liquid initially present |
| Initial temperature | 25 °C, spatially uniform |
| Initial pressure | 0.10 MPa (initial total pressure reported by FEHM) |
| Initial liquid saturation | 0.20; initial gas saturation approximately 0.80 |
| Porosity | 0.35 |
| Permeability | 1 × 10⁻¹⁵ m² |
| Rock density | 2165 kg m⁻³ |
| Rock specific heat | 931 J kg⁻¹ K⁻¹ |
| Thermal conductivity | 2 W m⁻¹ K⁻¹ (corresponding to FEHM's printed 2 × 10⁻⁶ MJ s⁻¹ m⁻¹ K⁻¹) |
| Hydrous-mineral fraction | `zeol` input of 0.10 (10% of solid material in the model's parameterization) |
| Fluid boundary conditions | No prescribed water or air inflow/outflow; effectively a closed mass system |
| Thermal boundary conditions | No external heat loss; only the specified heat source supplies energy |
| Heating schedule | 100 W from day 0 through day 5; 0 W from day 5 through day 15 |
| End time | 15 days |

These values are intended to make the dehydration mechanism easy to diagnose, **not** to represent a particular field site. The homogeneous initial state and spatially distributed heating minimize temperature gradients. There are no imposed advective fluid fluxes, injection/production wells, or external moisture sources.

The implemented `zeolites` routine describes an **equilibrium**, temperature-dependent mineral-water fraction, here called `theta` (the Fortran arrays are `fwater` and `fwater_old`). The water-pressure argument passed from the coupled equation assembly is calculated with `psat`, so this problem does **not** separately constrain the effect of an independently imposed relative humidity. It also does not test kinetic reaction rates.

### Heating-pulse calculation

The heat source should inject exactly

$$
Q_{\mathrm{ext}} = (100\ \mathrm{J\ s^{-1}})(5\ \mathrm{days})(86400\ \mathrm{s\ day^{-1}})
= 43.200000\ \mathrm{MJ}.
$$

After day 5 the instantaneous input rate and heat added per timestep should be zero; the **cumulative** supplied energy should remain 43.2 MJ through day 15. Since heat cannot leave the modeled system, the temperature should not drop simply because the source was turned off.

## Zeolite mass and energy bookkeeping

### Mineral-water initialization

On reading the `zeol` macro, `inzeol(0)` registers the hydrous-mineral fraction. During startup the corrected implementation also calls `inzeol(1)` **after the initial thermodynamic state and cell volumes are available**. This initializes the equilibrium mineral-water state and copies it into the old-time state:

```fortran
fwater_old(i) = fwater(i)
```

For this test, the internal coefficient `kzeol` is obtained from the input mineral fraction, porosity, and control volume. In the tested implementation,

$$
K = \sum_i kzeol_i
  = 353.55\, f_{\mathrm{zeol}}(1-\phi)V
  = 353.55(0.10)(0.65)(1.0)
  = 22.98075\ \mathrm{kg}.
$$

`K` is the **total scaling coefficient for mineral-associated water** in the `zeolites` source term. The debug output labels it `Total water inventory (kg)`; it should not be confused with the actual initial bound-water mass `K × theta_0`.

The reference run gives

$$
\begin{aligned}
K &= 22.9807492065\ \mathrm{kg},\\
\theta_0 &= 0.863642748685,\\
\theta_f &= 0.858405965820.
\end{aligned}
$$

### Water conservation

The code's mass-source contribution over one timestep is proportional to `kzeol × (theta_new - theta_old)`, with the sign interpreted by FEHM's balance equations. For a closed domain, the expected **positive** gain in pore-fluid water is the loss of mineral-bound water:

$$
\Delta M_{\mathrm{water}} = K(\theta_0-\theta_f)
 = 22.9807492065(0.863642748685-0.858405965820)
 \simeq 0.12034519\ \mathrm{kg}.
$$

FEHM reports approximately 69.7767 kg of initial fluid water and 69.8970 kg at day 15, an increase of approximately **0.1203 kg** at the printed precision. No external water is added or removed. The positive fluid-water gain must agree with the mineral-water loss. Gas/liquid partitioning may change, but it does not create an additional external water source.

### Reaction-energy accounting

The `zeolites` routine also adds the mineral reaction enthalpy to the coupled energy equation. For the closed system, a convenient check is

$$
Q_{\mathrm{ext}} \simeq (H_f-H_0)+Q_{\mathrm{rxn}},
$$

where `H` is the fluid/rock enthalpy printed in the standard FEHM global balance, and `Q_rxn` is the portion of applied energy associated with the mineral dehydration reaction (positive for energy consumed by dehydration in this test).

Using the printed balances,

$$
\begin{aligned}
H_0 &\simeq 40.1825\ \mathrm{MJ},\\
H_f &= 82.9978\ \mathrm{MJ},\\
H_f-H_0 &\simeq 42.8153\ \mathrm{MJ},\\
Q_{\mathrm{rxn, inferred}}
 &=43.2000-42.8153\simeq 0.3847\ \mathrm{MJ}.
\end{aligned}
$$

An independent evaluation using the `zeolites.f` reaction-enthalpy relationship gave approximately **0.384647 MJ**. The combined balance using these rounded values is 43.199947 MJ, approximately 0.000053 MJ (53 J) short of the supplied heat. Small discrepancies at this level are expected when subtracting quantities printed to limited precision. The standard FEHM *fluid/rock* energy diagnostic does not, by itself, include this separately accounted mineral reaction energy; it should not be interpreted as a full combined energy balance without the reaction term.

## Expected and observed results

The numerical reference is the corrected **FEHM 3.6.3.3** output generated on **2026-12-16**, with the zeolite initialization and accepted-timestep fixes. The reference case is the `0.10` `zeol` coupled air–water–heat model: initially 25 °C, liquid saturation 0.20, heating at 100 W for days 0–5, then zero heating for days 5–15. The table below reproduces **all ten fields in `compare/expected.json`**, including the absolute tolerances supplied with that reference. The passing regression run produced the same reported values at the precision shown.

| `expected.json` key | Reference value | Absolute tolerance | Physical meaning |
|:--|--:|--:|:--|
| `end_day` | 15.0 days | 1 × 10⁻⁷ days | Full run completed |
| `final_node_1_temperature_C` | 51.68205 °C | 0.05 °C | Final node-1 temperature |
| `final_fluid_water_kg` | 69.8970 kg | 0.002 kg | Final fluid-water inventory |
| `released_water_kg` | 0.1203 kg | 0.003 kg | Increase in fluid water |
| `final_fluid_rock_enthalpy_MJ` | 82.9978 MJ | 0.03 MJ | Final fluid/rock enthalpy |
| `total_external_heat_MJ` | 43.2 MJ | 0.002 MJ | Cumulative applied heat |
| `last_step_external_heat_MJ` | 0.0 MJ | 1 × 10⁻⁵ MJ | Heat supplied in final timestep |
| `mineral_reaction_energy_MJ` | 0.38465 MJ | 0.02 MJ | Reaction energy inferred from balance |
| `initial_zeol_inventory_kg` | 22.980749206542985 kg | 0.0001 kg | Initialized total `kzeol` coefficient |
| `final_theta` | 0.8584059658195952 | 0.0001 | Final mineral-water fraction; debug-dependent |

The numerical comparison applies an **absolute-error test** using the tolerance assigned to the quantity, i.e., the intended acceptance rule is `abs(computed − reference) <= absolute_tolerance`. These are **absolute**, not percentage, tolerances; for example, the node-1 temperature passes when it is within 0.05 °C of 51.68205 °C. The supplied JSON defines the reference values and limits; the Python checker is responsible for loading them, mapping the tolerance keys, and determining which checks are mandatory. In particular, `final_theta` is in the reference JSON but was reported as *debug optional* by the passing checker.

The following additional physical checks complement numerical baseline comparisons:

* **Heat-pulse integral:** `100 W × 5 days = 43.2 MJ`, regardless of the FEHM numerical solution.
* **Mineral-to-fluid water transfer:** `K × (theta_0 − theta_f) ≈ 0.120345 kg`, consistent with the approximately 0.1203-kg rise in fluid mass.
* **Combined energy accounting:** fluid/rock enthalpy increase of approximately 42.8153 MJ plus mineral reaction energy of approximately 0.38465 MJ accounts for the 43.2-MJ input, within printed-output precision.
* **Stationarity after day 5:** the accepted-step diagnostics give `T = 51.682049330095808 °C`, `theta = 0.85840596581959505` after heating, versus `T = 51.682049330095822 °C`, `theta = 0.85840596581959516` at the end of day 15. The changes are at roundoff scale.

**Interpretation:** the reference comparisons detect changes relative to an approved FEHM build, while the heat-integral and conservation relations check physical consistency. This is not an analytical transient-temperature benchmark or an experimental validation of clinoptilolite thermodynamics.

## How the automated comparison works

The test is run from `FEHM/fehmpytests/` with, for example:

```console
python fehmpytests.py <FEHM_EXECUTABLE> zeol_dehydration
```

The case-specific checker reads the FEHM text output file **`zeol_dehydration.out`** and compares extracted scalar values against the stored reference file **`compare/expected.json`**. This is not a byte-for-byte diff of complete FEHM output files, and it does not require every timestep's nonlinear iteration count or adaptive timestep size to match.

| File | Role in this test | Used for automated numeric comparison? |
|:--|:--|:--|
| `input/control/zeol_deydration.files` | Maps the input deck, mesh, and output names for FEHM | Input only |
| `input/zeol_deydration.dat` | Defines rock properties, initial state, `zeol` macro, time controls, and heat-pulse boundary conditions | Input only |
| `input/grid.inp` | Shared test geometry | Input only |
| `zeol_deydration.out` | FEHM run output generated during this test, containing the scalar diagnostics below | **Yes: primary data source** |
| `compare/expected.json` | Stored expected scalar values for the regression | **Yes: reference data** |
| Test-specific Python `check` function | Parses `zeol_deydration.out`, calculates differences and derived balances, evaluates pass/fail | **Yes: comparison implementation** |
| `zeol_dehydration.chk` | FEHM input-check/geometry summary | Diagnostic; not part of the described scalar check |
| `zeol_dehydration.fin` | FEHM final-state/restart output | Generated final state; not part of the described scalar check |
| `zeol_dehydration.err` | Error diagnostics when emitted | Troubleshooting only |

The checker selects the appropriate occurrences of recurring labels in `zeol_dehydration.out` rather than blindly using the first matching line:

| Quantity | Label/record in `zeol_dehydration.out` | Extraction or calculation |
|:--|:--|:--|
| End time | `simulation ended: days` | Parse final day count |
| Final temperature | Last reported `Nodal Information (Water)` block | Read temperature for node 1 |
| Initial/final fluid-water mass | `Total mass in system at this time:` | Read initial and final reported balances; take their difference for water release |
| Initial/final fluid/rock enthalpy | `Total enthalpy in system at this time:` | Read first and last reported balances; calculate enthalpy increase |
| Applied heat | `Total enthalpy input:` | Read cumulative value at the end of the run.|
| Final-step heat | `Enthalpy input this time step:` | Read the final-step value, which must be zero |
| Inferred reaction energy | Derived from the above | `cumulative heat − (final enthalpy − initial enthalpy)` |
| Initial mineral coefficient | `Total water inventory (kg):` | Parse initialization diagnostic, when emitted |
| Mineral state (optional) | `Node 1 fwater_old:`, `ZEOL STEP ACCEPTED:`, and/or `ZEOL DEBUG:` | Use available debug/accepted-state values for `theta_0` and `theta_f` |
| Mineral mass-balance cross-check (optional) | Derived from initialized coefficient and mineral fractions | `K × (theta_0 − theta_f)`; compare to fluid-mass gain |

### Tolerance mapping and pass/fail logic

`compare/expected.json` groups its data into `expected` and `absolute_tolerances`. The checker must use the correct tolerance key for each output quantity; the names are *not* always identical:

| Expected-value key | Absolute-tolerance key |
|:--|:--|
| `end_day` | `end_day` |
| `final_node_1_temperature_C` | `temperature_C` |
| `final_fluid_water_kg` | `fluid_water_kg` |
| `released_water_kg` | `released_water_kg` |
| `final_fluid_rock_enthalpy_MJ` | `enthalpy_MJ` |
| `total_external_heat_MJ` | `heat_MJ` |
| `last_step_external_heat_MJ` | `last_step_heat_MJ` |
| `mineral_reaction_energy_MJ` | `mineral_energy_MJ` |
| `initial_zeol_inventory_kg` | `initial_zeol_inventory_kg` |
| `final_theta` | `theta` |

For each enabled check, the parser extracts or computes the corresponding scalar from `zeol_dehydration.out`, looks up the expected value and its tolerance in `compare/expected.json`, and evaluates the absolute deviation. A missing **required** diagnostic, invalid value, or deviation larger than the specified tolerance causes a failure. Debug-derived measurements, particularly `final_theta`, may be optional according to the Python checker. The checker was not separately supplied here, so the precise missing-diagnostic behavior should be confirmed against its source rather than inferred from the JSON alone.

Do not use the generic `fehmpytests` contour/history tolerance in place of this custom test's `absolute_tolerances`. The reference metadata records that the accepted baseline comes from the corrected 2026-12-16 FEHM 3.6.3.3 output.

### Illustrative output records

```text
ZEOL INITIALIZATION COMPLETE
Total water inventory (kg):    22.980749206542985
Node 1 fwater_old:              0.86364274868470248
...
ZEOL STEP ACCEPTED:  72  T= 51.682049330095822  theta= 0.85840596581959516
...
Total mass in system at this time:       0.698970E+02 kg
Total enthalpy in system at this time:   0.829978E+02 MJ
Enthalpy input this time step:          0.000000E+00 MJ
Total enthalpy input:                   0.432000E+02 MJ
simulation ended: days  15.000000000000000000000
```

These lines illustrate the fields used in the comparison; they are not intended to be an exhaustive reproduction of `zeol_dehydration.out`.

## Limitations and future extensions

- **Not a cooling/rehydration test.** Removing the heater is not the same as forcing the system to cool: with adiabatic, closed boundaries, the temperature stays fixed after day 5. Rehydration under active cooling requires a separate problem.
- **Not an open-system dehydration test.** Water is transferred from mineral to pore fluid but cannot escape through an open gas boundary, and a prescribed dry-gas flow is not represented.
- **Not mineral-specific validation.** The existing `zeolites.f` clinoptilolite-style equilibrium and reaction-enthalpy formulation is tested as implemented; this case does not validate magnesium sulfate hydrate transformations or laboratory dehydration rates.
- **Not a restart test.** The final-state file may be written, but this regression does not check whether `fwater` and `fwater_old` persist correctly through restart/reload.
- **Not a solver-path benchmark.** Adaptive timestep counts and iteration counts can legitimately differ across compilers or solvers while the physical end-state checks pass.

## References and related code

- FEHM [Creating New Test Cases](https://lanl.github.io/FEHM/fehmpytest-info/newtest) and [Test-Case Descriptions](https://lanl.github.io/FEHM/fehmpytest-info/testdesc).
- FEHM source: `input_w_nondarcy.f` (reads `zeol`), `inzeol.f` (initialization), `zeolites.f` (water and energy terms), `geneqc.f` / `interblock_iso.f` (coupled equation assembly), and `fehmn.f` (accepted-timestep state update).
- Jordan, A. B., et al. (2015), *Hydrous Mineral Dehydration Around Heat-Generating Nuclear Waste in Bedded Salt Formations*, **Environmental Science & Technology**, 49, 6783–6790. [doi:10.1021/acs.est.5b01002](https://doi.org/10.1021/acs.est.5b01002). This is related FEHM dehydration work, **not** an analytical benchmark for the present zeolite-macro regression.
