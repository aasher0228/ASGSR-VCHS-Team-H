# Results folder: what each file contains

All simulation output, logs and figures are written here by the scripts in the parent folder. Units are SI throughout unless stated: time in seconds, concentration in mol/m³ (1 M = 1000 mol/m³), current density in A/m², voltage in V. "Sand's time" (τ) is the time at which the cathode concentration reaches zero.

Files come in four kinds: time series from MOOSE runs (one row per output step), summary tables, verification reports, and figures and logs.

---

## 1. Time series from MOOSE runs

Each one is a MOOSE CSV with one row per time step. Column names are the postprocessor names from the input file. `time` is always first.

### `table1_1d_orbit_5mA.csv`, `table1_1d_orbit_10mA.csv`, `table1_1d_orbit_20mA.csv`
1D runs of the planned copper cell (0.25 M CuSO₄, variable diffusivity) at the three currents in the poster's Table 1, with no convection.
- **Columns:** `time`, `c_cathode`, `c_anode`, `total_c`.
- **Interesting:** the zero crossing of `c_cathode` is Sand's time. These give 268.7, 67.2 and 16.8 s, against the poster's 269, 67 and 17 s. `total_c` stays constant (mass conservation).

### `table1_2d_*.csv`
2D versions of the same cases, written only if `run_poster_table.py --model 2d` is used.
- **Columns:** as in the 2D files below.

### `cell_1d_voltage_out.csv` (if run manually; default name)
1D cell with the electrolyte potential, Phase 4.
- **Columns:** `time`, `V_cell`, `V_conc`, `V_ohm`, `c_anode`, `c_cathode`, `c_cathode_analytic`, `total_c`.
- **Interesting:** `V_ohm` is the ohmic drop (about 0.0614 V, matching J·L/κ). `V_conc` is the concentration term, β·ln(c_anode/c_cathode). `V_cell` = `V_ohm` + `V_conc` rises slowly, about 0.12 V over the run, and steepens only in the last few percent before τ. The first row is the initial state, so its voltage columns may be 0 in older runs.

### `cell_2d_vertical_out.csv`, `cell_2d_horizontal_out.csv` (if run manually), and the 2D runs below
2D finite-volume runs with buoyancy-driven convection. The 2D cell is a slice, so concentrations are averages over the electrode face.
- **Columns:**
  - `time`
  - `c_cathode_avg`: average concentration at the cathode face. Its zero crossing is Sand's time.
  - `c_anode_avg`: average concentration at the anode face.
  - `c_first_column_min` (vertical) or `c_first_row_min` (horizontal): the lowest cell-centre concentration next to the cathode. Values below zero mean the cathode has run out, and this is where depletion starts.
  - `total_c`: total salt in the domain. It should stay constant.
  - `c_cathode_analytic`: the diffusion-only prediction at the cathode, for comparison.
  - `vel_x_max`, `vel_x_min`, `vel_y_max`, `vel_y_min`: extreme flow velocities (m/s). About 10⁻⁶ at the start is just the initial guess. Values near 10⁻⁵ to 10⁻⁴ are real convective flow.
- **Interesting:** when `c_cathode_avg` departs from `c_cathode_analytic`, convection has taken over. A run with no convection (zero gravity) follows the analytic curve exactly up to τ.

### `verify_orbit_v_5mA.csv`, `verify_orbit_v_10mA.csv`, `verify_orbit_v_20mA.csv`, `verify_orbit_h_5mA.csv`
2D zero-gravity runs for the verification suite (vertical and horizontal files).
- **Interesting:** Sand's time at 5 mA is 269.1 s (the formula gives 268.7 s). The vertical and horizontal files agree exactly at zero gravity.

### `verify_steady_half_Jstar.csv`, `verify_steady_double_Jstar.csv`
Runs below and above the diffusion limit J* (L = 2 mm).
- **Interesting:** below J*, `c_cathode_avg` settles at a steady value and never reaches zero. Above J*, Sand's time occurs.

### `verify_conv_*.csv`
Mesh and time-step convergence runs (for example `verify_conv_mesh_20x20.csv`, `verify_conv_dt_tau500.csv`).
- **Interesting:** the Sand's time moves by 9.9% at 20×20 cells, but by under 0.2% at 40×40 and finer. Time steps change it by under 0.2%.

### `verify_gcrit_vertical_<g>.csv`, `verify_gcrit_bottom_<g>.csv`, and `_upwind` versions
Critical-gravity sweep at 5 mA (`<g>` is in units of g, e.g. `0.002`). `_upwind` uses the first-order scheme for comparison.
- **Interesting:** in the vertical orientation, Sand's time is delayed (+1.9%, +6.0%, +35.9%) at 0.0005, 0.001 and 0.002 g, and erased at 0.004 g and above. The upwind and van Leer results agree closely. The `vel_*` columns show how flow grows with gravity.

### `verify_stable_5mA_1g.csv`
Cathode on top at 1 g: stable stratification, so no convection is expected.
- **Interesting:** Sand's time should stay near the diffusion value (269 s). This run crashed before the fix, so check it has been regenerated.

### `verify_seed_*.csv`
Sensitivity of the convective result to the size of the flux-modulation seed (0.1%, 1%, 5%) at 0.005 g. Larger seeds erase Sand's time in the cathode-at-bottom orientation.

### `bard_<orientation>_<current>.csv`
One 2D run per Bard (1961) current, for orientations `stable`, `down` (facing up, diffusion downward) and `vertical`. The file name uses the current in µA/cm², e.g. `bard_vertical_358.8.csv`.
- **Columns:** same as the 2D files above.
- **Interesting:** a run that shows Sand's time has `c_cathode_avg` crossing zero near the value in `bard_results.csv`. Runs that show no transition keep `c_cathode_avg` above zero to the end of the window.

---

## 2. Summary tables

### `table1_results.csv`
Output of `run_poster_table.py`, one row per case.
- **Columns:** `model` (1d or 2d), `case` (orbit, stable or vertical), `current_mA`, `J_A_per_m2`, `poster` (the poster's value and range), `moose_s` (simulated Sand's time, blank if none), `check` (within range or not).
- **Interesting:** the `check` column records whether each simulated time falls inside the poster's range.

### `bard_results.csv`
Output of `validate_bard.py`, one row per Bard current. This is the file that `plot_bard.py` reads.
- **Columns:**
  - `orientation`: `stable`, `down` or `vertical`.
  - `i0_uA_cm2`: current density, µA/cm².
  - `bard_tau_s`, `bard_k`: Bard's measured transition time and his constant i·τ^½/C⁰ (blank or `-` if he did not measure that current).
  - `sim_tau_s`: simulated transition time. **Blank means no transition** within the simulated window.
  - `sand_tau_s`: the diffusion-only (Sand's law) time at the same current.
- **Interesting:** the ratio `sim_tau_s / sand_tau_s` is the convective delay. It is about 1.00 where there is no convection, and the threshold is where the blank entries start. From the last run, the facing-up threshold lies between 215.5 and 242.1 µA/cm², and the vertical threshold between 245.5 and 300 µA/cm².

### `verify_2d_results.csv` (and `verify_2d_results_upwind.csv`)
Output of `verify_2d.py`, one row per check.
- **Columns:** `status` (PASS, FAIL or INFO), `test`, `detail`.
- **Interesting:** the PASS and FAIL rows give the verification record. INFO rows are measurements such as the critical-gravity bracket, not pass/fail tests.

---

## 3. Figures

- **`table1_comparison.png`**: poster Table 1 (orbit Sand's times) against the 1D MOOSE values, on log axes.
- **`bard_comparison.png`**: validation figure from `validate_bard.py`, with Bard's Table I, the simulations and the delay against current.
- **`bard_poster.png`**: poster-style three-panel figure from `plot_bard.py`. Panel A is Bard's transition-time constant, B is the convective delay with fitted curves, and C is the convection threshold against Bard's measured value and the old model's 240–300 µA/cm².

---

## 4. Logs

- **`*.log`**: the full MOOSE output for each run, including solver convergence and warnings. Check it first when a run is missing or looks wrong. Common messages:
  - *"Second order upwind limiting is not supported..."* is a warning about the van Leer scheme at the boundaries. It is known and does not stop the run.
  - *"DIVERGED_LINE_SEARCH"* or *"Solve failed, cutting timestep"* is normal near the end of a run, once the cathode concentration has gone negative. It only matters if the run stops early.
  - *"mpicxx: command not found"* means MOOSE was started outside the MOOSE conda environment.
