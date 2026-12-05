# Python scripts: usage and results

Run all commands from the folder that holds the `.i` input files and the `.py` scripts. Every file the scripts produce goes into `results/` (see `results/README_results.md` for what each file contains).

The MOOSE runs need MOOSE's conda environment, so start the shell with `conda activate moose` first. The scripts find the MOOSE executable as `chazaviel/chazaviel-opt` by default; pass `--exe /path/to/chazaviel-opt` to use another one. Add `--mpi 4` to run each MOOSE job on 4 cores.

**Keep the scripts together.** `verify_2d.py`, `validate_bard.py` and `plot_bard.py` import from the others.

**Moving old files.** If you have result files in the main folder from before this change, move them with:
```
mkdir -p results && mv *.csv *.png *.log results/
```
(Do not move the `.i` or `.py` files.)

---

## Simulation drivers (these run MOOSE)

### `run_poster_table.py`
Runs the planned copper cell at the three currents in the poster's Table 1 and prints the poster value, the textbook value and the MOOSE value side by side.

```
python run_poster_table.py                       # 1D orbit, 5/10/20 mA (fast, the default)
python run_poster_table.py --model 2d            # 2D: orbit, stable and vertical (slow)
python run_poster_table.py --model 2d --cases orbit --currents 5
python run_poster_table.py --reuse               # reprint the table from existing results
python run_poster_table.py --dry-run             # show the MOOSE commands only
```
- **Results:** the 1D orbit Sand's times 268.7, 67.2 and 16.8 s, against the poster's 269, 67 and 17 s. Also writes `results/table1_results.csv` and `results/table1_comparison.png`.

### `verify_2d.py`
The verification suite for the 2D finite-volume models. It runs a set of checks, cheapest first, and reports PASS, FAIL or INFO for each.

```
python verify_2d.py --tests orbit                          # zero gravity vs the formula (quick)
python verify_2d.py --tests orbit steady                   # plus steady state below and above J*
python verify_2d.py --tests converge                       # mesh and time-step convergence
python verify_2d.py --tests stable                         # cathode on top at 1 g
python verify_2d.py --tests gcrit --orient vertical        # critical-gravity sweep at 5 mA
python verify_2d.py --tests gcrit --gcrit-currents 10 --orient vertical --extra nx=80
python verify_2d.py --tests seed                           # sensitivity to the flux seed
python verify_2d.py --tests all --mpi 4                    # everything (many hours)
python verify_2d.py --tests gcrit --orient vertical --extra c_interp=upwind --tag _upwind
python verify_2d.py --reuse                                # reprint from existing results
```
- `--extra` passes extra overrides to every run (for example a finer mesh with `nx=80`). `--tag` adds a suffix to output names so that runs with different settings do not overwrite each other.
- **Results:** a PASS/FAIL record of the 2D model. Its main findings are that the orbit Sand's time matches the formula within 0.2% at 5 mA, the steady state below J* matches exactly, and the vertical critical gravity at 5 mA is between 0.002 and 0.004 g. Writes `results/verify_2d_results.csv` and the run files.

### `validate_bard.py`
Simulates Bard's (1961) silver cell (5 mM Ag⁺, 1 cm² shielded disk) in three orientations at the currents in his Table I, and compares the transition times.

```
python validate_bard.py --quick --mpi 4                   # 3 currents per orientation (start here)
python validate_bard.py --mpi 4                           # all currents in Bard's table
python validate_bard.py --orient down vertical --mpi 4    # only some orientations
python validate_bard.py --set down=215.5,222,228,242.1 --mpi 4   # replace the current list
python validate_bard.py --drho 0.079 --tag _drho079 --mpi 4     # test the density slope
python validate_bard.py --reuse                           # redo the table and figure from results
```
- `--drho` sets the density change with concentration, the main uncertain input. `--tag` keeps a second run set separate.
- **Results:** the convection thresholds for facing up and vertical, against Bard's 215 and 210 µA/cm². From the last run, facing up lies between 215.5 and 242.1 µA/cm² and vertical between 245.5 and 300 µA/cm², so the model is 0 to 40% high. Writes `results/bard_results.csv`, `results/bard_comparison.png` and the per-run CSVs.

---

## Analysis scripts (these read existing CSVs, no MOOSE needed)

### `sand_analytic.py`
Computes the textbook Sand's time τ = πD(zc₀F/(2Jt₋))² for a given current, and compares it with a simulated cathode concentration.

```
python sand_analytic.py                                       # formula only, for the default cell
python sand_analytic.py --I 0.04 --L 0.005                   # another current or gap
python sand_analytic.py --csv table1_1d_orbit_5mA.csv        # compare with a run (looked up in results/)
```
- **Results:** the analytic τ, the diffusion length at τ, and the relative error of the simulated zero crossing. This is the Sand's law check, which agrees to 0.001% in 1D.
- It is also imported by the other analysis scripts, so keep it in the same folder.

### `analyze_convection.py`
Summarises a 2D run: whether Sand's time occurred, when convection took over from diffusion, and how fast the flow got.

```
python analyze_convection.py cell_2d_horizontal_out.csv
python analyze_convection.py verify_gcrit_vertical_0.002.csv --tau 3570.12 --tol 0.02
```
- **Results:** the Sand's time (or that none occurred), the time the run departs from the diffusion curve, the lowest cathode concentration, and the peak flow speeds.

### `analyze_voltage.py`
Analyses the cell voltage from the 1D potential run (`cell_1d_voltage.i`).

```
python analyze_voltage.py --csv cell_1d_voltage_out.csv
```
- **Results:** the starting voltage against the analytic ohmic value J·L/κ, the voltage at fractions of τ, and the time the voltage starts to rise by a given amount or at a given slope. Its main finding is that the voltage rises gradually, so the onset time depends strongly on the criterion chosen.

### `plot_bard.py`
Draws the poster-style Bard figure from `bard_results.csv`: Bard's transition-time constant, the convective delay with fitted curves, and the convection threshold.

```
python plot_bard.py                                                  # uses results/bard_results.csv
python plot_bard.py --series "drho 0.079=results/bard_results_drho079.csv"   # overlay a second run set
python plot_bard.py --out results/my_figure.png
```
- **Results:** `results/bard_poster.png`, a three-panel figure, and a printed threshold bracket for each orientation. It needs no MOOSE runs, so it is quick to rerun after changing the styling.

---

## Which script to use for what

| Question | Script |
|---|---|
| Do the poster's orbit numbers (269, 67, 17 s) come out? | `run_poster_table.py` |
| Does the 2D model reproduce diffusion and convection correctly? | `verify_2d.py` |
| How does the model compare with Bard (1961)? | `validate_bard.py`, then `plot_bard.py` |
| What happened in one 2D run? | `analyze_convection.py` |
| What happened in one voltage run? | `analyze_voltage.py` |
| Is a simulated time consistent with the formula? | `sand_analytic.py` |

Note: if you still have an older `analyze_voltage_fixed.py` in your folder, the current `analyze_voltage.py` replaces it, so you can delete the old one.
