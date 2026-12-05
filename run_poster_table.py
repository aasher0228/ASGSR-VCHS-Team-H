#!/usr/bin/env python3
"""Run the MOOSE simulations for the poster's Table 1 and print the comparison.

Poster Table 1 (planned 0.25 M CuSO4 cell):
    current   J (A/m^2)   orbit (~0 g)      ground, vertical        ground, cathode down
    5 mA      100         269 s (229-315)   none                    269 s
    10 mA     200         67 s (57-79)      none                    67 s
    20 mA     400         17 s (14-20)      none / 22 s calibrated  17 s

Usage (from the folder with the .i files):
    python run_poster_table.py                      # 1D, the three orbit numbers (fast)
    python run_poster_table.py --model 2d           # 2D: orbit, stable ground, vertical ground (slow)
    python run_poster_table.py --model 2d --cases orbit stable --currents 5
    python run_poster_table.py --reuse              # re-print the table from existing CSVs
    python run_poster_table.py --dry-run            # show the commands without running

Writes results/table1_results.csv (and results/table1_comparison.png for the 1D run if matplotlib is installed).
All CSVs, logs and figures go into the results/ folder.
"""
import argparse
import csv
import math
import os
import shutil
import subprocess
import sys

RESULTS_DIR = "results"
F = 96485.332
Z, T_PLUS, C0, D_C0 = 2, 0.36, 250.0, 5.2e-10
AREA = 5e-5  # cathode area [m^2], from 5 mA <-> 100 A/m^2

# poster: current (mA) -> (central, low, high) orbit / stable-ground Sand's time [s]
POSTER = {5: (269, 229, 315), 10: (67, 57, 79), 20: (17, 14, 20)}
POSTER_VERTICAL = {5: "none", 10: "none", 20: "none (22 s calibrated)"}


def formula_tau(I_mA):
    """Textbook constant-D Sand's time at D(c0), for reference."""
    J = I_mA * 1e-3 / AREA
    return math.pi * D_C0 * (Z * C0 * F / (2 * J * (1 - T_PLUS))) ** 2


def read_cols(path, cols):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return [[float(r[c]) for r in rows] for c in cols]


def zero_crossing(t, v):
    for i in range(1, len(v)):
        if v[i] <= 0.0 < v[i - 1]:
            return t[i - 1] + (0.0 - v[i - 1]) * (t[i] - t[i - 1]) / (v[i] - v[i - 1])
    return None


def case_settings(model, case, mA, bias=1.08, L=0.01, ny=40):
    """Input file, extra command-line overrides, cathode column, run length for one run."""
    I = mA * 1e-3
    if model == "1d":
        return "cell_1d_cuso4.i", [f"I={I}"], "c_cathode", 1.3
    if case == "orbit":
        return "cell_2d_vertical.i", [f"I={I}", "g_scale=0"], "c_cathode_avg", 1.3
    if case == "vertical":
        return "cell_2d_vertical.i", [f"I={I}", "g_scale=1"], "c_cathode_avg", 2.0
    if case == "stable":
        return "cell_2d_horizontal.i", [
            f"I={I}", "g_scale=1", "cathode_top=1", "cathode_bnd=top", "anode_bnd=bottom"], "c_cathode_avg", 1.3
    raise ValueError(case)


def find_exe(user):
    if user:
        return user
    for cand in ("chazaviel/chazaviel-opt", "./chazaviel-opt", "chazaviel-opt"):
        if shutil.which(cand) or os.path.exists(cand):
            return cand
    return "chazaviel/chazaviel-opt"


def run_case(exe, mpi, model, case, mA, reuse, dry):
    infile, overrides, col, tfac = case_settings(model, case, mA)
    os.makedirs(RESULTS_DIR, exist_ok=True)
    base = os.path.join(RESULTS_DIR, f"table1_{model}_{case}_{mA}mA")
    csv_path = base + ".csv"
    cmd = ([ "mpiexec", "-n", str(mpi)] if mpi > 1 else []) + [
        exe, "-i", infile, *overrides, f"t_end_factor={tfac}",
        f"Outputs/file_base={base}", "Outputs/exodus=false"]
    if dry:
        print("  " + " ".join(cmd))
        return None, None, col
    if not (reuse and os.path.exists(csv_path)):
        print(f"  running {model} {case} {mA} mA ...", flush=True)
        try:
            with open(base + ".log", "w") as log:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
        except FileNotFoundError:
            print(f"    cannot start '{cmd[0]}': executable not found (use --exe /path/to/chazaviel-opt)")
            return None, None, col
        if rc != 0 and not os.path.exists(csv_path):
            print(f"    FAILED (exit {rc}); see {base}.log")
            try:
                if "mpicxx: command not found" in open(base + ".log").read():
                    print("    HINT: MOOSE could not find the MPI compiler (mpicxx). Activate the "
                          "conda environment you built MOOSE in (e.g. `conda activate moose`) "
                          "and run this script again from that shell.")
            except OSError:
                pass
            return None, None, col
    t, c = read_cols(csv_path, ["time", col])
    return zero_crossing(t, c), t[-1], col


def fmt_time(ts, t_end):
    if ts is not None:
        return f"{ts:7.1f} s"
    if t_end is None:
        return "   (no run)"
    return f"none by {t_end:.0f} s"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", choices=["1d", "2d"], default="1d")
    ap.add_argument("--currents", type=int, nargs="+", default=[5, 10, 20], help="mA")
    ap.add_argument("--cases", nargs="+", default=["orbit", "stable", "vertical"],
                    choices=["orbit", "stable", "vertical"], help="2D cases")
    ap.add_argument("--exe", default=None, help="path to the MOOSE executable")
    ap.add_argument("--mpi", type=int, default=1, help="MPI ranks for each run")
    ap.add_argument("--reuse", action="store_true", help="use existing results/table1_*.csv files")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    exe = find_exe(a.exe)
    cases = ["orbit"] if a.model == "1d" else a.cases
    results = []  # (case, mA, J, poster text, moose seconds or None, t_end)
    for case in cases:
        if a.model == "2d":
            print(f"\n2D case: {case}")
        for mA in a.currents:
            ts, t_end, _ = run_case(exe, a.mpi, a.model, case, mA, a.reuse, a.dry_run)
            results.append((case, mA, ts, t_end))
    if a.dry_run:
        return

    rows = []
    title = "POSTER TABLE 1 vs MOOSE" + (" (1D, orbit / stable ground)" if a.model == "1d" else " (2D)")
    print("\n" + "=" * 86)
    print(title)
    print("=" * 86)
    print(f"{'case':9s}{'current':>8s}{'J (A/m2)':>10s}  {'poster':>22s}  {'constant-D':>10s}  {'MOOSE':>16s}  check")
    for case, mA, ts, t_end in results:
        J = mA * 1e-3 / AREA
        stable_like = case in ("orbit", "stable")
        if t_end is None:
            print(f"{case:9s}{mA:>6d} mA{J:>10.0f}  {'':>22s}  {formula_tau(mA):>8.1f} s  {'RUN FAILED':>16s}  see table1_{a.model}_{case}_{mA}mA.log")
            rows.append([a.model, case, mA, J, "", "", "run failed"])
            continue
        if stable_like:
            cen, lo, hi = POSTER[mA] if mA in POSTER else (None, None, None)
            ptxt = f"{cen} s ({lo}-{hi})" if cen else "-"
            if ts is None:
                ok = "no Sand's time"
            elif cen:
                ok = "within range" if lo <= ts <= hi else "OUTSIDE range"
                ok += f", {100 * (ts - cen) / cen:+.1f}% vs {cen} s"
            else:
                ok = ""
        else:
            ptxt = POSTER_VERTICAL.get(mA, "-")
            ok = ("no Sand's time (matches poster)" if ts is None
                  else f"Sand's time at {ts:.1f} s (poster: none)")
        print(f"{case:9s}{mA:>6d} mA{J:>10.0f}  {ptxt:>22s}  {formula_tau(mA):>8.1f} s  {fmt_time(ts, t_end):>16s}  {ok}")
        rows.append([a.model, case, mA, J, ptxt, "" if ts is None else ts, ok])
    print("=" * 86)
    print("constant-D = textbook formula with D(0.25 M) = 5.2e-10 m2/s; the poster and MOOSE use D(c).")

    with open(os.path.join(RESULTS_DIR, "table1_results.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "case", "current_mA", "J_A_per_m2", "poster", "moose_s", "check"])
        w.writerows(rows)
    print(f"saved {os.path.join(RESULTS_DIR, 'table1_results.csv')}")

    if a.model == "1d":
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(6, 4))
            xs = [r[1] for r in results]
            for mA in xs:
                cen, lo, hi = POSTER[mA]
                ax.errorbar(mA, cen, yerr=[[cen - lo], [hi - cen]], fmt="s", color="tab:blue",
                            capsize=5, label="poster (range)" if mA == xs[0] else None)
            ax.plot(xs, [r[2] for r in results], "o", color="tab:red", markersize=9, label="MOOSE 1D")
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xticks(xs); ax.set_xticklabels([f"{x} mA" for x in xs])
            ax.set_ylabel("Sand's time (s)"); ax.set_title("Orbit Sand's time: poster vs MOOSE")
            ax.legend(); ax.grid(True, which="both", alpha=0.3)
            out = os.path.join(RESULTS_DIR, "table1_comparison.png")
            fig.tight_layout(); fig.savefig(out, dpi=200)
            print(f"saved {out}")
        except Exception as e:  # matplotlib missing or failed: the table above is enough
            print(f"(figure skipped: {e})")


if __name__ == "__main__":
    sys.exit(main())
