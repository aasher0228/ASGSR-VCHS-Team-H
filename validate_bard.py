#!/usr/bin/env python3
"""Validate the 2D MOOSE model against Bard (1961), Anal. Chem. 33, 11: reduction of 5.00 mM
silver(I) at a 1.00 cm^2 shielded disk, three orientations, with the transition (Sand's) times
of his Table I.

Run from the folder with the .i files, in the shell where MOOSE works:
    python validate_bard.py --quick --mpi 4          # 3 currents per orientation (start here)
    python validate_bard.py --mpi 4                  # the full set of currents
    python validate_bard.py --set down=190,200,210   # replace the current list of one orientation
    python validate_bard.py --reuse                  # redo the table and figure from existing CSVs
    python validate_bard.py --dry-run                # print the commands only

Orientations (Bard's Figure 1):
  stable    horizontal, diffusion upwards (electrode on top, depleted fluid is lighter and stays up)
  down      horizontal, diffusion downwards (electrode facing up: unstable, plumes rise)
  vertical  vertical electrode

Model choices (all adjustable on the command line):
  * Bard's solution has 0.2 M KNO3 (+0.01 M HNO3) in excess, so Ag+ moves by diffusion only:
    the flux at the electrode is J/(zF) (tp = 0), z = 1, and there is no counter electrode in the
    cell (anode_frac = 0).
  * D is fitted to Bard's own stable-orientation constant i*tau^0.5/C = 397.6, which gives
    D = 2.16e-9 m^2/s. The stable orientation therefore matches by construction. The independent
    tests are the vertical and facing-up orientations: the convection threshold (Bard: no
    transition below 210 uA/cm^2 vertical, 215 uA/cm^2 facing up) and the tau(i) curves.
  * Density slope of the solution with respect to the silver concentration, --drho, defaults to
    0.142 kg/m^3 per mol/m^3 (AgNO3 from the old properties.py). Replacing Ag+ by K+ in the
    excess electrolyte would give a smaller effective value, about 0.08 (see the chat).
  * 2D slice: electrode width 1.128 cm (a 1 cm^2 disk), depth into the solution 2 cm, closed box.
Not modelled (Bard's short-time rise at tau < 5 s: double layer, roughness) or approximated
(3D disk geometry, edge effects, the glass mantle).
"""
import argparse
import csv
import math
import os
import subprocess
import sys

from run_poster_table import RESULTS_DIR, find_exe, zero_crossing

F = 96485.332
C0 = 5.0                         # mol/m^3 (5.00 mM)
AREA = 1e-4                      # m^2 (1.00 cm^2)
HC = 0.01128                     # electrode extent in the 2D slice [m]
WC = AREA / HC                   # depth, so that Hc*Wc = 1 cm^2
CONST = 397.64                   # mean of Bard's stable-orientation i*tau^0.5/C
D_FIT = (CONST / (0.5 * math.sqrt(math.pi) * F)) ** 2 * 1e-4   # m^2/s (2.16e-9)

# Bard Table I (shielded electrodes, 1.00 cm^2): (i0 uA/cm^2, tau s, i*tau^0.5/C)
BARD = {
    "stable": [(114.6, 303.0, 399.6), (165.6, 145.2, 397.6), (248.6, 63.5, 396.8),
               (429.2, 21.6, 398.0), (719.0, 7.57, 396.2)],
    "down": [(215.5, 109.0, 451), (223.3, 91.9, 428), (242.1, 71.7, 411), (270.2, 55.4, 402),
             (291.1, 47.6, 402), (410.8, 24.0, 405), (468.8, 18.39, 401), (721.0, 7.87, 403)],
    "vertical": [(220.4, 183.0, 597), (230.0, 110.0, 482), (245.5, 80.6, 441), (358.8, 31.38, 402),
                 (470.7, 18.20, 402), (730.4, 7.66, 405)],
}
BARD_THRESHOLD = {"down": 215.0, "vertical": 210.0}   # "no transition for i0 < ..."
NAMES = {"stable": "horizontal, diffusion upwards (stable)",
         "down": "horizontal, diffusion downwards",
         "vertical": "vertical"}
CURRENTS = {"stable": [114.6, 248.6, 429.2],
            "down": [190, 215.5, 242.1, 270.2, 291.1, 410.8],
            "vertical": [190, 210, 220.4, 245.5, 300, 358.8]}
QUICK = {"stable": [248.6], "down": [215.5, 270.2, 410.8], "vertical": [210, 245.5, 358.8]}


def sand_time(i_uA):
    J = i_uA * 1e-2   # A/m^2
    return math.pi * D_FIT * (C0 * F / (2 * J)) ** 2


def case(orient, i_uA, a):
    I = i_uA * 1e-2 * AREA
    ov = [f"I={I}", f"c0={C0}", "z=1", "tp=0", "anode_frac=0", f"D250={D_FIT}", "D_ratio=1.0",
          f"rho0={a.rho0}", f"mu={a.mu}", f"drho_dc={a.drho}", f"Hc={HC}", f"Wc={WC}",
          f"Ha={HC}", f"Wa={WC}", "L=0.02", "bias=1.06", "g_scale=1"]
    if orient == "vertical":
        infile, ov = "cell_2d_vertical.i", ov + ["nx=60", "ny=40"]
    else:
        infile, ov = "cell_2d_horizontal.i", ov + ["nx=40", "ny=60", f"pert={a.pert}", f"nmodes={a.nmodes}"]
        if orient == "stable":
            ov += ["cathode_top=1", "cathode_bnd=top", "anode_bnd=bottom"]
    tf = max(1.3, min(a.tfmax, a.tmax / sand_time(i_uA)))
    return infile, ov + list(a.extra), tf


def run(orient, i_uA, a):
    infile, ov, tf = case(orient, i_uA, a)
    os.makedirs(RESULTS_DIR, exist_ok=True)
    base = os.path.join(RESULTS_DIR, f"bard_{orient}_{i_uA:g}{a.tag}")
    path = base + ".csv"
    cmd = (["mpiexec", "-n", str(a.mpi)] if a.mpi > 1 else []) + [
        a.exe, "-i", infile, *ov, f"t_end_factor={tf}", f"Outputs/file_base={base}", "Outputs/exodus=false"]
    if a.dry_run:
        print("  " + " ".join(cmd))
        return None
    if not (a.reuse and os.path.exists(path)):
        print(f"  running {orient} {i_uA:g} uA/cm2 (to {tf:.2f} x Sand tau = {tf * sand_time(i_uA):.0f} s) ...", flush=True)
        try:
            with open(base + ".log", "w") as log:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
        except FileNotFoundError:
            print(f"    cannot start '{cmd[0]}' (use --exe)")
            return None
        if rc != 0 and not os.path.exists(path):
            print(f"    FAILED (exit {rc}); see {base}.log")
            return None
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    t = [float(r["time"]) for r in rows]
    c = [float(r["c_cathode_avg"]) for r in rows]
    return zero_crossing(t, c), t[-1]


def bard_at(orient, i_uA):
    for i, tau, k in BARD[orient]:
        if abs(i - i_uA) < 0.15:
            return tau, k
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orient", nargs="+", default=["stable", "down", "vertical"],
                    choices=["stable", "down", "vertical"])
    ap.add_argument("--quick", action="store_true", help="fewer currents per orientation")
    ap.add_argument("--set", nargs="*", default=[], help="orientation=i1,i2,... (uA/cm^2) to replace a list")
    ap.add_argument("--drho", type=float, default=0.142, help="d(rho)/dc [kg/m^3 per mol/m^3]")
    ap.add_argument("--rho0", type=float, default=1010.0, help="solution density [kg/m^3]")
    ap.add_argument("--mu", type=float, default=8.9e-4, help="viscosity [Pa s]")
    ap.add_argument("--pert", type=float, default=0.01, help="flux-modulation seed (horizontal runs)")
    ap.add_argument("--nmodes", type=int, default=4)
    ap.add_argument("--tmax", type=float, default=300.0, help="longest observation window [s]")
    ap.add_argument("--tfmax", type=float, default=3.0, help="longest run in units of Sand's time")
    ap.add_argument("--extra", nargs="*", default=[], help="extra overrides for every run, e.g. nx=80")
    ap.add_argument("--tag", default="", help="suffix for output names")
    ap.add_argument("--exe", default=None)
    ap.add_argument("--mpi", type=int, default=1)
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    a.exe = find_exe(a.exe)

    # The Bard runs need the anode_frac switch, which older copies of the 2D files lack.
    needed = {"vertical": "cell_2d_vertical.i"}
    needed.update({"stable": "cell_2d_horizontal.i", "down": "cell_2d_horizontal.i"})
    for o in a.orient:
        fn = needed[o]
        if os.path.exists(fn) and "anode_frac" not in open(fn).read():
            sys.exit(f"ERROR: {fn} is an older version without the 'anode_frac' parameter. "
                     "Download the latest cell_2d_vertical.i and cell_2d_horizontal.i and replace yours.")

    cur = {k: list(v) for k, v in (QUICK if a.quick else CURRENTS).items()}
    for item in a.set:
        k, v = item.split("=")
        cur[k] = [float(x) for x in v.split(",")]

    print(f"D (fitted to Bard's stable constant {CONST}) = {D_FIT:.4g} m^2/s; drho_dc = {a.drho}")
    results = []   # (orient, i, tau_sim or None, t_end)
    for o in a.orient:
        print(f"\n== {NAMES[o]} ==")
        for i in cur[o]:
            r = run(o, i, a)
            if r is not None:
                results.append((o, i, r[0], r[1]))
    if a.dry_run:
        return 0

    print("\n" + "=" * 100)
    print("BARD (1961) TABLE I vs MOOSE  (5.00 mM Ag+, 1.00 cm^2, 25 C)")
    print("=" * 100)
    print(f"{'orientation':10s}{'i0':>8s} | {'Bard tau':>9s}{'Bard k':>8s} | {'sim tau':>10s}{'sim k':>8s}"
          f" | {'Sand tau':>9s}{'sim/Sand':>9s}")
    print("k = i0*tau^0.5/C0 in uA s^0.5 cm^-2 mM^-1; Sand's-law value 397.6")
    rows = []
    for o, i, tau, t_end in results:
        b = bard_at(o, i)
        bt, bk = (f"{b[0]:.1f}", f"{b[1]:.0f}") if b else ("-", "-")
        ts = sand_time(i)
        if tau is None:
            st, sk, ratio = f"none/{t_end:.0f}s", "-", "-"
        else:
            st, sk, ratio = f"{tau:.1f}", f"{i * math.sqrt(tau) / C0:.0f}", f"{tau / ts:.2f}"
        print(f"{o:10s}{i:>8g} | {bt:>9s}{bk:>8s} | {st:>10s}{sk:>8s} | {ts:>9.1f}{ratio:>9s}")
        rows.append([o, i, bt, bk, "" if tau is None else tau, ts])

    print("\nConvection threshold (lowest current with a Sand's time within the window):")
    for o in ("down", "vertical"):
        rs = sorted((i, tau) for oo, i, tau, _ in results if oo == o)
        if not rs:
            continue
        has = [i for i, tau in rs if tau is not None]
        none = [i for i, tau in rs if tau is None]
        lo = max([i for i in none if not has or i < min(has)], default=None)
        hi = min(has, default=None)
        if hi is None:
            msg = f"no transition at any tested current (up to {rs[-1][0]:g}); the threshold is above that"
        elif lo is None:
            msg = f"transitions at all tested currents (lowest {hi:g}); threshold is below that"
        else:
            msg = f"between {lo:g} (no transition) and {hi:g} uA/cm2"
        print(f"  {NAMES[o]}: simulated {msg}; Bard measured {BARD_THRESHOLD[o]:g}; old model 240-300")

    csv_out = os.path.join(RESULTS_DIR, f"bard_results{a.tag}.csv")
    with open(csv_out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["orientation", "i0_uA_cm2", "bard_tau_s", "bard_k", "sim_tau_s", "sand_tau_s"])
        w.writerows(rows)
    print(f"saved {csv_out}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        col = {"stable": "tab:blue", "down": "tab:red", "vertical": "tab:green"}
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
        for o in ("stable", "down", "vertical"):
            bd = BARD[o]
            ax1.plot([x[1] for x in bd], [x[2] for x in bd], "o", color=col[o], label=f"Bard: {o}")
            ax2.plot([x[0] for x in bd], [x[1] / sand_time(x[0]) for x in bd], "o", color=col[o])
            sim = [(i, tau) for oo, i, tau, _ in results if oo == o and tau is not None]
            ax1.plot([t for _, t in sim], [i * math.sqrt(t) / C0 for i, t in sim], "s", mfc="none",
                     color=col[o], markersize=9, label=f"MOOSE: {o}")
            ax2.plot([i for i, _ in sim], [t / sand_time(i) for i, t in sim], "s", mfc="none",
                     color=col[o], markersize=9)
            gone = [(i, te) for oo, i, tau, te in results if oo == o and tau is None]
            ax2.plot([i for i, _ in gone], [te / sand_time(i) for i, te in gone], "^", color=col[o], markersize=9)
        ax1.axhline(CONST, color="k", ls="--", lw=1, label="Sand's law")
        ax1.set_xscale("log"); ax1.set_xlabel("transition time (s)")
        ax1.set_ylabel("i0 tau^0.5 / C0   (uA s^0.5 cm^-2 mM^-1)"); ax1.set_ylim(380, 650)
        ax1.set_title("Bard Fig. 5 / Table I"); ax1.legend(fontsize=7); ax1.grid(True, alpha=0.3)
        ax2.axhline(1, color="k", ls="--", lw=1)
        ax2.set_yscale("log"); ax2.set_xlabel("current density (uA/cm^2)")
        ax2.set_ylabel("transition time / Sand's time"); ax2.grid(True, which="both", alpha=0.3)
        ax2.set_title("Convection delay (triangles: no transition by end of run)")
        fig_out = os.path.join(RESULTS_DIR, f"bard_comparison{a.tag}.png")
        fig.tight_layout(); fig.savefig(fig_out, dpi=200)
        print(f"saved {fig_out}")
    except Exception as e:
        print(f"(figure skipped: {e})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
