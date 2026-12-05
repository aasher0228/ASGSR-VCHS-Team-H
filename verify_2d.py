#!/usr/bin/env python3
"""Verification suite for the 2D finite-volume models (cell_2d_vertical.i, cell_2d_horizontal.i).

Run from the folder with the .i files, in the shell where MOOSE works (conda activate moose).

    python verify_2d.py --tests orbit            # cheapest: no gravity, vs. the diffusion formula
    python verify_2d.py --tests orbit steady     # + steady state below the diffusion limit J*
    python verify_2d.py --tests converge         # mesh and time-step convergence
    python verify_2d.py --tests stable gcrit     # convection checks (slow)
    python verify_2d.py --tests all --mpi 4
    python verify_2d.py --tests orbit --extra nx=80   # finer mesh across the gap for every run
    python verify_2d.py --tests gcrit --orient vertical --extra c_interp=upwind --tag _upwind
                                                 # same sweep with another scheme, files kept separate
    python verify_2d.py --reuse                  # re-print results from existing verify_*.csv
    python verify_2d.py --dry-run                # list the commands only

Tests
  orbit     g = 0 at 5/10/20 mA: Sand's time vs. the formula (PASS if within 1%), mass conserved,
            no spurious flow; horizontal file agrees with the vertical file.
  steady    L = 2 mm, J = 0.5 J*: the cathode concentration must settle at c0 - t- J L / (2 z F D)
            and Sand's time must never occur (the poster's "below J* no Sand's time"); J = 2 J*
            must give a Sand's time close to the formula.
  converge  mesh (nx = ny = 20, 40, 80) and time step (nsteps_per_tau = 500, 1000, 2000) at g = 0.
  stable    cathode on TOP at 1 g: stable stratification, so Sand's time must stay at the
            diffusion value (PASS if within 3%). If the buoyancy sign were wrong this would convect.
  gcrit     g from 5e-4 to 1e-2 g at 5 mA (times (I/5)^4 for other currents, the poster's J^4 scaling),
            vertical and cathode-at-bottom: brackets the critical gravity (poster: about 0.002 g
            at 5 mA). Options: --gcrit-currents 5 10, --orient vertical. Reported, not pass/fail.
  seed      cathode-bottom at a fixed g, flux-modulation amplitude 0.1%, 1%, 5%: how much the
            convective result depends on the seed. Reported, not pass/fail.
Results are also written to results/verify_2d_results.csv; all run CSVs and logs go to results/.
"""
import argparse
import csv
import math
import os
import subprocess
import sys

from run_poster_table import RESULTS_DIR, find_exe, zero_crossing

F, Z, TP, C0 = 96485.332, 2, 0.36, 250.0
D_EFF = 5.2e-10 * 1.158          # effective D used by the 2D files
AREA = 5e-5                       # Hc * Wc [m^2]
BIAS, NY, L0 = 1.08, 40, 0.01     # defaults in the 2D files
VERT, HORIZ = "cell_2d_vertical.i", "cell_2d_horizontal.i"


def tau_formula(mA, L=None):
    J = mA * 1e-3 / AREA
    return math.pi * D_EFF * (Z * C0 * F / (2 * J * (1 - TP))) ** 2


class Result:
    def __init__(self, label, ok, rows=None):
        self.label, self.ok, self.rows = label, ok, rows or []

    def col(self, name):
        return [float(r[name]) for r in self.rows]

    def sand(self):
        return zero_crossing(self.col("time"), self.col("c_cathode_avg")) if self.ok else None

    def t_end(self):
        return self.col("time")[-1] if self.ok else None

    def peak_speed(self):
        names = ["vel_x_max", "vel_x_min", "vel_y_max", "vel_y_min"]
        return max(max(abs(float(r[n])) for n in names) for r in self.rows[1:]) if self.ok else None


def overrides(orientation, mA, g_scale, **extra):
    """Command-line overrides. orientation: 'vertical', 'bottom' (cathode at bottom) or 'top'."""
    ov = [f"I={mA * 1e-3}", f"g_scale={g_scale}"]
    infile = VERT if orientation == "vertical" else HORIZ
    if orientation == "top":
        ov += ["cathode_top=1", "cathode_bnd=top", "anode_bnd=bottom"]
    ov += [f"{k}={v}" for k, v in extra.items()]
    return infile, ov


def run(label, infile, ov, tfac, ctx):
    os.makedirs(RESULTS_DIR, exist_ok=True)
    base = os.path.join(RESULTS_DIR, f"verify_{label}{ctx.tag}")
    path = base + ".csv"
    cmd = (["mpiexec", "-n", str(ctx.mpi)] if ctx.mpi > 1 else []) + [
        ctx.exe, "-i", infile, *ctx.extra, *ov, f"t_end_factor={tfac}", f"Outputs/file_base={base}",
        "Outputs/exodus=false"]
    if ctx.dry_run:
        print("  " + " ".join(cmd))
        return Result(label, False)
    if not (ctx.reuse and os.path.exists(path)):
        print(f"  running {label} ...", flush=True)
        try:
            with open(base + ".log", "w") as log:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
        except FileNotFoundError:
            print(f"    cannot start '{cmd[0]}' (use --exe)")
            return Result(label, False)
        if rc != 0 and not os.path.exists(path):
            print(f"    FAILED (exit {rc}); see {base}.log")
            return Result(label, False)
    with open(path, newline="") as f:
        return Result(label, True, list(csv.DictReader(f)))


class Report:
    def __init__(self):
        self.lines = []

    quiet = False

    def add(self, status, name, detail):
        if self.quiet:
            return
        self.lines.append((status, name, detail))
        print(f"  [{status}] {name}: {detail}")


def pct(a, b):
    return 100.0 * (a - b) / b


# ------------------------------------------------------------------ tests
def t_orbit(ctx, rep):
    base5 = None
    for mA in ctx.currents:
        res = run(f"orbit_v_{mA}mA", *overrides("vertical", mA, 0), 1.3, ctx)
        if not res.ok:
            rep.add("FAIL", f"orbit vertical {mA} mA", "run failed")
            continue
        ts, tf = res.sand(), tau_formula(mA)
        if mA == 5:
            base5 = ts
        if ts is None:
            rep.add("FAIL", f"orbit vertical {mA} mA", "cathode never reached zero")
        else:
            e = pct(ts, tf)
            rep.add("PASS" if abs(e) <= 1.0 else "FAIL", f"orbit vertical {mA} mA",
                    f"Sand's time {ts:.1f} s vs formula {tf:.1f} s ({e:+.2f}%)")
        tc = res.col("total_c")
        drift = (max(tc) - min(tc)) / tc[0]
        rep.add("PASS" if drift < 1e-6 else "FAIL", f"mass conservation {mA} mA", f"relative drift {drift:.1e}")
        v = res.peak_speed()
        rep.add("PASS" if v < 2e-6 else "FAIL", f"no spurious flow {mA} mA", f"peak speed {v:.2e} m/s (start value 1e-6)")
    resh = run("orbit_h_5mA", *overrides("bottom", 5, 0), 1.3, ctx)
    if resh.ok and base5 is not None and resh.sand() is not None:
        e = pct(resh.sand(), base5)
        rep.add("PASS" if abs(e) <= 0.5 else "FAIL", "horizontal vs vertical file (g = 0)",
                f"{resh.sand():.1f} s vs {base5:.1f} s ({e:+.2f}%)")


def t_steady(ctx, rep):
    L = 0.002
    Jstar = 2 * Z * F * D_EFF * C0 / ((1 - TP) * L)
    # below J*: steady linear profile, closed cell conserves salt
    J = 0.5 * Jstar
    exp_c = C0 - (1 - TP) * J * L / (2 * Z * F * D_EFF)
    res = run("steady_half_Jstar", VERT, [f"I={J * AREA}", "g_scale=0", f"L={L}"], 1.3, ctx)
    if res.ok:
        c_end = res.col("c_cathode_avg")[-1]
        e = abs(c_end - exp_c) / C0 * 100
        gone = res.sand() is not None
        rep.add("PASS" if (e <= 0.5 and not gone) else "FAIL", "steady state below J*",
                f"J = 0.5 J* = {J:.1f} A/m2 (J* = {Jstar:.1f}); cathode {c_end:.1f} vs expected "
                f"{exp_c:.1f} mol/m3 ({e:.2f}% of c0); Sand's time {'OCCURRED' if gone else 'never'}")
    else:
        rep.add("FAIL", "steady state below J*", "run failed")
    # above J*: Sand's time exists and is close to the infinite-gap formula
    J2 = 2 * Jstar
    tf = math.pi * D_EFF * (Z * C0 * F / (2 * J2 * (1 - TP))) ** 2
    res2 = run("steady_double_Jstar", VERT, [f"I={J2 * AREA}", "g_scale=0", f"L={L}"], 1.3, ctx)
    if res2.ok and res2.sand() is not None:
        e = pct(res2.sand(), tf)
        rep.add("PASS" if abs(e) <= 10 else "FAIL", "above J*",
                f"J = 2 J*: Sand's time {res2.sand():.2f} s vs formula {tf:.2f} s ({e:+.1f}%, finite-gap effect allowed)")
    else:
        rep.add("FAIL", "above J*", "no Sand's time or run failed")


def t_converge(ctx, rep):
    mA = 5
    tf = tau_formula(mA)
    cases = [("mesh 20x20", ["nx=20", "ny=20"]), ("mesh 40x40", []), ("mesh 80x80", ["nx=80", "ny=80"]),
             ("dt tau/500", ["nsteps_per_tau=500"]), ("dt tau/1000", []), ("dt tau/2000", ["nsteps_per_tau=2000"])]
    errs = {}
    for name, extra in cases:
        key = name.replace(" ", "_").replace("/", "")
        label = "orbit_v_5mA" if not extra else f"conv_{key}"
        infile, ov = overrides("vertical", mA, 0)
        res = run(label, infile, ov + extra, 1.3, ctx)
        ts = res.sand() if res.ok else None
        errs[name] = None if ts is None else pct(ts, tf)
        rep.add("INFO", name, "failed" if ts is None else f"Sand's time {ts:.1f} s ({errs[name]:+.2f}% vs formula)")
    mesh = [errs["mesh 20x20"], errs["mesh 40x40"], errs["mesh 80x80"]]
    dtv = [errs["dt tau/500"], errs["dt tau/1000"], errs["dt tau/2000"]]
    for name, v in (("mesh convergence", mesh), ("time-step convergence", dtv)):
        if None in v:
            rep.add("FAIL", name, "a run failed")
        else:
            ok = abs(v[2]) <= 1.0 and abs(v[2] - v[1]) <= 0.5
            rep.add("PASS" if ok else "FAIL", name,
                    "errors " + ", ".join(f"{x:+.2f}%" for x in v)
                    + " (PASS if the finest is within 1% of the formula and the two finest agree within 0.5%)")


def t_stable(ctx, rep):
    res = run("stable_5mA_1g", *overrides("top", 5, 1), 1.3, ctx)
    tf = tau_formula(5)
    if not res.ok:
        rep.add("FAIL", "stable stratification at 1 g", "run failed")
        return
    ts = res.sand()
    if ts is None:
        rep.add("FAIL", "stable stratification at 1 g",
                f"cathode never reached zero by {res.t_end():.0f} s (convection present?)")
    else:
        e = pct(ts, tf)
        rep.add("PASS" if abs(e) <= 3 else "FAIL", "stable stratification at 1 g",
                f"Sand's time {ts:.1f} s vs diffusion {tf:.1f} s ({e:+.2f}%); peak speed {res.peak_speed():.1e} m/s")


def t_gcrit(ctx, rep):
    """Sweep gravity around the poster's critical gravity. The poster's g_crit scales as J^4,
    so the g list for current I is the 5 mA list times (I/5)^4."""
    base = [5e-4, 1e-3, 2e-3, 4e-3, 1e-2]
    names = {"vertical": "vertical", "bottom": "cathode at bottom"}
    for mA in ctx.gcrit_currents:
        tf = tau_formula(mA)
        for orient in ctx.orient:
            name = f"{names[orient]}, {mA} mA"
            found = []
            for g0 in base:
                g = g0 * (mA / 5.0) ** 4
                label = f"gcrit_{orient}_{g:g}" if mA == 5 else f"gcrit_{orient}_{mA}mA_{g:g}"
                res = run(label, *overrides(orient, mA, g), 1.5, ctx)
                if not res.ok:
                    rep.add("INFO", f"{name}, g = {g:g}", "run failed")
                    continue
                ts = res.sand()
                found.append((g, ts))
                rep.add("INFO", f"{name}, g = {g:g}",
                        (f"Sand's time {ts:.1f} s ({pct(ts, tf):+.1f}% vs {tf:.1f} s)" if ts is not None
                         else f"no Sand's time by {res.t_end():.0f} s (1.5 tau)") + f"; peak speed {res.peak_speed():.1e} m/s")
            if not found:
                continue
            # definition 1: Sand's time delayed by more than 10%, or absent
            ok10 = [g for g, ts in found if ts is not None and abs(pct(ts, tf)) <= 10]
            bad10 = [g for g, ts in found if not (ts is not None and abs(pct(ts, tf)) <= 10)]
            # definition 2: Sand's time absent altogether within 1.5 tau
            present = [g for g, ts in found if ts is not None]
            absent = [g for g, ts in found if ts is None]
            for tag, lo, hi in (("delayed by >10% or erased", ok10, bad10), ("erased (none by 1.5 tau)", present, absent)):
                if lo and hi and max(lo) < min(hi):
                    rep.add("INFO", f"critical gravity, {name}, {tag}", f"between {max(lo):g} g and {min(hi):g} g")
                else:
                    rep.add("INFO", f"critical gravity, {name}, {tag}", "not bracketed by this g range")
    rep.add("INFO", "poster reference", "critical gravity ~0.002 g at 5 mA, scaling as J^4 (0.002-1.3 g overall)")


def t_seed(ctx, rep):
    tf = tau_formula(5)
    g = 5e-3
    for pert in (0.001, 0.01, 0.05):
        res = run(f"seed_{pert:g}", *overrides("bottom", 5, g, pert=pert), 1.5, ctx)
        if not res.ok:
            rep.add("INFO", f"seed amplitude {pert:g}", "run failed")
            continue
        ts = res.sand()
        rep.add("INFO", f"seed amplitude {pert:g} (g = {g:g})",
                f"Sand's time {ts:.1f} s ({pct(ts, tf):+.1f}%)" if ts is not None
                else f"no Sand's time by {res.t_end():.0f} s")


TESTS = {"orbit": t_orbit, "steady": t_steady, "converge": t_converge,
         "stable": t_stable, "gcrit": t_gcrit, "seed": t_seed}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tests", nargs="+", default=["orbit"], choices=list(TESTS) + ["all"])
    ap.add_argument("--currents", type=int, nargs="+", default=[5, 10, 20], help="mA for the orbit test")
    ap.add_argument("--exe", default=None)
    ap.add_argument("--mpi", type=int, default=1)
    ap.add_argument("--extra", nargs="*", default=[],
                    help="extra overrides for every run, e.g. --extra nx=80 (tests that set the same "
                         "parameter themselves take precedence)")
    ap.add_argument("--gcrit-currents", type=int, nargs="+", default=[5], help="mA for the gcrit test")
    ap.add_argument("--orient", nargs="+", default=["vertical", "bottom"], choices=["vertical", "bottom"],
                    help="orientations for the gcrit test")
    ap.add_argument("--tag", default="",
                    help="suffix for the output file names, e.g. _upwind, so runs with different "
                         "settings do not overwrite each other")
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ctx = ap.parse_args()
    ctx.exe = find_exe(ctx.exe)
    ctx.gcrit_currents, ctx.orient = ctx.__dict__["gcrit_currents"], ctx.__dict__["orient"]
    names = list(TESTS) if "all" in ctx.tests else ctx.tests
    rep = Report()
    rep.quiet = ctx.dry_run
    for n in names:
        print(f"\n== {n} ==")
        TESTS[n](ctx, rep)
    if ctx.dry_run:
        return 0
    print("\n" + "=" * 90)
    print("SUMMARY")
    print("=" * 90)
    for status, name, detail in rep.lines:
        print(f"[{status}] {name}: {detail}")
    npass = sum(s == "PASS" for s, _, _ in rep.lines)
    nfail = sum(s == "FAIL" for s, _, _ in rep.lines)
    print(f"\n{npass} passed, {nfail} failed, {len(rep.lines) - npass - nfail} informational")
    results_name = os.path.join(RESULTS_DIR, f"verify_2d_results{ctx.tag}.csv")
    with open(results_name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["status", "test", "detail"])
        w.writerows(rep.lines)
    print(f"saved {results_name}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
