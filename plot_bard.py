#!/usr/bin/env python3
"""Poster-style figure comparing the MOOSE simulations with Bard (1961) Table I.

    python plot_bard.py                                   # uses results/bard_results.csv
    python plot_bard.py --series "drho 0.079=results/bard_results_drho079.csv"   # add another run set
    python plot_bard.py --out results/bard_poster.png

Reads the CSV(s) written by validate_bard.py (no MOOSE runs needed). Needs validate_bard.py in the
same folder (for Bard's table and the fitted diffusivity) and matplotlib.

Panels
  A  Bard's Fig. 5 style: i0*tau^0.5/C0 against the transition time, with fitted curves.
  B  Delay of the transition (tau / Sand's time) against the current, with fitted curves.
     A triangle means "no transition within the simulated window"; triangles are offset slightly so
     that overlapping orientations stay visible.
  C  Convection threshold: Bard's measured value, the bracket from the simulations, and the old
     model's 240-300 uA/cm^2 from the poster.
Fitted curves: delay - 1 = A exp(-(i - i1)/w), a least-squares line through ln(delay - 1) against i,
using the points whose delay exceeds 1.5% and with i below 400 uA/cm^2 (short-time effects that Bard
discusses are not modelled). With fewer than three such points the points are joined by straight lines.
"""
import argparse
import csv
import math

import os

from validate_bard import BARD, BARD_THRESHOLD, CONST, NAMES, sand_time

RESULTS_DIR = "results"

COL = {"stable": "tab:blue", "down": "tab:red", "vertical": "tab:green"}
OFFSET = {"stable": 0.0, "down": -5.0, "vertical": 5.0}      # horizontal jitter for 'none' markers [uA/cm^2]
LABEL = {"stable": "stable (diffusion up)", "down": "facing up (diffusion down)", "vertical": "vertical"}


def linfit(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx
    return slope, my - slope * mx


def fit_delay(points):
    """points: [(i, R)]. Return a function R(i), its valid range, or None."""
    use = [(i, r) for i, r in points if r - 1 > 0.015 and i < 400]
    if len(use) < 2:
        return None
    use.sort()
    slope, icpt = linfit([i for i, _ in use], [math.log(r - 1) for _, r in use])
    lo, hi = use[0][0], use[-1][0]
    return (lambda i: 1 + math.exp(icpt + slope * i)), (lo, hi), len(use)


def read_sim(path):
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            i = float(r["i0_uA_cm2"])
            tau = float(r["sim_tau_s"]) if r["sim_tau_s"] else None
            out.setdefault(r["orientation"], []).append((i, tau))
    return {k: sorted(v) for k, v in out.items()}


def bracket(rows):
    has = [i for i, t in rows if t is not None]
    none = [i for i, t in rows if t is None]
    if not has or not none:
        return None
    lo = max([i for i in none if i < min(has)], default=None)
    return (lo, min(has)) if lo is not None else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--series", nargs="*", default=[], help='extra run sets as "label=file.csv"')
    ap.add_argument("--csv", default=os.path.join(RESULTS_DIR, "bard_results.csv"))
    ap.add_argument("--out", default=os.path.join(RESULTS_DIR, "bard_poster.png"))
    ap.add_argument("--tmax", type=float, default=300.0)
    ap.add_argument("--tfmax", type=float, default=3.0)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sets = [("MOOSE", a.csv, "s", "-")]
    for k, item in enumerate(a.series):
        lab, path = item.split("=", 1)
        sets.append((lab, path, ["D", "^", "v"][k % 3], ["--", ":", "-."][k % 3]))

    def cap(i):   # ratio reached when the run ended with no transition
        return max(1.3, min(a.tfmax, a.tmax / sand_time(i)))

    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1.15, 1.15, 0.9]})

    # ---- Bard's data and fitted curves
    for o in ("stable", "down", "vertical"):
        pts = [(i, (k / CONST) ** 2) for i, tau, k in BARD[o]]
        axA.plot([t for _, t, _ in BARD[o]], [k for _, _, k in BARD[o]], "o", color=COL[o], ms=6,
                 label=f"Bard: {LABEL[o]}")
        axB.plot([i for i, _ in pts], [r for _, r in pts], "o", color=COL[o], ms=6)
        fit = fit_delay(pts) if o != "stable" else None
        if fit:
            f, (lo, hi), _ = fit
            xs = [lo + (hi - lo) * j / 100 for j in range(101)]
            axB.plot(xs, [f(x) for x in xs], ":", color=COL[o], lw=1.6)
            axA.plot([sand_time(x) * f(x) for x in xs], [CONST * math.sqrt(f(x)) for x in xs], ":", color=COL[o], lw=1.6)

    # ---- simulations
    brackets = {}
    for lab, path, mk, ls in sets:
        sim = read_sim(path)
        for o in ("stable", "down", "vertical"):
            rows = sim.get(o, [])
            ok = [(i, t) for i, t in rows if t is not None]
            gone = [i for i, t in rows if t is None]
            ratio = [(i, t / sand_time(i)) for i, t in ok]
            lbl = f"{lab}: {LABEL[o]}"
            axA.plot([t for _, t in ok], [i * math.sqrt(t) / 5.0 for i, t in ok], mk, mfc="none", mec=COL[o],
                     ms=9, mew=1.6, label=lbl)
            axB.plot([i for i, _ in ratio], [r for _, r in ratio], mk, mfc="none", mec=COL[o], ms=9, mew=1.6)
            if gone:
                axB.plot([i + OFFSET[o] for i in gone], [cap(i) for i in gone], "^", color=COL[o], ms=9,
                         mec="k", mew=0.6)
            fit = fit_delay(ratio) if o != "stable" else None
            if fit:
                f, (lo, hi), n = fit
                xs = [lo + (hi - lo) * j / 100 for j in range(101)]
                axB.plot(xs, [f(x) for x in xs], ls, color=COL[o], lw=2)
                axA.plot([sand_time(x) * f(x) for x in xs], [CONST * math.sqrt(f(x)) for x in xs], ls,
                         color=COL[o], lw=2)
            elif len(ratio) >= 2:
                axB.plot([i for i, _ in ratio], [r for _, r in ratio], ls, color=COL[o], lw=1.2)
                axA.plot([t for _, t in ok], [i * math.sqrt(t) / 5.0 for i, t in ok], ls, color=COL[o], lw=1.2)
            if o != "stable":
                brackets[(lab, o)] = bracket(rows)

    axA.axhline(CONST, color="k", ls="--", lw=1, label="Sand's law (no convection)")
    axA.set_xscale("log"); axA.set_ylim(380, 650)
    axA.set_xlabel("transition time (s)")
    axA.set_ylabel(r"$i_0\,\tau^{1/2}/C^0$  ($\mu$A s$^{1/2}$ cm$^{-2}$ mM$^{-1}$)")
    axA.set_title("A. Transition-time constant (Bard Fig. 5)", fontsize=11)
    axA.legend(fontsize=7, loc="upper left"); axA.grid(True, alpha=0.3)

    axB.axhline(1, color="k", ls="--", lw=1)
    axB.set_yscale("log"); axB.set_ylim(0.97, 3.6); axB.set_xlim(120, 480)   # Bard's short-time points (>480) are off-scale
    axB.set_xlabel(r"current density ($\mu$A/cm$^2$)")
    axB.set_ylabel("transition time / Sand's time")
    axB.set_title("B. Convective delay (triangle: no transition)", fontsize=11)
    axB.grid(True, which="both", alpha=0.3)
    axB.set_yticks([1, 1.5, 2, 3]); axB.set_yticklabels(["1", "1.5", "2", "3"])

    # ---- threshold summary
    rows_c = [("vertical", 1), ("down", 0)]
    for o, y in rows_c:
        axC.plot(BARD_THRESHOLD[o], y + 0.18, "o", color=COL[o], ms=9, label="Bard (measured)" if y == 1 else None)
        axC.barh(y, 300 - 240, left=240, height=0.14, color="0.75", edgecolor="0.4",
                 label="old model (poster)" if y == 1 else None)
        for k, (lab, _, mk, _) in enumerate(sets):
            br = brackets.get((lab, o))
            if br:
                axC.barh(y - 0.18 - 0.16 * k, br[1] - br[0], left=br[0], height=0.14, color=COL[o], alpha=0.6,
                         edgecolor="k", label=f"{lab} bracket" if y == 1 else None)
                axC.text(br[1] + 3, y - 0.18 - 0.16 * k, f"{br[0]:g}-{br[1]:g}", va="center", fontsize=8)
    axC.set_yticks([1, 0]); axC.set_yticklabels(["vertical", "facing up"])
    axC.set_ylim(-0.7, 1.5); axC.set_xlim(150, 340)
    axC.set_xlabel(r"lowest current density giving a transition ($\mu$A/cm$^2$)")
    axC.set_title("C. Convection threshold", fontsize=11)
    axC.legend(fontsize=7, loc="lower right"); axC.grid(True, axis="x", alpha=0.3)

    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print(f"saved {a.out}")
    for (lab, o), br in brackets.items():
        print(f"  {lab}, {NAMES[o]}: threshold bracket {br if br else 'not bracketed'} "
              f"(Bard {BARD_THRESHOLD[o]:g}, old model 240-300)")


if __name__ == "__main__":
    main()
