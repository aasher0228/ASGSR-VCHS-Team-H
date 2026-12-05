#!/usr/bin/env python3
"""Analytic Sand's time and comparison with the MOOSE 1D benchmark.

    tau = pi * D * (z * c0 * F / (2 * J * t_minus))**2

Usage examples:
    python sand_analytic.py
    python sand_analytic.py --I 0.04 --L 0.005
    python sand_analytic.py --csv cell_1d_out.csv      (looked up in results/ if not found here)

Defaults match cell_1d.i; keep the two in sync (or override both the same way).
Uses only the standard library.
"""
import argparse
import csv
import math
import os

RESULTS_DIR = "results"


def find_result(path):
    """Use `path` as given, or look for it inside the results folder."""
    if os.path.exists(path):
        return path
    return os.path.join(RESULTS_DIR, path)

F_CONST = 96485.33  # Faraday constant [C/mol]


def current_density(I, H, W):
    """Current density [A/m^2] from total current [A] and electrode size [m]."""
    return I / (H * W)


def sand_time(c0, J, D, t_plus, z=2, F=F_CONST):
    """Sand's time [s] for a binary electrolyte at constant current density J."""
    t_minus = 1.0 - t_plus
    return math.pi * D * (z * c0 * F / (2.0 * J * t_minus)) ** 2


def cathode_concentration(t, c0, J, D, t_plus, z=2, F=F_CONST):
    """Semi-infinite analytic c(x=0, t) [mol/m^3]."""
    t_minus = 1.0 - t_plus
    return c0 - 2.0 * t_minus * J / (z * F) * math.sqrt(t / (math.pi * D))


def first_zero_crossing(times, values):
    """Linearly interpolated time at which values first reach <= 0."""
    for i in range(1, len(values)):
        if values[i] <= 0.0 < values[i - 1]:
            t0, t1 = times[i - 1], times[i]
            v0, v1 = values[i - 1], values[i]
            return t0 + (0.0 - v0) * (t1 - t0) / (v1 - v0)
    return None


def read_column(path, name):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return [float(r["time"]) for r in rows], [float(r[name]) for r in rows]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--c0", type=float, default=500.0, help="bulk conc. [mol/m^3]")
    p.add_argument("--D", type=float, default=5e-10, help="diffusivity [m^2/s]")
    p.add_argument("--t_plus", type=float, default=0.36, help="cation transference number")
    p.add_argument("--z", type=int, default=2, help="cation charge number")
    p.add_argument("--L", type=float, default=0.01, help="electrode gap [m]")
    p.add_argument("--I", type=float, default=0.02, help="total current [A]")
    p.add_argument("--Hc", type=float, default=0.02, help="cathode height [m]")
    p.add_argument("--Wc", type=float, default=0.02, help="cathode width [m]")
    p.add_argument("--J", type=float, default=None,
                   help="current density [A/m^2]; overrides I/(Hc*Wc) if given")
    p.add_argument("--csv", default=None,
                   help="MOOSE CSV output to compare against (needs time, c_cathode)")
    p.add_argument("--column", default="c_cathode", help="CSV column for cathode conc.")
    a = p.parse_args()

    J = a.J if a.J is not None else current_density(a.I, a.Hc, a.Wc)
    tau = sand_time(a.c0, J, a.D, a.t_plus, a.z)
    delta = math.sqrt(math.pi * a.D * tau)  # diffusion-layer thickness at tau
    t_diff = a.L ** 2 / a.D

    print(f"Current density J        : {J:.4g} A/m^2")
    print(f"Sand's time tau          : {tau:.6g} s  ({tau / 60:.2f} min)")
    print(f"Diffusion length at tau  : {delta:.3g} m  ({delta / a.L:.1%} of gap L)")
    print(f"Gap diffusion time L^2/D : {t_diff:.3g} s  (tau/(L^2/D) = {tau / t_diff:.3f})")
    if tau > 0.1 * t_diff:
        print("WARNING: tau is not << L^2/D; the semi-infinite formula is "
              "unreliable for this gap.")

    if a.csv:
        times, c_cath = read_column(find_result(a.csv), a.column)
        t_sim = first_zero_crossing(times, c_cath)
        if t_sim is None:
            print(f"\nSimulated {a.column} never reached zero "
                  f"(last t = {times[-1]:.4g} s). Run to a longer end_time.")
        else:
            err = (t_sim - tau) / tau
            print(f"\nSimulated Sand's time    : {t_sim:.6g} s")
            print(f"Relative error vs. analytic: {err:+.3%}")


if __name__ == "__main__":
    main()
