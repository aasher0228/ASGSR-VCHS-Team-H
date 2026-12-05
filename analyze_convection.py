#!/usr/bin/env python3
"""Summarise a cell_2d_*_out.csv run: did Sand's time occur, and when did convection
take over from pure diffusion?

Usage:
    python analyze_convection.py cell_2d_horizontal_out.csv
    python analyze_convection.py cell_2d_vertical_out.csv --tau 3570.12 --tol 0.02

Reported:
  * time the cathode-average concentration first reaches zero (Sand's time), if it does
  * time it first departs from the diffusion-only curve by more than tol * c0
    (the onset of convective mixing at the cathode)
  * minimum cathode concentration reached, and the cathode concentration at the end
  * peak flow speeds
Columns used: time, c_cathode_avg, c_cathode_analytic, c_first_row_min or
c_first_column_min, vel_x_*, vel_y_*, total_c.
"""
import argparse
import csv

from sand_analytic import find_result


def interp_cross(t, v, level, rising):
    for i in range(1, len(v)):
        a, b = v[i - 1], v[i]
        if (rising and a < level <= b) or (not rising and a > level >= b):
            return t[i - 1] + (level - a) * (t[i] - t[i - 1]) / (b - a)
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv")
    p.add_argument("--tau", type=float, default=3570.12, help="diffusion-only Sand's time [s]")
    p.add_argument("--c0", type=float, default=500.0, help="bulk concentration [mol/m^3]")
    p.add_argument("--tol", type=float, default=0.02,
                   help="departure from diffusion, as a fraction of c0")
    a = p.parse_args()

    with open(find_result(a.csv), newline="") as f:
        rows = list(csv.DictReader(f))
    col = lambda name: [float(r[name]) for r in rows]
    t = col("time")
    c = col("c_cathode_avg")
    ca = col("c_cathode_analytic")
    first = "c_first_row_min" if "c_first_row_min" in rows[0] else "c_first_column_min"
    cmin_local = col(first)
    n_t = len(t)

    print(f"Run: {a.csv}  ({n_t} rows, t = 0 to {t[-1]:.6g} s = {t[-1] / a.tau:.3f} tau)")
    print(f"Mass check: total_c from {col('total_c')[0]:.6g} to {col('total_c')[-1]:.6g}")

    # Sand's time: the cathode-average concentration reaches zero
    t_sand = interp_cross(t, c, 0.0, rising=False)
    if t_sand is None:
        print(f"\nSand's time: NOT reached (cathode average never hit zero; "
              f"minimum {min(c):.4g} mol/m^3 at t = {t[c.index(min(c))]:.4g} s)")
    else:
        print(f"\nSand's time: t = {t_sand:.6g} s  ({(t_sand - a.tau) / a.tau:+.2%} vs. diffusion-only tau)")

    # Departure from the diffusion-only curve: |c - c_analytic| > tol * c0
    dev = [abs(x - y) for x, y in zip(c, ca)]
    thr = a.tol * a.c0
    t_dev = None
    for i in range(n_t):
        if dev[i] > thr:
            t_dev = t[i]
            break
    print(f"\nConvective departure from diffusion (|c_cathode - analytic| > {a.tol:g} c0 = {thr:g}):")
    if t_dev is None:
        print("  none: the run follows pure diffusion")
    else:
        print(f"  onset at t = {t_dev:.6g} s  ({t_dev / a.tau:.3f} tau)")

    print("\nCathode concentration:")
    print(f"  at the end of the run        : {c[-1]:.4g} mol/m^3")
    print(f"  lowest cell-centre value next to the cathode ({first}) over the run: "
          f"{min(cmin_local):.4g} mol/m^3")

    print("\nPeak flow speeds over the run [m/s]:")
    for name in ("vel_x_max", "vel_x_min", "vel_y_max", "vel_y_min"):
        if name in rows[0]:
            vals = col(name)
            print(f"  {name:10s}: {max(vals, key=abs):+.3e}")
    print("\n(initial value 1e-6 m/s is the starting guess, not flow)")


if __name__ == "__main__":
    main()
