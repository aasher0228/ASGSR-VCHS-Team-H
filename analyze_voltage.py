#!/usr/bin/env python3
"""Analyse cell voltage vs. time from cell_1d_voltage_out.csv and compare to Sand's time.

Usage:
    python analyze_voltage.py --csv cell_1d_voltage_out.csv
    python analyze_voltage.py --csv cell_1d_voltage_out.csv --I 0.04 --L 0.005

Defaults match cell_1d_voltage.i. Needs sand_analytic.py in the same folder.
Printed:
  1. V(0) vs. the analytic ohmic value J*L/kappa0, and V after the first step
  2. Time the cathode concentration reaches zero vs. tau
  3. V at fixed fractions of tau (shape of the curve)
  4. Onset time by voltage rise above V(0), for several thresholds
  5. Onset time by slope (dV/dt), for several thresholds
The voltage rises gradually and only steepens just before tau, so the onset
time depends on the criterion; the slope-based one is usually the better match
to how an onset is picked from experimental data.
"""
import argparse

from sand_analytic import current_density, find_result, first_zero_crossing, read_column, sand_time, F_CONST

R_CONST = 8.314462618  # gas constant [J/(mol K)]


def interp(times, values, t):
    """Linear interpolation of values at time t (None if outside the data)."""
    if t < times[0] or t > times[-1]:
        return None
    for i in range(1, len(times)):
        if times[i] >= t:
            t0, t1, v0, v1 = times[i - 1], times[i], values[i - 1], values[i]
            return v0 if t1 == t0 else v0 + (t - t0) * (v1 - v0) / (t1 - t0)
    return values[-1]


def first_crossing_up(times, values, level):
    for i in range(1, len(values)):
        if values[i] >= level > values[i - 1]:
            t0, t1, v0, v1 = times[i - 1], times[i], values[i - 1], values[i]
            return t0 + (level - v0) * (t1 - t0) / (v1 - v0)
    return None


def slope_crossing(times, values, rate, t_min=0.0):
    """Midpoint time of the first step after t_min whose dV/dt reaches `rate` [V/s].

    t_min skips the start-up transient, when dV/dt is large while the boundary
    layer forms.
    """
    for i in range(1, len(values)):
        dt = times[i] - times[i - 1]
        if times[i] >= t_min and dt > 0 and (values[i] - values[i - 1]) / dt >= rate:
            return 0.5 * (times[i] + times[i - 1])
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", required=True)
    p.add_argument("--c0", type=float, default=500.0)
    p.add_argument("--D", type=float, default=5e-10)
    p.add_argument("--t_plus", type=float, default=0.36)
    p.add_argument("--z", type=int, default=2)
    p.add_argument("--L", type=float, default=0.01)
    p.add_argument("--I", type=float, default=0.02)
    p.add_argument("--Hc", type=float, default=0.02)
    p.add_argument("--Wc", type=float, default=0.02)
    p.add_argument("--Temp", type=float, default=298.15, help="temperature [K]")
    p.add_argument("--thresholds", type=float, nargs="+", default=[0.01, 0.02, 0.05, 0.1],
                   help="voltage rises above V(0) to test [V]")
    p.add_argument("--slopes", type=float, nargs="+", default=[2.0, 3.0, 5.0],
                   help="dV/dt thresholds as multiples of the mean dV/dt between "
                        "0.25 tau and 0.5 tau")
    a = p.parse_args()

    J = current_density(a.I, a.Hc, a.Wc)
    tau = sand_time(a.c0, J, a.D, a.t_plus, a.z)
    t_minus = 1.0 - a.t_plus
    sigma0 = (a.z ** 2 * F_CONST ** 2 * a.D) / (2 * a.t_plus * t_minus * R_CONST * a.Temp)
    V0_expected = J * a.L / (sigma0 * a.c0)

    csv_path = find_result(a.csv)
    times, V = read_column(csv_path, "V_cell")
    _, c_cath = read_column(csv_path, "c_cathode")
    # If the t = 0 row was not initialised (V(0) far below the first solved step),
    # use the first solved step as the baseline and ignore row 0 in every test.
    start = 1 if V[0] < 0.5 * V[1] else 0
    times_b, V_b = times[start:], V[start:]
    V0 = V_b[0]

    print(f"Analytic Sand's time tau : {tau:.6g} s")
    if start:
        print(f"NOTE: V in the t = 0 row is {V[0]:.4g} V (not initialised); using the first "
              f"solved step (t = {times_b[0]:.4g} s, V = {V0:.4g} V) as the baseline.")

    print("\n1. Initial voltage")
    print(f"   V in the t = 0 row    : {V[0]:.6g} V")
    print(f"   analytic J*L/kappa0   : {V0_expected:.6g} V (kappa0 = {sigma0 * a.c0:.4g} S/m)")
    print(f"   V after first step    : {V[1]:.6g} V "
          f"({(V[1] - V0_expected) / V0_expected:+.2%} vs. analytic; expect ~1-2% above, "
          "since the cathode has already started to deplete)")

    t_c = first_zero_crossing(times, c_cath)
    print("\n2. Cathode concentration reaches zero")
    if t_c is None:
        print("   never reached zero in this run")
    else:
        print(f"   t = {t_c:.6g} s  ({(t_c - tau) / tau:+.3%} vs. tau)")

    print("\n3. Voltage at fractions of tau")
    for f in (0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0):
        v = interp(times, V, f * tau)
        if v is not None:
            print(f"   t = {f:.2f} tau : V = {v:.4g} V  (rise {v - V0:+.4g} V)")

    print(f"\n4. Onset by voltage rise above the baseline V = {V0:.4g} V")
    for thr in a.thresholds:
        t_v = first_crossing_up(times_b, V_b, V0 + thr)
        if t_v is None:
            print(f"   +{thr:g} V : not reached (max rise {max(V_b) - V0:.4g} V)")
        else:
            print(f"   +{thr:g} V : t = {t_v:.6g} s  ({t_v / tau:.3f} tau, {(t_v - tau) / tau:+.2%})")

    print("\n5. Onset by slope dV/dt")
    v25, v50 = interp(times, V, 0.25 * tau), interp(times, V, 0.5 * tau)
    if v25 is None or v50 is None:
        print("   run is too short to define the reference slope (needs t >= 0.5 tau)")
    else:
        ref = (v50 - v25) / (0.25 * tau)
        print(f"   reference slope (0.25-0.5 tau) : {ref:.4g} V/s")
        print("   (searching from 0.5 tau onward, to skip the start-up transient)")
        for mult in a.slopes:
            t_r = slope_crossing(times_b, V_b, mult * ref, t_min=0.5 * tau)
            if t_r is None:
                print(f"   dV/dt >= {mult:g} x ref ({mult * ref:.3g} V/s) : not reached")
            else:
                print(f"   dV/dt >= {mult:g} x ref ({mult * ref:.3g} V/s) : t = {t_r:.6g} s  "
                      f"({t_r / tau:.3f} tau, {(t_r - tau) / tau:+.2%})")

    print("\nNote: nothing after tau is physical, and the peak voltage depends on c_floor "
          "and the mesh near the cathode.")


if __name__ == "__main__":
    main()
