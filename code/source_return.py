"""Reconstruct the source oscillator and shoot a symmetric orbit of the finite ring.

Run from any directory. Writes the numerical tables in ../data. All quantities
are dimensionless. Integration uses the complete sum of 49 anchor forces.
"""
from fractions import Fraction as F
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
PARAM = json.loads((ROOT / "sources/source_parameters.json").read_text())
REF = PARAM["reference"]
RING = PARAM["anchor_ring"]
N = RING["anchor_count"]
K = F(REF["k"])
OMEGA = F(REF["omega"])
INITIAL = np.array([float(F(v)) for v in REF["initial_position"] + REF["initial_velocity"]])
T0 = 40 * math.pi
AXIS = 9 * math.pi / N
S = F(49, 20)
A, B = (F(v) for v in REF["amplitudes"])
FREQUENCY_SLOPE = F(720, 49)
SHIFT = K * (22 * A**2 + 71 * B**2) / (8 * S * FREQUENCY_SLOPE)


def exact_state(times, omega=float(OMEGA)):
    """Real initial x and imaginary initial complex velocity, either gyro sign."""
    s = np.sqrt(omega * omega + 4 * float(K))
    slow = (s - omega) / 2
    fast = (s + omega) / 2
    a0 = (fast * INITIAL[0] + INITIAL[3]) / s
    b0 = (slow * INITIAL[0] - INITIAL[3]) / s
    a = a0 * np.exp(1j * slow * times)
    b = b0 * np.exp(-1j * fast * times)
    return a, b, a + b, 1j * (slow * a - fast * b)


def anchors(radius):
    angles = np.arange(N) * (2 * np.pi / N)
    return radius * np.stack((np.cos(angles), np.sin(angles)), axis=1)


def force(position, points, strength):
    displacements = points - position
    distances = np.linalg.norm(displacements, axis=1)
    low, high = RING["strict_distance_window"]
    if distances.min() <= low or distances.max() >= high:
        raise ValueError("Trajectory left the common-active patch.")
    return strength * np.sum(displacements / distances[:, None], axis=0)


def radial_velocity_numerator(_time, state):
    return np.dot(state[:2], state[2:])


radial_velocity_numerator.terminal = True
radial_velocity_numerator.direction = -1


def evolve(radius, omega, final_time, *, stop_at_max=False, tol=3e-13,
           method="DOP853", initial=INITIAL):
    points = anchors(radius)
    strength = 2 * float(K) * radius / N

    def rhs(_time, state):
        vx, vy = state[2:]
        fx, fy = force(state[:2], points, strength)
        return [vx, vy, fx + omega * vy, fy - omega * vx]

    result = solve_ivp(rhs, [0, final_time], initial, method=method,
                       rtol=tol, atol=tol/20,
                       events=radial_velocity_numerator if stop_at_max else None)
    if not result.success:
        raise RuntimeError(result.message)
    return result


def axis_crossing(radius, omega, tol=3e-13, initial=INITIAL):
    segment = evolve(radius, omega, 2.0, stop_at_max=True, tol=tol, initial=initial)
    if len(segment.t_events[0]) != 1 or segment.t_events[0][0] <= 0:
        raise RuntimeError("Positive-time radial maximum missing.")
    time = segment.t_events[0][0]
    x, y, _, _ = segment.y_events[0][0]
    return math.atan2(y, x) - AXIS, float(time)


def calibration(radius, tol=3e-13, initial=INITIAL):
    def residual(omega):
        return axis_crossing(radius, omega, tol, initial)[0]

    omega = brentq(residual, 1.52, 1.58, xtol=1e-14, rtol=1e-15)
    error, half_period = axis_crossing(radius, omega, tol, initial)
    return omega, 2*N*half_period, error


def check_return(radius, omega, end_time, tol=3e-13, method="DOP853", initial=INITIAL):
    run = evolve(radius, omega, end_time, tol=tol, method=method, initial=initial)
    final = run.y[:, -1]
    dist = np.linalg.norm(final - initial)
    return {"omega": omega, "end_time": end_time, "rtol": tol,
            "method": method, "end_state": final.tolist(), "return_error": float(dist)}


def write_csv(path, rows):
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    omega0 = float(OMEGA)
    radius = RING["reference_radius"]
    assert S**2 == OMEGA**2 + 4*K
    q, p = (F(i) for i in REF["signed_frequencies"])
    assert q == (S-OMEGA)/2 and p == -(S+OMEGA)/2
    assert A+B == F(17, 10) and q*A + p*B == F(11, 10)
    # At t=0 position is a radial minimum. The first maximum is transverse.
    assert A * B < 0
    t = np.linspace(0.0, T0, 1201)
    a, b, z, v = exact_state(t)
    z_shift = exact_state(t + T0/N)[2]
    h = .5*(np.abs(v)**2 + float(K)*np.abs(z)**2)
    phase = (a/abs(a))**40 * (b/abs(b))**9
    baseline = {
        "amplitudes": [str(A), str(B)], "signed_frequencies": [str(q), str(p)],
        "period": T0, "envelope": [float(abs(A)-abs(B)), float(abs(A)+abs(B))],
        "straight_propagation_full_state_return": float(np.hypot(abs(z[-1]-z[0]), abs(v[-1]-v[0]))),
        "spatial_symmetry_max_error": float(max(abs(z_shift - np.exp(2j*AXIS)*z))),
        "orientation_unit_phase_max_error": float(max(abs(phase - phase[0]))),
        "energy_range": float(np.ptp(h))}
    outer = baseline["envelope"][1]
    f_outer = force([outer, 0], anchors(radius), 2*float(K)*radius/N)
    d_force = np.linalg.norm(f_outer + float(K)*np.array([outer, 0]))/(float(K)*outer)
    assert abs(d_force - RING["source_outer_force_relative_error"]) < 1e-12

    radii = [10, 12.5, 16, 20, 25, 32, 40, 50, 80, 120, 160]
    scanned = []
    for r in radii:
        w, t_fit, angle = calibration(r)
        scanned.append({"radius": r, "omega_tuned": w, "half_segment_time": t_fit/(2*N),
                        "period_tuned": t_fit, "axis_error_rad": angle,
                        "scaled_shift": r*r*(w-omega0), "first_order_shift": float(SHIFT)/r**2,
                        "closure_error": check_return(r, w, t_fit)["return_error"]})
    write_csv(data / "source_radius_scan.csv", scanned)

    rtols = [1e-9, 1e-11, 3e-13]
    refinements = []
    for tol in rtols:
        w, period, _ = calibration(radius, tol)
        refinements.append(check_return(radius, w, period, tol))
    w, period, _ = calibration(radius)
    t_shift_only = axis_crossing(radius, omega0)[1] * 2*N
    controls = {
        "original": check_return(radius, omega0, T0),
        "period_only": check_return(radius, omega0, t_shift_only),
        "gyro_only": check_return(radius, w, T0),
        "both": refinements[-1],
        "both_RK45": check_return(radius, w, period, 3e-12, "RK45"),
        "half_launch_same_tuning": check_return(radius, w, period, initial=INITIAL/2)}
    assert abs(controls["original"]["return_error"] - RING["source_full_state_return_error"]) < 2e-9
    assert controls["both_RK45"]["return_error"] < 2e-9
    assert controls["both"]["return_error"] < 2e-10
    assert abs(scanned[-1]["scaled_shift"] - float(SHIFT)) < 1e-5
    slope_step = 1e-5
    bracket = [{"omega": w+offset, "angular_error_rad": axis_crossing(radius, w+offset)[0]}
               for offset in [-slope_step, slope_step]]
    angle_scan = []
    for om in np.linspace(1.5498, 1.55135, 36):
        angle_scan.append({"omega": om, "angular_error_rad": axis_crossing(radius, om)[0]})
    write_csv(data / "source_axis_scan.csv", angle_scan)
    w_half, period_half, _ = calibration(radius, initial=INITIAL/2)
    summary = {
        "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "scipy": scipy.__version__},
        "baseline": baseline, "reference_radius": radius,
        "outer_relative_force_error": float(d_force),
        "first_order_coefficient_exact": str(SHIFT), "first_order_coefficient": float(SHIFT),
        "turning_axis_angle_rad": AXIS, "tuned_omega": w, "tuned_period": period,
        "root_bracket": bracket, "angle_derivative_numerical": (bracket[1]["angular_error_rad"]-
                                                               bracket[0]["angular_error_rad"])/(2*slope_step),
        "reference_angle_derivative": -2*math.pi*float(K/S**3),
        "refinements": refinements, "controls": controls,
        "half_launch_calibrated": check_return(radius, w_half, period_half, initial=INITIAL/2)}
    (data / "source_results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Finite-ring orbit at R={radius}: omega={w:.13f}, period={period:.12f}")
    for label, result in controls.items():
        print(f"{label:26s} {result['return_error']:.5e}")


if __name__ == "__main__":
    main()
