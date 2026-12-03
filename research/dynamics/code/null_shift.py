"""Predict the finite-amplitude horizontal bond null from one calibration.

Uses the same nonlinear evolution and force-pulse measurement as interference.py.
All records are generated from the equations. No input data files are required.
"""

from pathlib import Path
import json

import numpy as np

from interference import A, CBASE, K1, LAM, N, NU, data_prediction, kappa2, simulate

ROOT = Path(__file__).resolve().parents[1]
K2 = np.array([3, -2])
CALIBRATION_EPSILON = 0.0075
TEST_EPSILONS = (0.02, 0.04, 0.05)
RTOL = 1e-9


def measure(radius, epsilon, rtol=RTOL):
    result, samples = simulate(K2, radius, epsilon, rtol=rtol)
    frequencies = np.asarray(result["pole_frequencies"])
    time = samples[:, 0]
    pulse = samples[:, 2]
    design = np.column_stack([np.ones_like(time), np.cos(time[:, None] * frequencies)])
    coefficients = np.linalg.lstsq(design, pulse, rcond=None)[0]
    assert abs(coefficients[0] - result["fitted_dc_edges"][0]) < 1e-10
    assert result["maximum_relative_energy_drift"] < 3e-7
    assert result["max_probe_stencil_identity_error"] < 1e-8
    return {
        "radius": float(radius),
        "epsilon": epsilon,
        "rtol": rtol,
        "quadratic_dc_x": result["predicted_dc_edges"][0],
        "fitted_dc_x": result["fitted_dc_edges"][0],
        "fitted_dc_y": result["fitted_dc_edges"][1],
        "pole_frequencies": frequencies.tolist(),
        "fit_coefficients_in_order_dc_slow_fast": coefficients.tolist(),
        "fit_rms_time_domain_residual": float(np.sqrt(np.mean((design @ coefficients - pulse) ** 2))),
        "maximum_relative_energy_drift": result["maximum_relative_energy_drift"],
        "maximum_absolute_probe_identity_error": result["max_probe_stencil_identity_error"],
        "time_and_horizontal_pulse_samples": np.column_stack([time, pulse]).tolist(),
    }


def plot_held_out(evidence, destination):
    """Display the prescribed radii separately from the measured fit residuals."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullLocator

    navy, teal, warm, grey = "#174c81", "#087b78", "#a7482b", "#bcc5c5"
    runs = evidence["held_out"]
    eps = np.array([run["epsilon"] for run in runs])
    shifts = np.array([run["predicted_radius_shift"] for run in runs])
    baseline = np.abs([run["unshifted_fitted_dc_x"] for run in runs])
    corrected = np.abs([run["corrected_fitted_dc_x"] for run in runs])
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.65), layout="constrained")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
        ax.grid(axis="y", color=grey, lw=.65, alpha=.55)
        ax.set_axisbelow(True)

    eps2_grid = np.linspace(0, 2.72, 100)  # display units of 10^-3
    left.plot(eps2_grid, evidence["predicted_radius_shift_per_epsilon_squared"] * eps2_grid,
              color=navy, lw=1.8)
    left.scatter(1000 * eps**2, 1000 * shifts, s=48, marker="D",
                 facecolor="white", edgecolor=navy, lw=1.5, zorder=3)
    for index, run in enumerate(runs):
        near_edge = index == len(runs) - 1
        offset = (-8, 6) if near_edge else (5, -17)
        left.annotate(f'R = {run["predicted_radius"]:.6f}',
                      (1000 * eps[index]**2, 1000 * shifts[index]),
                      xytext=offset, textcoords="offset points",
                      ha="right" if near_edge else "left", fontsize=8, color=navy)
    left.set(xlim=(0, 2.74), ylim=(0, 4.2), xticks=[0, .5, 1, 1.5, 2, 2.5],
             yticks=[0, 1, 2, 3, 4], xlabel=r'Squared wave amplitude  $\epsilon^2$  ($10^{-3}$)',
             ylabel=r'Predicted radius shift  $R-R_{\star}$  ($10^{-3}$)')
    left.set_title("A   Radius prescribed before each run", loc="left", fontsize=11, pad=10)

    right.set_yscale("log")
    right.vlines(eps, corrected, baseline, color=grey, lw=1.25)
    right.scatter(eps, baseline, s=42, marker="s", facecolor="white", edgecolor=warm,
                  lw=1.5, zorder=3, label=r"Fit at $R_{\star}$")
    right.scatter(eps, corrected, s=43, marker="o", color=teal, zorder=3,
                  label="Fit at predicted radius")
    for amplitude, raw, residual in zip(eps, baseline, corrected):
        right.annotate(f"{raw / residual:.0f}×", (amplitude, np.sqrt(raw * residual)),
                       xytext=(5, 0), textcoords="offset points", va="center",
                       color="#394b50", fontsize=8.5)
    right.set(xlim=(.016, .057), ylim=(4e-7, 8e-3), xticks=eps,
              yticks=[1e-6, 1e-5, 1e-4, 1e-3],
              xlabel=r'Held-out wave amplitude  $\epsilon$',
              ylabel=r'Absolute fitted horizontal DC fringe / $\epsilon^2$')
    right.yaxis.set_minor_locator(NullLocator())
    right.set_title("B   Residual measured after evolution", loc="left", fontsize=11, pad=10)
    right.legend(loc="lower right", frameon=False, fontsize=8.4, handletextpad=.35)
    destination.parent.mkdir(exist_ok=True)
    fig.savefig(destination, dpi=250, facecolor="white")
    plt.close(fig)


def main():
    kp2 = kappa2(K1)
    kq2 = kappa2(K1 - K2)
    direct = np.cos(A * K1[0])
    # These wave vectors have q_x = 0, so the horizontal bond midpoint factor is one.
    radius = np.sqrt(CBASE * direct * kq2 / (LAM * (2 * kp2 - direct * kq2)))
    stiffness = CBASE + LAM * radius**2
    slope = -4 * LAM**2 * CBASE * radius * kp2 / (kq2 * stiffness**2)
    assert abs(data_prediction(K2, radius)[4][0]) < 1e-12
    delta = 1e-6
    numeric_slope = (data_prediction(K2, radius + delta)[4][0]
                     - data_prediction(K2, radius - delta)[4][0]) / (2 * delta)
    assert abs(numeric_slope - slope) < 1e-8

    calibration = measure(radius, CALIBRATION_EPSILON)
    coefficient = calibration["fitted_dc_x"] / CALIBRATION_EPSILON**2
    shift_coefficient = -coefficient / slope
    held_out = []
    for epsilon in TEST_EPSILONS:
        prediction = radius + shift_coefficient * epsilon**2
        unshifted = measure(radius, epsilon)
        shifted = measure(prediction, epsilon)
        baseline = unshifted["fitted_dc_x"]
        residual = shifted["fitted_dc_x"]
        # The acceptance condition is a tenfold reduction in the absolute DC signal.
        assert abs(residual) < abs(baseline) / 10
        assert shifted["fitted_dc_y"] > 0.3
        held_out.append({
            "epsilon": epsilon,
            "predicted_radius": float(prediction),
            "predicted_radius_shift": float(prediction - radius),
            "unshifted_fitted_dc_x": baseline,
            "corrected_fitted_dc_x": residual,
            "absolute_suppression_factor": abs(baseline / residual),
            "unshifted_measurement": unshifted,
            "corrected_measurement": shifted,
        })
    # A 50-fold tighter integration checks the smallest post-correction residual.
    smallest = held_out[0]
    tighter = measure(smallest["predicted_radius"], smallest["epsilon"], rtol=2e-11)
    tolerance_difference = abs(tighter["fitted_dc_x"] - smallest["corrected_fitted_dc_x"])
    assert tolerance_difference < 0.01 * abs(smallest["corrected_fitted_dc_x"])
    evidence = {
        "observable": "Horizontal bond-fringe cosine coefficient divided by epsilon squared. DC is the constant from a constant-plus-two-cosines fit using 161 full nonlinear samples.",
        "design": "One calibration at the quadratic null. All corrected radii are predicted without using any held-out fits. Comparisons share lattice, port, tolerances and fit-window protocol.",
        "lattice_side": N, "lattice_spacing": A, "bare_stiffness": CBASE,
        "coupling": LAM, "nu": NU, "k1": K1.tolist(), "k2": K2.tolist(),
        "relative_solver_tolerance": RTOL, "absolute_solver_tolerance": RTOL * .02,
        "quadratic_null_radius": float(radius), "analytic_horizontal_slope": float(slope),
        "finite_difference_horizontal_slope": float(numeric_slope),
        "calibration_epsilon": CALIBRATION_EPSILON,
        "calibrated_normalized_dc_per_epsilon_squared": coefficient,
        "predicted_radius_shift_per_epsilon_squared": float(shift_coefficient),
        "calibration_measurement": calibration,
        "tighter_tolerance_repeat_of_smallest_residual": tighter,
        "absolute_dc_change_with_tighter_tolerance": tolerance_difference,
        "held_out": held_out,
    }
    output = ROOT / "data" / "null_shift.json"
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")
    plot_held_out(evidence, ROOT / "figures" / "null_shift.png")
    print("quadratic radius", radius, "slope", slope, "calibrated coefficient", coefficient)
    for run in held_out:
        print(*(run[key] for key in ("epsilon", "predicted_radius", "unshifted_fitted_dc_x",
                                     "corrected_fitted_dc_x", "absolute_suppression_factor")))


if __name__ == "__main__":
    main()
