"""Exact quartic threshold, independent Floquet integration, and physical figure readout."""
import argparse
import csv
import hashlib
import json
import math
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pdfplumber
from scipy.integrate import solve_ivp
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
URL = "https://hal.science/hal-02586115v1/file/InternalResonance11_R1.pdf"
SHA = "be7364996fd4899ef3634a8698b4a18687ce5cc6ea481d4027cb49a95d8c4da7"
F1, F2 = 104.66, 109.26  # Table 2, vanishing-amplitude backbone intercepts (Hz)
KAPPA = 2 * ((F2 / F1) ** 2 - 1)  # g A_peak^2 / omega_1^2 at quadrature onset


def frequency(kappa):
    modulus_parameter = kappa / (2 * (1 + kappa))
    return F1 * math.pi * math.sqrt(1 + kappa) / (2 * ellipk(modulus_parameter))


def floquet(kappa):
    """Integrate the pump orbit and two transverse solutions without Jacobi functions."""
    def rhs(t, state):
        x, vx, y1, v1, y2, v2 = state
        transverse = (F2 / F1) ** 2 + kappa * x * x
        return [vx, -x * (1 + kappa * x * x), v1, -transverse * y1,
                v2, -transverse * y2]

    def opposite_turn(t, state):
        return state[1]

    opposite_turn.direction = 1
    opposite_turn.terminal = True
    result = solve_ivp(rhs, (0, 4), (1, 0, 1, 0, 0, 1),
                       events=opposite_turn, method="DOP853", rtol=2e-12, atol=2e-14)
    assert result.success and len(result.t_events[0]) == 1
    t_half = float(result.t_events[0][0])
    x, _, y1, v1, y2, v2 = result.y_events[0][0]
    assert abs(x + 1) < 1e-9 and abs(y1 * v2 - v1 * y2 - 1) < 1e-9
    return {"gA2_over_omega1_sq": kappa, "frequency_Hz": math.pi * F1 / t_half,
            "trace": float(y1 + v2), "det": float(y1 * v2 - v1 * y2),
            "odd_solution_after_half_period": float(y2)}


def extract_bins(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA, "Different PDF revision"
    with pdfplumber.open(path) as doc:
        page = doc.pages[14]  # Fig. 10 in the paginated author manuscript
        raw = {}
        for curve in page.curves:
            pts = np.asarray(curve["pts"])
            if len(pts) < 4000:
                continue
            color = tuple(curve["stroking_color"])
            if color not in [(0., 0., 0.), (0.748047, 0., 0.748047)]:
                continue
            phase_panel = curve["x0"] > 320
            mode = 1 if color == (0., 0., 0.) else 2
            # Coordinates are PDF points from the upper left. Use tick marks
            # at 100/105 Hz, 0/0.2 mm, and 0/0.2 multiples of pi.
            if phase_panel:
                freq = 100 + (pts[:, 0] - 336.2328) / (33.448 / 5)
                value = (210.9239 - pts[:, 1]) * .2 / 15.6488
            else:
                freq = 100 + (pts[:, 0] - 94.589) / (33.448 / 5)
                value = (273.530 - pts[:, 1]) * .2 / 17.606
            raw[phase_panel, mode] = freq, value
    assert len(raw) == 4
    centers = np.round(np.arange(106., 117.001, .1), 1)
    datasets = []
    for key in [(False, 1), (False, 2), (True, 1), (True, 2)]:
        freq, value = raw[key]
        datasets.append([np.median(value[np.abs(freq - center) < .05]) for center in centers])
    a, b, pa, pb = np.asarray(datasets)
    assert np.isfinite(datasets).all()
    return centers, a, b, pb - pa


def linear_intercept(freq, amp, lo, hi):
    sel = (freq >= lo) & (freq <= hi)
    slope, offset = np.polyfit(freq[sel], amp[sel] ** 2, 1)
    return float(-offset / slope), float(slope)


def run(path):
    fs, amp_a, amp_b, rel = extract_bins(path)
    exact = frequency(KAPPA)
    ratio = F1 / (3 * F2)
    perturbative = (F2 - ratio * F1) / (1 - ratio)
    fits = []
    for lo, hi in [(111.3, 112.5), (111.4, 113), (111.5, 113.5),
                   (111.5, 114), (112, 114.5), (112, 115), (113, 116)]:
        zero, slope = linear_intercept(fs, amp_b, lo, hi)
        fits.append({"range_Hz": [lo, hi], "intercept_Hz": zero, "slope_mm2_per_Hz": slope})
    flows = [floquet(KAPPA * factor) for factor in (.9, 1, 1.1)]
    assert flows[0]["trace"] > -2 and abs(flows[1]["trace"] + 2) < 1e-9 and flows[2]["trace"] < -2
    assert abs(flows[1]["frequency_Hz"] - exact) < 1e-8
    assert abs(flows[1]["odd_solution_after_half_period"]) < 1e-9
    intercept = fits[3]["intercept_Hz"]
    residual = exact - intercept
    selected = (fs >= 112) & (fs <= 115)
    stats = {"paper_doi": "10.1007/s11012-020-01132-2", "figure_path": URL,
             "figure_sha256": SHA, "figure": "10a,b", "linear_frequencies_Hz": [F1,F2],
             "analytical_ratio_C2_over_Gamma1": 1, "first_order_threshold_Hz": perturbative,
             "exact_conservative_threshold_Hz": exact, "elliptic_parameter_m": KAPPA/(2*(1+KAPPA)),
             "Floquet_half_period_checks": flows, "posthoc_range_fits": fits,
             "central_window_residual_Hz": residual,
             "residual_over_linear_detuning": residual/(F2-F1),
             "median_relative_phase_over_pi_112_to_115_Hz": float(np.median(rel[selected])),
             "relative_phase_112_to_115_range_over_pi": [float(min(rel[selected])),float(max(rel[selected]))]}
    (HERE / "plate_results.json").write_text(json.dumps(stats, indent=2) + "\n")
    with (HERE / "plate_bins.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["frequency_Hz","median_A_mm","median_B_mm","relative_phase_over_pi"])
        writer.writerows(zip(fs, amp_a, amp_b, rel))
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), layout="constrained")
    ax, phase = axes
    first = (fs >= 108.5) & (fs <= 115)
    ax.plot(fs[first], amp_b[first]**2, ".", color="#1a655e", ms=4, label="plate readout")
    line = np.linspace(intercept,114)
    ax.plot(line, fits[3]["slope_mm2_per_Hz"]*(line-intercept), color="#174b96",
            lw=1.4, label="onset extrapolation")
    ax.plot(intercept, 0, "o", color="#174b96", ms=4)
    ax.axvline(exact, color="#b65624", ls="--", lw=1.3, label="ideal quartic prediction")
    ax.set(xlabel="frequency (Hz)", ylabel="mode B amplitude squared (mm²)")
    ax.legend(frameon=False,fontsize=8)
    phase.plot(fs[first], rel[first], ".", color="#1a655e", ms=4)
    phase.axhline(-.5, color="#174b96", lw=1.3, label="quadrature")
    phase.axvline(exact, color="#b65624",ls="--",lw=1.3)
    phase.set(xlabel="frequency (Hz)", ylabel="relative phase / π")
    phase.legend(frameon=False,fontsize=8, loc="lower right")
    for a in axes:
        a.grid(axis="y",alpha=.16)
        a.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE / "plate_onset.pdf", bbox_inches="tight",metadata={"CreationDate":None})
    plt.close(fig)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, help="local path for the source PDF")
    args = parser.parse_args()
    if not args.pdf.is_file():
        with urllib.request.urlopen(URL, timeout=45) as response:
            args.pdf.write_bytes(response.read())
    run(args.pdf)
