"""Independently check Zhang et al. RF data, energy currents, and held-out free rollouts.

Usage from the repository root:
  python research/unified/qa/independent_transfer.py data.xlsx research/unified/transfer

Source data DOI 10.6084/m9.figshare.28714484.v1, file 53372669, CC BY 4.0.
The workbook is downloaded separately. Requires Python 3.11+, NumPy and SciPy.
"""
import argparse
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

SHA256 = "a0bee883c8883904b8a7f88375d27239aec4fcecf424dc4dafce8d9ffea118fa"
TAG = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
COLUMN = re.compile(r"[A-Z]+")
DRIVES = (5, 20)
CARRIER_HZ = 122727.0


def worksheet(book, index, columns, start, count=None):
    """Read numeric values by OOXML row/column addressing using an XML parser."""
    data = []
    with book.open(f"xl/worksheets/sheet{index}.xml") as handle:
        for _, row in ET.iterparse(handle, events=("end",)):
            if row.tag != TAG + "row":
                continue
            number = int(row.attrib["r"])
            if number >= start:
                values = {}
                for cell in row.iter(TAG + "c"):
                    col = COLUMN.match(cell.attrib["r"]).group()
                    if col in columns:
                        value = cell.findtext(TAG + "v")
                        if value is not None:
                            values[col] = float(value)
                if values:
                    if number != start + len(data):
                        raise ValueError(f"Row gap in worksheet {index} at {number}")
                    data.append([values[col] for col in columns])
            row.clear()
            if count and len(data) == count:
                break
    if count and len(data) != count:
        raise ValueError(f"Incomplete input in worksheet {index}")
    return np.asarray(data)


def spectral_calibration(spectrum):
    """Variable projection. At each trial line shape, project out both backgrounds and peak heights."""
    freq = (spectrum[:, 0] - 122.7) * 1000
    power = spectrum[:, [1, 2]] ** 2
    n = len(freq) // 40 * 40
    f = freq[:n].reshape(-1, 40).mean(axis=1)
    y = power[:n].reshape(-1, 40, 2).mean(axis=1)

    def project(par):
        centers = par[:2]
        widths = par[2:]
        shape = 1 / (1 + ((f[:, None] - centers) / widths) ** 2)
        design = np.column_stack((np.ones_like(f), f - f.mean(), shape))
        beta = np.linalg.lstsq(design, y, rcond=None)[0]
        return beta, design @ beta - y

    fit = least_squares(lambda p: project(p)[1].ravel(), [21.5, 31.0, 1.5, 1.5],
                        bounds=([18, 27, 0.1, 0.1], [25, 34, 5, 5]),
                        gtol=1e-13, ftol=1e-13, xtol=1e-13)
    if not fit.success:
        raise RuntimeError(fit.message)
    peaks = project(fit.x)[0][2:]
    if np.any(peaks <= 0):
        raise ValueError("A spectral peak has a nonpositive height")
    gain = np.prod(peaks[:, 0] / peaks[:, 1]) ** 0.25
    return float(fit.x[1] - fit.x[0]), float(gain)


def bath_rate(table):
    t, v = table.T
    baseline = np.median(v[t < 0.025])
    select = (v / baseline >= 0.05) & (v / baseline <= 0.40)
    X = np.column_stack((t[select], np.ones(np.sum(select))))
    slope = np.linalg.lstsq(X, np.log(v[select]), rcond=None)[0][0]
    return -slope / (2 * np.pi)


def phasors(samples):
    """Fit real cos/sin and intercept by least squares, one solve per channel and millisecond."""
    blocks = samples.reshape(400, 1000, 4)
    z = np.empty((400, 2), complex)
    for i, block in enumerate(blocks):
        for ch in (0, 1):
            theta = 2 * np.pi * CARRIER_HZ * block[:, 2 * ch]
            design = np.column_stack((np.cos(theta), np.sin(theta), np.ones(len(theta))))
            a, b, _ = np.linalg.lstsq(design, block[:, 2 * ch + 1], rcond=None)[0]
            z[i, ch] = a - 1j * b
    return blocks[:, :, 0].mean(axis=1), z


def integral(times, values):
    # Values are sampled over the first axis, with optional channel dimensions.
    return np.diff(times) @ ((values[:-1] + values[1:]) / 2)


def budgets(record, gamma, coupling):
    times, z = record
    u = abs(z) ** 2
    scale = np.sum(u[(times >= 0.005) & (times < 0.025)], axis=1).mean()
    rows = []
    for i in range(45, 215, 10):
        end = i + 10
        sel = slice(i, end + 1)
        ti = times[sel]
        energy = u[end] - u[i] + 2 * gamma * integral(ti, u[sel])
        prod = z[sel, 1] * np.conj(z[sel, 0])
        lin = 2 * coupling * integral(ti, prod.imag)
        quartic = -integral(ti, 2 * prod.real * prod.imag)
        rows.append([*energy, lin, quartic])
    return scale, np.asarray(rows)


def relative_error(x, y):
    return float(np.linalg.norm(x - y) / np.linalg.norm(y))


def free_rollout(train, test, gamma, coupling, cubic):
    """Fit real coefficients via real parts of the complex normal equations; integrate via DOP853."""
    t, z = train
    coeff = []
    for m in (0, 1):
        design, target = [], []
        for j in range(45, 215, 5):
            end = j + 5
            sel = slice(j, end + 1)
            ti, q = t[sel], z[sel, m]
            row = [1j * integral(ti, q)]
            if cubic:
                row.append(1j * integral(ti, q * abs(q) ** 2))
            design.append(row)
            target.append(z[end, m] - z[j, m] + gamma[m] * integral(ti, q)
                          + 1j * coupling * integral(ti, z[sel, 1 - m]))
        X, y = np.asarray(design), np.asarray(target)
        coeff.append(np.linalg.solve((X.conj().T @ X).real, (X.conj().T @ y).real))
    coeff = np.asarray(coeff)
    times, obs = test
    t, target = times[45:216], obs[45:216]

    def rhs(_, q):
        freq = coeff[:, 0].copy()
        if cubic:
            freq += coeff[:, 1] * abs(q) ** 2
        return (-gamma + 1j * freq) * q - 1j * coupling * q[::-1]

    result = solve_ivp(rhs, (t[0], t[-1]), target[0], method="DOP853",
                       rtol=3e-13, atol=3e-15, t_eval=t)
    if not result.success:
        raise RuntimeError(result.message)
    pred = result.y.T
    return {"amplitude_nrmse": relative_error(abs(pred), abs(target)),
            "complex_waveform_nrmse": relative_error(pred, target)}


def read_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def verify(workbook, published):
    with workbook.open("rb") as input_file:
        digest = hashlib.file_digest(input_file, "sha256").hexdigest()
    if digest != SHA256:
        raise ValueError("Workbook SHA-256 mismatch")
    with ZipFile(workbook) as book:
        crc_failure = book.testzip()
        if crc_failure is not None:
            raise ValueError(f"Failed CRC for {crc_failure}")
        members = len(book.infolist())
        adc = worksheet(book, 8, ("B", "C", "E", "F", "I", "J", "L", "M"), 4, 400000)
        spec = worksheet(book, 1, ("A", "B", "F"), 3, 9768)
        deep = [worksheet(book, sheet, ("A", "B"), 3, 8001) for sheet in (12, 13)]

    split, gain = spectral_calibration(spec)
    bath = np.array([bath_rate(data) for data in deep])
    expected = json.loads((published / "results.json").read_text())
    reference = expected["thermal_calibration"]
    np.testing.assert_allclose([split, gain], [reference["split"], reference["gain"]], rtol=3e-6)
    np.testing.assert_allclose(bath, expected["deep_asymmetry_bath_amplitude_decay_hz"], atol=1e-12, rtol=0)
    out = {"source_sha256": digest, "crc_verified_members": members, "paired_samples": 800000,
           "independent_split_hz": split, "independent_gain": gain,
           "independent_bath_hz": bath.tolist(),
           "calibration_convention": "Check alternative spectral fit, then freeze published calibration to compare estimators."}

    gamma = 2 * np.pi * np.asarray(expected["deep_asymmetry_bath_amplitude_decay_hz"])
    coupling = np.pi * reference["split"]
    ref_phasors = read_csv(published / "phasors.csv")
    records = []
    phase_error = 0.0
    time_error = 0.0
    for j, drive in enumerate(DRIVES):
        a = adc[:, j * 4:j * 4 + 4]
        np.testing.assert_allclose(np.diff(a[:, [0, 2]], axis=0), 1e-6, atol=1e-9, rtol=0)
        times, z = phasors(a)
        f = ref_phasors[ref_phasors["drive_mV"] == drive]
        ref_z = np.column_stack([f[f"V{i}_inphase"] + 1j * f[f"V{i}_quadrature"] for i in (1, 2)])
        phase_error = float(max(phase_error, np.max(abs(z - ref_z))))
        time_error = float(max(time_error, np.max(abs(times - f["t_s"]))))
        z[:, 1] *= reference["gain"]
        records.append((times, z))
    assert phase_error < 3e-15 and time_error < 1e-15
    out.update(complex_phasors=1600, max_phasor_error_V=phase_error, max_block_time_error_s=time_error)

    pairs = [budgets(record, gamma, coupling) for record in records]
    low = pairs[0][1]
    coef = np.linalg.lstsq(low[:, 3:4], (low[:, 0] - low[:, 1]) / 2, rcond=None)[0][0]
    ref_bins = read_csv(published / "windows.csv")
    drives = {}
    for drive, (scale, a) in zip(DRIVES, pairs):
        differential = (a[:, 0] - a[:, 1]) / 2
        lin, quartic = a[:, 2], coef * a[:, 3]
        scores = {"linear_differential_nrmse": relative_error(lin, differential),
                  "quartic_signed_fit_differential_nrmse": relative_error(quartic, differential),
                  "both_signs_agree": int(np.sum((lin * a[:, 0] > 0) & (lin * a[:, 1] < 0))),
                  "cumulative_total_defect": float(np.sum(a[:, 0] + a[:, 1]) / scale)}
        table = np.column_stack((a[:, :3], quartic)) / scale
        f = ref_bins[ref_bins["drive_mV"] == drive]
        target = np.column_stack([f[k] for k in ("B1_over_initial", "B2_over_initial",
                                                  "linear_over_initial", "quartic_signed_over_initial")])
        difference = float(np.max(abs(table - target)))
        assert difference < 3e-13
        published_scores = expected["outcomes"][DRIVES.index(drive)]
        for key, val in scores.items():
            np.testing.assert_allclose(val, published_scores[key], atol=3e-12, rtol=0)
        drives[str(drive)] = dict(**scores, max_normalized_window_difference=difference)
    out["current_windows"] = 34
    out["drive_mV"] = drives
    rollout = json.loads((published / "rollout.json").read_text())
    out["free_20mV_rollout"] = {}
    for name, cubic in (("linear", False), ("onsite_duffing", True)):
        scores = free_rollout(*records, gamma, coupling, cubic)
        target = rollout[name]["drives_mV"]["20"]
        diff = max(abs(v - target[k]) for k, v in scores.items())
        assert diff < 2e-9
        out["free_20mV_rollout"][name] = dict(**scores, max_difference_from_release=diff)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("published", type=Path, help="Directory of released transfer CSVs and JSONs.")
    parser.add_argument("--output", type=Path, help="Optional local path for the JSON audit.")
    args = parser.parse_args()
    report = json.dumps(verify(args.workbook, args.published), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    print(report, end="")
