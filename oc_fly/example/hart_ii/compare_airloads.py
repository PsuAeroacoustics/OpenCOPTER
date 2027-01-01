#!/usr/bin/env python3
"""Compare predicted HART-II blade airloads, M^2 c_n at 87% radius, with the measurements.

Usage:
	compare_airloads.py LABEL=RUN_DIR [LABEL=RUN_DIR ...] [--cases BL MN MV] [--out DIR] [--data DIR]

Each RUN_DIR is searched recursively for <case>/results.mat, as oc_fly writes
it when the parameter file asks for results: {spanwise_time_series: [0.87]}.
The measured data are DLR's CnM2_<case>_ca.tec files (2048 samples over one
revolution, starting at psi = 0), which are not in the repository: see
hart_data.py for installing them, and --data for where they are read from.

The signals are split into harmonic bands with an FFT on each signal's own
uniform azimuth grid. That filter has no phase lag, unlike a causal
Butterworth high-pass, so azimuth offsets between prediction and measurement
are real.
- low band: 1-9/rev, the trim and vibratory loads;
- high band: 10-50/rev, where the blade-vortex interactions are. The upper
  limit keeps the bandwidth the same for a 1 deg azimuth step and for the
  measurements.

For each band the script reports the RMS of the measured signal, the RMS
error and the correlation coefficient. For the high band it also reports, on
the advancing (0-120 deg) and retreating (240-360 deg) sides, the peak-to-peak
amplitudes and the azimuth lag that maximises the correlation (positive: the
prediction is late).

Azimuth: oc_fly records the recorded blade's own azimuth
(span_element_blade_azimuth, OpenCOPTER's convention). The aerodynamic azimuth
(0 deg downstream, 90 deg advancing) is psi = 180 deg + sign(Omega) psi_blade,
because the tangential velocity is r - sign(Omega) mu sin(psi_blade); the 3/rev
HHC input in simulate_aircraft.py uses the same relation. Older results
without the blade azimuth fall back to span_element_azimuth, which matches
for blade 2 when recording starts at a rotor azimuth of zero.

The prediction is the lift per unit span normal to the local flow, while the
measurement is the force normal to the chord; the difference is of order
alpha^2, below 1% here.
"""

import argparse
import csv
import glob
import os
import sys

import numpy as np
import scipy.io as sio

import hart_data

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.realpath(__file__))

LOW_BAND = (1, 9)
HIGH_BAND = (10, 50)
WINDOWS = {"advancing": (0.0, 120.0), "retreating": (240.0, 360.0)}
MAX_LAG_DEG = 20.0
GRID = 2048

TITLES = {"BL": "Baseline", "MN": "Minimum noise", "MV": "Minimum vibration"}


def read_measured(case, data=None):
	path = hart_data.data_path(f"CnM2_{case}_ca.tec", data)
	values = np.loadtxt(path, skiprows=3)
	psi = np.arange(values.size)*360.0/values.size
	return psi, values


def find_results(run_dir, case):
	matches = sorted(glob.glob(os.path.join(run_dir, "**", case, "results.mat"), recursive=True))
	return matches[0] if matches else None


def read_predicted(path):
	data = sio.loadmat(path)
	loading = np.asarray(data["span_element_loading"])[0, 0, :]
	omega = float(np.asarray(data["omegas"]).ravel()[0])
	if "span_element_blade_azimuth" in data:
		psi_blade = np.asarray(data["span_element_blade_azimuth"])[0, :]
		psi = 180.0 + np.sign(omega)*psi_blade
		source = "blade azimuth"
	else:
		psi = np.asarray(data["span_element_azimuth"])[0, :]
		source = "iteration azimuth (older results)"
	psi = np.mod(psi, 360.0)
	order = np.argsort(psi)
	return psi[order], loading[order], source


def resample(psi, values, n=GRID):
	"""Periodic linear interpolation onto a uniform grid starting at psi = 0."""
	grid = np.arange(n)*360.0/n
	return grid, np.interp(grid, psi, values, period=360.0)


def band(values, harmonics):
	"""Zero-phase band selection of a periodic signal sampled uniformly over one revolution."""
	spectrum = np.fft.rfft(values)
	n = np.arange(spectrum.size)
	spectrum[(n < harmonics[0]) | (n > harmonics[1])] = 0.0
	return np.fft.irfft(spectrum, values.size)


def lag_degrees(measured, predicted, mask):
	"""Lag (deg) of the prediction that maximises its correlation with the measurement in the window."""
	step = 360.0/measured.size
	max_shift = int(round(MAX_LAG_DEG/step))
	best_shift, best_corr = 0, -np.inf
	for shift in range(-max_shift, max_shift + 1):
		corr = np.corrcoef(measured[mask], np.roll(predicted, -shift)[mask])[0, 1]
		if corr > best_corr:
			best_shift, best_corr = shift, corr
	return best_shift*step, best_corr


def compare(case, runs, data=None):
	psi, measured = read_measured(case, data)
	grid, measured = resample(psi, measured)
	bands_measured = {"low": band(measured, LOW_BAND), "high": band(measured, HIGH_BAND)}

	rows = []
	predictions = {}
	for label, run_dir in runs:
		path = find_results(run_dir, case)
		if path is None:
			print(f"{case}: no results for {label} under {run_dir}", file=sys.stderr)
			continue
		p_psi, p_values, source = read_predicted(path)
		# Band the prediction on its own grid before interpolating to the measured one.
		p_grid, p_uniform = resample(p_psi, p_values, n=p_psi.size)
		predicted = np.interp(grid, p_grid, p_uniform, period=360.0)
		low = np.interp(grid, p_grid, band(p_uniform, LOW_BAND), period=360.0)
		high = np.interp(grid, p_grid, band(p_uniform, HIGH_BAND), period=360.0)
		predictions[label] = {"full": predicted, "low": low, "high": high}

		row = {
			"case": case, "run": label, "azimuth": source,
			"mean_meas": measured.mean(), "mean_pred": predicted.mean(),
			"low_rms_meas": np.sqrt(np.mean(bands_measured["low"]**2)),
			"low_rms_err": np.sqrt(np.mean((low - bands_measured["low"])**2)),
			"low_corr": np.corrcoef(low, bands_measured["low"])[0, 1],
			"high_rms_meas": np.sqrt(np.mean(bands_measured["high"]**2)),
			"high_rms_pred": np.sqrt(np.mean(high**2)),
			"high_corr": np.corrcoef(high, bands_measured["high"])[0, 1],
		}
		for side, (start, end) in WINDOWS.items():
			mask = (grid >= start) & (grid < end)
			row[f"{side}_p2p_meas"] = np.ptp(bands_measured["high"][mask])
			row[f"{side}_p2p_pred"] = np.ptp(high[mask])
			row[f"{side}_lag_deg"], row[f"{side}_corr_at_lag"] = lag_degrees(bands_measured["high"], high, mask)
		rows.append(row)

	return grid, measured, bands_measured, predictions, rows


def plot(case, grid, measured, bands_measured, predictions, out_dir):
	fig, axes = plt.subplots(2, 2, figsize=(12, 7.5))
	measured_style = dict(color="black", linewidth=0.8, label="Measured")
	panels = [
		(axes[0, 0], "full", measured, (0, 360), "All harmonics"),
		(axes[0, 1], "low", bands_measured["low"], (0, 360), f"{LOW_BAND[0]}-{LOW_BAND[1]}/rev"),
		(axes[1, 0], "high", bands_measured["high"], WINDOWS["advancing"], f"{HIGH_BAND[0]}-{HIGH_BAND[1]}/rev, advancing side"),
		(axes[1, 1], "high", bands_measured["high"], WINDOWS["retreating"], f"{HIGH_BAND[0]}-{HIGH_BAND[1]}/rev, retreating side"),
	]
	for ax, key, reference, xlim, title in panels:
		ax.plot(grid, reference, **measured_style)
		for label, signals in predictions.items():
			ax.plot(grid, signals[key], linewidth=1.0, label=label)
		ax.set_xlim(*xlim)
		ax.set_title(title, fontsize=10)
		ax.set_xlabel(r"$\psi$ (deg)")
		ax.set_ylabel(r"$M^2 c_n$")
		ax.grid(alpha=0.3)
	axes[0, 0].set_xticks(np.arange(0, 361, 45))
	axes[0, 1].set_xticks(np.arange(0, 361, 45))
	axes[0, 0].legend(fontsize=8, frameon=False)
	fig.suptitle(f"HART-II {TITLES.get(case, case)}: $M^2 c_n$ at 87% radius")
	fig.tight_layout()
	path = os.path.join(out_dir, f"hart_ii_airloads_{case}.png")
	fig.savefig(path, dpi=200)
	plt.close(fig)
	return path


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument("runs", nargs="+", help="LABEL=RUN_DIR")
	parser.add_argument("--cases", nargs="+", default=["BL", "MN", "MV"])
	parser.add_argument("--out", default=".")
	parser.add_argument("--data", help="directory of the HART-II measurements (default: $HART2_DATA, else data/ next to this script)")
	args = parser.parse_args()

	runs = []
	for spec in args.runs:
		label, _, run_dir = spec.partition("=")
		if not run_dir:
			parser.error(f"expected LABEL=RUN_DIR, got {spec}")
		runs.append((label, run_dir))
	os.makedirs(args.out, exist_ok=True)

	all_rows = []
	for case in args.cases:
		grid, measured, bands_measured, predictions, rows = compare(case, runs, args.data)
		if predictions:
			print(f"wrote {plot(case, grid, measured, bands_measured, predictions, args.out)}")
		all_rows.extend(rows)

	if not all_rows:
		sys.exit("no results found")

	csv_path = os.path.join(args.out, "hart_ii_airloads_metrics.csv")
	with open(csv_path, "w", newline="") as f:
		writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
		writer.writeheader()
		writer.writerows(all_rows)
	print(f"wrote {csv_path}\n")

	print(f"| case | run | mean meas/pred | {LOW_BAND[0]}-{LOW_BAND[1]}/rev RMS err (meas RMS) | corr "
		f"| {HIGH_BAND[0]}-{HIGH_BAND[1]}/rev RMS pred/meas | corr | adv p2p pred/meas | adv lag | ret p2p pred/meas | ret lag |")
	print("|---|---|---|---|---|---|---|---|---|---|---|")
	for r in all_rows:
		print(f"| {r['case']} | {r['run']} | {r['mean_meas']:.4f}/{r['mean_pred']:.4f} "
			f"| {r['low_rms_err']:.4f} ({r['low_rms_meas']:.4f}) | {r['low_corr']:.2f} "
			f"| {r['high_rms_pred']/r['high_rms_meas']:.2f} | {r['high_corr']:.2f} "
			f"| {r['advancing_p2p_pred']/r['advancing_p2p_meas']:.2f} | {r['advancing_lag_deg']:+.1f}° "
			f"| {r['retreating_p2p_pred']/r['retreating_p2p_meas']:.2f} | {r['retreating_lag_deg']:+.1f}° |")


if __name__ == "__main__":
	main()
