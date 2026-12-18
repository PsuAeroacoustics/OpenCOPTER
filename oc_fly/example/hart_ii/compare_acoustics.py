#!/usr/bin/env python3
"""Compare predicted HART-II BVI noise (BVISPL, 6-40 BPF) with the DNW microphone traverse.

Usage:
	compare_acoustics.py LABEL=RUN_DIR [LABEL=RUN_DIR ...] [--cases BL MN MV] [--out DIR] [--data DIR]

The measurements are DLR's <case>-contour-meas.tec files, which are not in the
repository: see hart_data.py for installing them.

Each RUN_DIR is searched recursively for <case>/acoustics/full_system, a
PSU-WOPWOP case run on the deck oc_fly writes (run wopwop3 on the run's
cases_*.nam, or oc_fly --acoustics). The observer file must be
hart_ii_observers.json5: a level plane ("frame": "wind") 2.215 m below the hub
with 17 x 13 observers on the measured microphone positions, band-passed to
6-40 BPF, so that WOPWOP's OASPL is the measured BVISPL.

Axes: the observers move with the aircraft frame, which is OpenCOPTER's:
x downstream (the freestream is +x), z up and the rotor turning
counterclockwise, so +y is the advancing side. That is the HART-II tunnel
frame of the measurements, so the two grids compare point for point. On the
BL case this mapping correlates at 0.88 with the measured BVISPL; any flipped
axis correlates below 0.3.

The levels are total-noise OASPL in dB; thickness noise is off in the deck,
as BVI is loading noise.
"""

import argparse
import csv
import glob
import os
import re
import sys

import numpy as np

import hart_data

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "dependencies", "wopwopd"))

TITLES = {"BL": "Baseline", "MN": "Minimum noise", "MV": "Minimum vibration"}
ROTOR_RADIUS = 2.0
TOTAL_NOISE = 2


def read_measured(case, data=None):
	"""Measured BVISPL keyed by (x, y) rounded to the cm: x downstream, y advancing side."""
	path = hart_data.data_path(f"{case.lower()}-contour-meas.tec", data)
	data = np.loadtxt(path, skiprows=3)
	return {(round(row[1], 2), round(row[0], 2)): row[3] for row in data}


def read_namelist_grid(case_nam):
	"""Nominal observer grid (xMin..xMax, yMin..yMax) from the &ObserverIn block."""
	text = open(case_nam).read()
	block = re.search(r"&ObserverIn(.*?)\n/", text, re.S).group(1)
	values = {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*([-+0-9.eE]+)", block)}
	x = np.linspace(values["xMin"], values["xMax"], int(values["nbx"]))
	y = np.linspace(values["yMin"], values["yMax"], int(values["nby"]))
	return x, y


def read_predicted(full_system):
	"""Predicted OASPL over (y, x), with the axis vectors."""
	from libwopwopd import parse_wopwop_results

	x, y = read_namelist_grid(os.path.join(full_system, "case.nam"))
	results = parse_wopwop_results(full_system, "case.nam")
	levels = np.array([oaspl.functions[TOTAL_NOISE].data[0] for oaspl in results.oaspl_db])
	if levels.size != x.size*y.size:
		raise ValueError(f"{full_system}: {levels.size} observers, expected {x.size}x{y.size}")
	# WOPWOP writes the plane x fastest.
	levels = levels.reshape(y.size, x.size)
	grid_x = np.array(results.oaspl_db_grid.obs_x)
	if not np.all(np.diff(grid_x[0]) > 0):
		raise ValueError(f"{full_system}: unexpected observer ordering")
	return x, y, levels


def find_full_system(run_dir, case):
	matches = sorted(glob.glob(os.path.join(run_dir, "**", case, "acoustics", "full_system", "OASPLdB.fn"), recursive=True))
	return os.path.dirname(matches[0]) if matches else None


def peak(x, y, levels, side):
	mask = (y > 0) if side == "advancing" else (y < 0)
	masked = np.where(mask[:, None], levels, -np.inf)
	iy, ix = np.unravel_index(np.argmax(masked), levels.shape)
	return levels[iy, ix], x[ix], y[iy]


def compare(case, runs, data=None):
	measured = read_measured(case, data)
	rows, maps = [], {}
	for label, run_dir in runs:
		full_system = find_full_system(run_dir, case)
		if full_system is None:
			print(f"{case}: no WOPWOP results for {label} under {run_dir}", file=sys.stderr)
			continue
		x, y, predicted = read_predicted(full_system)
		measured_grid = np.full(predicted.shape, np.nan)
		for iy, yy in enumerate(y):
			for ix, xx in enumerate(x):
				# The microphones sit within 2 cm of the uniform grid.
				key = min(measured, key=lambda k: (k[0] - xx)**2 + (k[1] - yy)**2)
				if (key[0] - xx)**2 + (key[1] - yy)**2 < 0.05**2:
					measured_grid[iy, ix] = measured[key]
		maps[label] = (x, y, predicted, measured_grid)
		valid = ~np.isnan(measured_grid)
		error = predicted[valid] - measured_grid[valid]
		row = {"case": case, "run": label, "mean_error_db": error.mean(), "rms_error_db": np.sqrt(np.mean(error**2))}
		for side in ("advancing", "retreating"):
			m_level, m_x, m_y = peak(x, y, np.where(valid, measured_grid, -np.inf), side)
			p_level, p_x, p_y = peak(x, y, predicted, side)
			row.update({
				f"{side}_meas_db": m_level, f"{side}_meas_x": m_x, f"{side}_meas_y": m_y,
				f"{side}_pred_db": p_level, f"{side}_pred_x": p_x, f"{side}_pred_y": p_y,
			})
		rows.append(row)
	return rows, maps


def plot(case, maps, out_dir):
	labels = list(maps)
	x, y, _, measured = maps[labels[0]]
	panels = [("Measured", measured)] + [(label, maps[label][2]) for label in labels]
	levels = np.arange(86, 122, 2)
	fig, axes = plt.subplots(1, len(panels), figsize=(3.6*len(panels), 3.9), sharey=True)
	phi = np.linspace(0, 2*np.pi, 200)
	for ax, (title, values) in zip(np.atleast_1d(axes), panels):
		contour = ax.contourf(x, y, np.ma.masked_invalid(values), levels=levels, cmap="turbo", extend="both")
		ax.plot(ROTOR_RADIUS*np.cos(phi), ROTOR_RADIUS*np.sin(phi), "k", linewidth=0.8)
		ax.set_title(f"{title}\nmax {np.nanmax(values):.1f} dB", fontsize=9)
		ax.set_xlabel("x (m), downstream positive")
		ax.set_aspect("equal")
	np.atleast_1d(axes)[0].set_ylabel("y (m), advancing side positive")
	fig.colorbar(contour, ax=axes, label="BVISPL 6-40 BPF (dB)", shrink=0.85)
	fig.suptitle(f"HART-II {TITLES.get(case, case)}: BVI noise 2.215 m below the hub (flow from left)")
	path = os.path.join(out_dir, f"hart_ii_bvispl_{case}.png")
	fig.savefig(path, dpi=200, bbox_inches="tight")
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
		rows, maps = compare(case, runs, args.data)
		if maps:
			print(f"wrote {plot(case, maps, args.out)}")
		all_rows.extend(rows)
	if not all_rows:
		sys.exit("no results found")

	csv_path = os.path.join(args.out, "hart_ii_bvispl_metrics.csv")
	with open(csv_path, "w", newline="") as f:
		writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
		writer.writeheader()
		writer.writerows(all_rows)
	print(f"wrote {csv_path}\n")

	print("| case | run | mean error | RMS error | advancing peak, meas / pred (x, y) | retreating peak, meas / pred (x, y) |")
	print("|---|---|---|---|---|---|")
	for r in all_rows:
		print(f"| {r['case']} | {r['run']} | {r['mean_error_db']:+.1f} dB | {r['rms_error_db']:.1f} dB "
			f"| {r['advancing_meas_db']:.1f} ({r['advancing_meas_x']:+.1f}, {r['advancing_meas_y']:+.1f}) / "
			f"{r['advancing_pred_db']:.1f} ({r['advancing_pred_x']:+.1f}, {r['advancing_pred_y']:+.1f}) "
			f"| {r['retreating_meas_db']:.1f} ({r['retreating_meas_x']:+.1f}, {r['retreating_meas_y']:+.1f}) / "
			f"{r['retreating_pred_db']:.1f} ({r['retreating_pred_x']:+.1f}, {r['retreating_pred_y']:+.1f}) |")


if __name__ == "__main__":
	main()
