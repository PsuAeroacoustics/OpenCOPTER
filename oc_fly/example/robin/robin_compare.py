#!/usr/bin/env python3
"""Compare oc_fly's ROBIN fuselage pressures with the measurements.

Reads results.mat of each flight condition run with robin.json5 (it needs
results: {fuselage_pressure_history: true}, as robin_params.json5 has), takes the
strip of panels along the body's top centreline, averages their pressure over
the saved revolutions and prints it against the measured time-averaged pressure
of Mineck and Gorton, NASA/TM-2000-210286 (robin_top_centreline.csv), as
Cp_mod = (p - p_inf)/(rho V_tip^2), times 100 as in the report.

	python3 robin_compare.py RUN_DIR [--plot robin_top_centreline.png]

RUN_DIR is the directory oc_fly wrote, holding robin/mu0.151/results.mat and
robin/mu0.231/results.mat (either may be missing).
"""
import argparse
import csv
import glob
import math
import os

import numpy as np
import scipy.io

import robin_body

HERE = os.path.dirname(os.path.abspath(__file__))
TIP_SPEED = 209.44*0.8606	# m/s
CASES = {'mu0.151': 'cpmod100_mu0151_mean', 'mu0.231': 'cpmod100_mu0231_mean'}


def measured():
	with open(os.path.join(HERE, 'robin_top_centreline.csv')) as f:
		rows = list(csv.DictReader(line for line in f if not line.startswith('#')))
	return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def body_axes(points, pitch_deg = 3.0):
	"""Metres from the hub in the aircraft's axes back to the body's axes over l."""
	yaw, pitch = math.radians(robin_body.YAW_DEG), math.radians(pitch_deg)
	rz = np.array([[math.cos(yaw), -math.sin(yaw), 0], [math.sin(yaw), math.cos(yaw), 0], [0, 0, 1]])
	ry = np.array([[math.cos(pitch), 0, math.sin(pitch)], [0, 1, 0], [-math.sin(pitch), 0, math.cos(pitch)]])
	return points@ry@rz/robin_body.HALF_LENGTH + robin_body.HUB


def top_centreline(results):
	"""x/l and the mean Cp_mod x 100 along the top centreline of the panels."""
	cp = np.asarray(results['fuselage_c_p'], dtype = float)
	mean = cp.mean(axis = 0)
	speed = float(np.ravel(results['V_inf'])[0]) if 'V_inf' in results else None
	centre = body_axes(np.asarray(results['fuselage_panel_center'], dtype = float))
	normal = np.asarray(results['fuselage_panel_normal'], dtype = float)
	# The panels on either side of the top line: facing up, next to y = 0.
	top = (normal[:, 2] > 0.5) & (np.abs(centre[:, 1]) < 0.02)
	x, value = centre[top, 0], mean[top]
	order = np.argsort(x)
	x, value = x[order], value[order]
	# Pair the two panels of each station.
	stations = np.unique(np.round(x, 4))
	xs = np.array([x[np.isclose(np.round(x, 4), s)].mean() for s in stations])
	vs = np.array([value[np.isclose(np.round(x, 4), s)].mean() for s in stations])
	return xs, vs, speed


def main():
	ap = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
	ap.add_argument('run_dir')
	ap.add_argument('--plot')
	a = ap.parse_args()
	data = measured()
	curves = {}
	for case, column in CASES.items():
		found = glob.glob(os.path.join(a.run_dir, '**', case, 'results.mat'), recursive = True)
		if not found:
			continue
		results = scipy.io.loadmat(found[0])
		xs, cp, speed = top_centreline(results)
		if speed is None:
			speed = {'mu0.151': 27.23, 'mu0.231': 41.65}[case]
		mu = speed/TIP_SPEED
		model = 100.0*cp*mu**2/2.0
		curves[case] = (xs, model)
		at = np.interp(data['x_over_l'], xs, model)
		print(f'\n{case}: top centreline, Cp_mod x 100 (time average)')
		print(f'{"x/l":>7} {"measured":>9} {"oc_fly":>8}')
		for x, m, o in zip(data['x_over_l'], data[column], at):
			print(f'{x:7.3f} {m:9.3f} {o:8.3f}')
		error = at - data[column]
		print(f'{"rms":>7} {"":>9} {math.sqrt(np.mean(error**2)):8.3f}   (mean {np.mean(error):+.3f})')
		# x/l 1.001 is at the pylon's aft end, where it meets the body in a
		# concave corner: the attached, inviscid panel flow stagnates there,
		# while the real flow leaves the pylon and keeps a suction.
		away = np.abs(data['x_over_l'] - 1.001) > 0.01
		print(f'{"rms":>7} {"":>9} {math.sqrt(np.mean(error[away]**2)):8.3f}   without x/l 1.001, the pylon\'s aft junction')
	if a.plot and curves:
		import matplotlib
		matplotlib.use('Agg')
		import matplotlib.pyplot as plt
		fig, axes = plt.subplots(len(curves), 1, figsize = (7, 3.2*len(curves)), squeeze = False)
		for ax, (case, (xs, model)) in zip(axes[:, 0], curves.items()):
			ax.plot(xs, model, '-', label = 'oc_fly')
			ax.plot(data['x_over_l'], data[CASES[case]], 'o', label = 'measured (mean)')
			if case == 'mu0.151':
				ax.vlines(data['x_over_l'], data['cpmod100_mu0151_min'], data['cpmod100_mu0151_max'], color = '0.6', lw = 1, label = 'measured range over a revolution')
			ax.set_title(f'ROBIN top centreline, {case}')
			ax.set_xlabel('x/l')
			ax.set_ylabel(r'$C_{p,mod} \times 100$')
			ax.invert_yaxis()
			ax.grid(alpha = 0.3)
			ax.legend(fontsize = 8)
		fig.tight_layout()
		fig.savefig(a.plot, dpi = 120)


if __name__ == '__main__':
	main()
