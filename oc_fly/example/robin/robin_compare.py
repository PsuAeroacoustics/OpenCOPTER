#!/usr/bin/env python3
"""Compare oc_fly's ROBIN fuselage pressures with the measurements.

Reads results.mat of each flight condition of robin_params.json5 (the middle
thrust) and robin_thrust_params.json5 (the low and high thrusts), which need
results: {fuselage_pressure_history: true}, and compares them with Mineck and
Gorton, NASA/TM-2000-210286, as Cp_mod = (p - p_inf)/(rho V_tip^2), times 100:

- the mean pressure along the body's top centreline,
- the mean pressure around the rings of orifices at four stations,
- the change of those ring pressures from the low to the high thrust, which is
  the rotor's effect with the body's own flow taken out,
- the pulses of the passing blades (4 to 24 per revolution).

The measured pulses come later than the blades: the report gives lags of 35 deg
at the nose and 28 deg at the tail boom, and Smith et al. (35th European
Rotorcraft Forum, 2009) shift the data by 252 deg for a phase lag of the test.
So the pulses are compared after one shift common to all orifices of a condition,
fitted on the nose and the tail boom, where the pulses are clean, and printed.
With four blades it is known only to a multiple of 90 deg.

	python3 robin_compare.py RUN_DIR [RUN_DIR ...] [--orifices] [--plot robin.png] [--plot-pulses pulses.png]

Each RUN_DIR is searched for mu0.151/results.mat, mu0.151_low/results.mat and so
on; any may be missing. --orifices prints the pulses of each orifice.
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
SPEED = {'mu0.151': 27.23, 'mu0.231': 41.65}	# m/s
THRUSTS = {'low': '_low', 'mid': '', 'high': '_high'}	# -> suffix of the condition's name
STATIONS = (0.353, 1.170, 1.355, 1.540)	# x/l of the rings of steady orifices
BLADES = 4
HARMONICS = np.arange(BLADES, 25, BLADES)
PSI = np.arange(360.0)
# The unsteady orifices, by the part of the body they are on.
REGIONS = {
	'nose': ('D5', 'D6', 'D8', 'D9'),
	'pylon, front (x/l 0.47, 0.60)': ('D17', 'D18'),
	'pylon and body at x/l 0.895': ('D1', 'D3', 'D4', 'D19', 'D22', 'D23', 'D25', 'D13', 'D12', 'D10'),
	'pylon, aft end (x/l 1.00)': ('D26',),
	'tail boom': ('D14', 'D15', 'D16'),
}
CENTRELINE = ('D5', 'D6', 'D8', 'D9', 'D17', 'D18', 'D22', 'D26', 'D14', 'D15', 'D16')


def read_csv(name):
	with open(os.path.join(HERE, name)) as f:
		return list(csv.DictReader(line for line in f if not line.startswith('#')))


def measured_steady():
	"""Orifice positions over l, and the pressures of each condition ('mu0.151_low', ...)."""
	rows = read_csv('robin_steady_pressures.csv')
	points = np.array([[float(r[k]) for k in ('x_over_l', 'y_over_l', 'z_over_l')] for r in rows])
	return points, {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k.startswith('mu')}


def measured_unsteady():
	"""Orifice names, their positions over l, and each condition's pressures at PSI (orifice x azimuth)."""
	rows = read_csv('robin_unsteady_pressures.csv')
	names = [k for k in rows[0] if k not in ('condition', 'psi_deg')]
	table = np.array([[float(r[k]) for k in names] for r in rows])
	points, conditions = table[:3].T, np.array([r['condition'] for r in rows])
	psi = np.array([float(r['psi_deg']) if r['psi_deg'] else math.nan for r in rows])
	data = {}
	for c in dict.fromkeys(conditions[3:]):
		at = conditions == c
		data[c] = np.array([np.interp(PSI, psi[at], column, period = 360.0) for column in table[at].T])
	return names, points, data


def body_axes(points, pitch_deg = 3.0):
	"""Metres from the hub in the aircraft's axes back to the body's axes over l."""
	yaw, pitch = math.radians(robin_body.YAW_DEG), math.radians(pitch_deg)
	rz = np.array([[math.cos(yaw), -math.sin(yaw), 0], [math.sin(yaw), math.cos(yaw), 0], [0, 0, 1]])
	ry = np.array([[math.cos(pitch), 0, math.sin(pitch)], [0, 1, 0], [-math.sin(pitch), 0, math.cos(pitch)]])
	return points@ry@rz/robin_body.HALF_LENGTH + robin_body.HUB


class Prediction:
	"""Cp_mod x 100 on the panels of one run."""

	def __init__(self, filename, speed):
		results = scipy.io.loadmat(filename)
		self.filename = filename
		self.centre = body_axes(np.asarray(results['fuselage_panel_center'], dtype = float))
		self.normal = np.asarray(results['fuselage_panel_normal'], dtype = float)
		self.pressure = 50.0*(speed/TIP_SPEED)**2*np.asarray(results['fuselage_c_p'], dtype = float)
		self.azimuth = np.degrees(results['fuselage_rotor_azimuth'][:, 0]) if 'fuselage_rotor_azimuth' in results else None

	def at(self, points):
		"""Points x steps, from the four nearest panels weighted by the inverse square of the distance."""
		out = []
		for point in points:
			distance = np.linalg.norm(self.centre - point, axis = 1)
			near = np.argsort(distance)[:4]
			weight = 1.0/(distance[near] + 1e-3)**2
			out.append(self.pressure[:, near]@weight/weight.sum())
		return np.array(out)

	def by_azimuth(self, points):
		"""Points x PSI, averaged over the saved revolutions."""
		if self.azimuth is None:
			raise SystemExit(f'{self.filename} has no fuselage_rotor_azimuth: rerun it with the current oc_fly')
		values = self.at(points)
		step = np.round(self.azimuth).astype(int)%360
		count = np.bincount(step, minlength = 360)
		if np.any(count == 0):
			raise SystemExit(f'{self.filename}: the comparison needs an azimuth step of 1 deg or less over a whole revolution')
		return np.array([np.bincount(step, weights = v, minlength = 360)/count for v in values])

	def top_centreline(self):
		"""x/l and the mean along the strips of panels on either side of the top line."""
		mean = self.pressure.mean(axis = 0)
		top = (self.normal[:, 2] > 0.5) & (np.abs(self.centre[:, 1]) < 0.02)
		x = np.round(self.centre[top, 0], 4)
		stations = np.unique(x)
		return stations, np.array([mean[top][np.isclose(x, s)].mean() for s in stations])


def rms(x):
	return math.sqrt(np.mean(np.square(x)))


def correlation(a, b):
	return float(np.corrcoef(a, b)[0, 1])


def blade_pulses(values, shift = 0.0):
	"""The part of points x PSI at multiples of the blade passage, moved shift deg later."""
	spectrum = np.fft.rfft(values, axis = -1)
	kept = np.zeros_like(spectrum)
	kept[..., HARMONICS] = spectrum[..., HARMONICS]*np.exp(-1j*HARMONICS*math.radians(shift))
	return np.fft.irfft(kept, 360, axis = -1)


def fit_shift(measured, predicted):
	"""The shift (0 to 90 deg) of the prediction with the best mean correlation over the orifices given."""
	scores = [np.mean([correlation(m, p) for m, p in zip(blade_pulses(measured), blade_pulses(predicted, s))]) for s in range(360//BLADES)]
	return int(np.argmax(scores))


def compare_centreline(case, run, names, points, data):
	at = [names.index(n) for n in CENTRELINE]
	x, mean = points[at, 0], data[at].mean(axis = 1)
	xs, model = run.top_centreline()
	predicted = np.interp(x, xs, model)
	print(f'\n{case}: top centreline, Cp_mod x 100 (time average)')
	print(f'{"x/l":>7} {"measured":>9} {"oc_fly":>8}')
	for row in zip(x, mean, predicted):
		print('%7.3f %9.3f %8.3f' % row)
	error = predicted - mean
	print(f'{"rms":>7} {"":>9} {rms(error):8.3f}   (mean {np.mean(error):+.3f})')
	# x/l 1.001 is at the pylon's aft end, where it meets the body in a
	# concave corner: the attached, inviscid panel flow stagnates there,
	# while the real flow leaves the pylon and keeps a suction.
	away = np.abs(x - 1.001) > 0.01
	print(f'{"rms":>7} {"":>9} {rms(error[away]):8.3f}   without x/l 1.001, the pylon\'s aft junction')
	return x, data[at], xs, model


def print_rings(title, points, measured, predicted):
	print(f'\n{title}')
	print(f'{"x/l":>7} {"mean, measured":>15} {"oc_fly":>8} {"rms error":>10} {"rms measured":>13} {"correlation":>12}')
	for s in (*STATIONS, None):
		at = np.abs(points[:, 0] - s) < 0.01 if s else np.ones(len(points), dtype = bool)
		m, p = measured[at], predicted[at]
		print(f'{s or "all":>7} {m.mean():15.3f} {p.mean():8.3f} {rms(p - m):10.3f} {rms(m):13.3f} {correlation(m, p):12.2f}')


def compare_pulses(condition, names, measured, predicted, orifices):
	clean = [names.index(n) for region in ('nose', 'tail boom') for n in REGIONS[region]]
	shift = fit_shift(measured[clean], predicted[clean])
	m, p = blade_pulses(measured), blade_pulses(predicted, shift)
	print(f'\n{condition}: blade pulses, {HARMONICS[0]}-{HARMONICS[-1]}/rev. The measured ones are {shift} deg later (mod {360//BLADES}); correlations are after that shift')
	print(f'{"":>32} {"rms, measured":>14} {"oc_fly":>8} {"ratio":>7} {"correlation":>12}')
	for region, members in REGIONS.items():
		at = [names.index(n) for n in members]
		a, b = rms(m[at]), rms(p[at])
		print(f'{region:>32} {a:14.3f} {b:8.3f} {b/a:7.2f} {np.mean([correlation(m[i], p[i]) for i in at]):12.2f}')
		if orifices:
			for i in at:
				print(f'{names[i]:>32} {rms(m[i]):14.3f} {rms(p[i]):8.3f} {rms(p[i])/rms(m[i]):7.2f} {correlation(m[i], p[i]):12.2f}')
	return shift


def main():
	ap = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
	ap.add_argument('run_dir', nargs = '+')
	ap.add_argument('--orifices', action = 'store_true')
	ap.add_argument('--plot', help = 'the top centreline')
	ap.add_argument('--plot-pulses', help = 'the pressure over a revolution at six orifices, middle thrust')
	a = ap.parse_args()
	ring_points, steady = measured_steady()
	names, points, unsteady = measured_unsteady()
	curves, pulses = {}, {}
	for case, speed in SPEED.items():
		runs = {}
		for thrust, suffix in THRUSTS.items():
			found = [f for d in a.run_dir for f in glob.glob(os.path.join(d, '**', case + suffix, 'results.mat'), recursive = True)]
			if len(found) > 1:
				raise SystemExit(f'more than one run of {case + suffix}: ' + ', '.join(found))
			if found:
				runs[thrust] = Prediction(found[0], speed)
		if 'mid' in runs:
			curves[case] = compare_centreline(case, runs['mid'], names, points, unsteady[f'{case}_mid'])
		rings = {thrust: run.at(ring_points).mean(axis = 1) for thrust, run in runs.items()}
		for thrust, predicted in rings.items():
			print_rings(f'{case}, {thrust} thrust: rings, Cp_mod x 100 (time average)', ring_points, steady[f'{case}_{thrust}'], predicted)
		if 'low' in rings and 'high' in rings:
			print_rings(f'{case}: change of the ring pressures from low to high thrust', ring_points,
				steady[f'{case}_high'] - steady[f'{case}_low'], rings['high'] - rings['low'])
		for thrust, run in runs.items():
			predicted = run.by_azimuth(points)
			shift = compare_pulses(f'{case}, {thrust} thrust', names, unsteady[f'{case}_{thrust}'], predicted, a.orifices)
			if thrust == 'mid':
				pulses[case] = (unsteady[f'{case}_mid'], predicted, shift)
	if not curves and not pulses:
		raise SystemExit('no results found')
	if a.plot or a.plot_pulses:
		import matplotlib
		matplotlib.use('Agg')
		import matplotlib.pyplot as plt
	if a.plot and curves:
		fig, axes = plt.subplots(len(curves), 1, figsize = (7, 3.2*len(curves)), squeeze = False)
		for ax, (case, (x, history, xs, model)) in zip(axes[:, 0], curves.items()):
			ax.plot(xs, model, '-', label = 'oc_fly')
			ax.plot(x, history.mean(axis = 1), 'o', label = 'measured (mean)')
			ax.vlines(x, history.min(axis = 1), history.max(axis = 1), color = '0.6', lw = 1, label = 'measured range over a revolution')
			ax.set_title(f'ROBIN top centreline, {case}')
			ax.set_xlabel('x/l')
			ax.set_ylabel(r'$C_{p,mod} \times 100$')
			ax.invert_yaxis()
			ax.grid(alpha = 0.3)
			ax.legend(fontsize = 8)
		fig.tight_layout()
		fig.savefig(a.plot, dpi = 120)
	if a.plot_pulses and pulses:
		shown = ('D5', 'D8', 'D22', 'D25', 'D14', 'D16')
		fig, axes = plt.subplots(len(shown), len(pulses), figsize = (5.5*len(pulses), 1.7*len(shown)), sharex = True, squeeze = False)
		for column, (case, (measured, predicted, shift)) in zip(axes.T, pulses.items()):
			for ax, name in zip(column, shown):
				i = names.index(name)
				ax.plot(PSI, measured[i] - measured[i].mean(), color = '0.3', label = 'measured')
				ax.plot(PSI, np.roll(predicted[i], shift) - predicted[i].mean(), label = f'oc_fly, {shift}° later')
				ax.set_ylabel(f'{name}, x/l {points[i, 0]:.2f}', fontsize = 8)
				ax.grid(alpha = 0.3)
			column[0].set_title(f'{case}: Cp_mod x 100, mean removed', fontsize = 9)
			column[0].legend(fontsize = 8)
			column[-1].set_xlabel('reference blade azimuth, deg')
		axes[-1, 0].set_xlim(0, 360)
		fig.tight_layout()
		fig.savefig(a.plot_pulses, dpi = 120)


if __name__ == '__main__':
	main()
