#!/usr/bin/env python3
"""Harrington's rotor 1 in hover, single and coaxial, against NACA TN 2318.

Runs oc_fly over a sweep of thrust coefficients, each point trimmed to its C_T
(the report gives no collective pitches, so the comparison is torque against
thrust), and compares the torque and the figure of merit with the measured
polar in harrington_rotor1.csv. The coaxial rotors are each trimmed to half the
total thrust; Harrington balanced their torques instead, which moves the split
by a few percent.

	python3 harrington.py run OUT [--config single coaxial] [--ct C_T ...] [--revs 24] [--jobs 4]
		[--inflow default|no_streamtube|thrust_scaled] [--order MO ME] [--wake-trail 4] [--xtr X]
	python3 harrington.py compare OUT [--plot harrington_rotor1.png]

--inflow picks the Huang-Peters options (see the README's Huang-Peters notes):
default, oc_fly's, which in hover maps the field below each disk into the
streamtube of the rotor's own tip vortices (inflow_streamtube), at the strength
the thrust calls for, convects the wake with the in-plane field too, and for
the coaxial rotor couples each rotor's through-flow to the other's induced
flow; no_streamtube, without the map, at the old scale (the field off the disk
2/pi of what the thrust calls for), with the in-plane field (inflow_in_plane);
thrust_scaled, that at the thrust's scale (inflow_thrust_scaled_loads).
--order sets the Huang-Peters order; oc_fly's, (2, 1) for two blades, by default.

--wake-trail sets wake_trail_distance: 4 keeps about 8 revolutions of wake, only
about a radius deep on this lightly loaded rotor; 12 keeps about 21. --ct runs
only the thrust coefficients given (total C_T, as in TARGETS).

With --xtr X the sections are tripped at X chord on both surfaces (NeuralFoil's
xtr) in place of the geometry's 0.226, the skin seam; the geometry is written into
each run directory with that change.

Run with the OpenCOPTER python module importable (PYTHONPATH at the repository
root, as for oc_fly).
"""
import argparse
import csv
import glob
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
OC_FLY = os.path.join(REPO, 'oc_fly', 'oc_fly')

RADIUS = 3.81	# m, 12.5 ft
TIP_SPEED = 152.4	# m/s, 500 ft/s
OMEGA = TIP_SPEED/RADIUS
RHO = 1.225	# not in the report; no coefficient here depends on it
SOS = 340.3	# not in the report either (tip Mach 0.45)
# Total C_T of each run.
TARGETS = {
	'single': [0.0005, 0.0010, 0.0015, 0.0020, 0.0025, 0.0030, 0.0035],
	'coaxial': [0.0010, 0.0020, 0.0030, 0.0040, 0.0050, 0.0055],
}
ROTORS = {'single': [('Rotor', OMEGA)], 'coaxial': [('Upper Rotor', -OMEGA), ('Lower Rotor', OMEGA)]}


INFLOWS = ('default', 'no_streamtube', 'thrust_scaled')


def params(config, c_t, revs, inflow = 'default', wake_trail = 4, order = None):
	rotors = ROTORS[config]
	p = {
		'computational_parameters': {
			'd_psi': 1.0, 'spanwise_elements': 48, 'shed_history_angle': [45]*len(rotors),
			# With no freestream, 4 gives 8 revolutions of wake.
			'wake_trail_distance': [wake_trail]*len(rotors), 'shed_release_angle': 1.0,
			'convergence_criteria': 5e-05, 'convergence_type': 'run_for',
			'r_0': [0.2]*len(rotors), 'a1': 1e-05, 'post_conv_revolutions': 2,
		},
		'flight_conditions': [{
			'name': f'ct{c_t:.4f}', 'aoa': 0.0, 'density': RHO, 'sos': SOS, 'V_inf': 0.0,
			'c_t': [c_t/len(rotors)]*len(rotors),
			'trim_frame': 'pitch hinge',
			'motion': [{'frame': name, 'blade_element_func': 'rotation', 'omega': omega} for name, omega in rotors],
			'inflow_model': 'huang_peters', 'run_for': revs,
		}],
	}
	fc = p['flight_conditions'][0]
	if inflow != 'default':
		fc.update({'inflow_streamtube': False, 'inflow_in_plane': True,
			'inflow_thrust_scaled_loads': inflow == 'thrust_scaled'})
	if order is not None:
		fc['inflow_order'] = list(order)
	return p


def run_one(out, config, c_t, revs, inflow = 'default', wake_trail = 4, xtr = None, order = None):
	d = os.path.join(out, config, f'ct{c_t:.4f}')
	os.makedirs(d, exist_ok = True)
	pf = os.path.join(d, 'params.json')
	with open(pf, 'w') as f:
		json.dump(params(config, c_t, revs, inflow, wake_trail, order), f, indent = 1)
	geometry = os.path.join(HERE, f'harrington_{config}.json5')
	if xtr is not None:
		import json5
		with open(geometry) as f:
			aircraft = json5.load(f)
		for ac in aircraft:
			for blade in ac['blades']:
				for airfoil in blade['airfoils']:
					airfoil['xtr'] = xtr
		geometry = os.path.join(d, f'harrington_{config}.json')
		with open(geometry, 'w') as f:
			json.dump(aircraft, f, indent = 1)
	env = dict(os.environ, PYTHONPATH = os.pathsep.join(filter(None, [REPO, os.environ.get('PYTHONPATH')])))
	started = time.time()
	with open(os.path.join(d, 'stdout.log'), 'w') as log:
		subprocess.run([sys.executable, OC_FLY, '--aero', '-input_geom', geometry, '-input_param', pf],
			cwd = d, stdout = log, stderr = subprocess.STDOUT, env = env)
	# An earlier run may have left its results in d.
	ok = any(os.path.getmtime(f) >= started for f in glob.glob(os.path.join(d, '**', 'results.mat'), recursive = True))
	return f'{config} C_T {c_t:.4f}: {"done" if ok else "FAILED, see " + os.path.join(d, "stdout.log")}'


def measured():
	with open(os.path.join(HERE, 'harrington_rotor1.csv')) as f:
		rows = list(csv.DictReader(line for line in f if not line.startswith('#')))
	data = {}
	for r in rows:
		data.setdefault(r['configuration'], []).append((float(r['C_T']), float(r['C_Q'])))
	return {k: np.array(sorted(v)) for k, v in data.items()}


def computed(out, config):
	"""(C_T, C_Q) of each finished run, totals on one disk."""
	import scipy.io
	points = []
	for mat in sorted(glob.glob(os.path.join(out, config, 'ct*', '**', 'results.mat'), recursive = True)):
		m = scipy.io.loadmat(mat)
		c_t = float(np.sum(np.ravel(m['rotor_c_t'])))
		torque = float(np.sum(np.abs(np.ravel(m['average_torques']))))
		points.append((c_t, torque/(RHO*math.pi*RADIUS**3*TIP_SPEED**2)))
	return np.array(sorted(points))


def figure_of_merit(c_t, c_q):
	return np.where(c_q > 0, np.clip(c_t, 0, None)**1.5/(math.sqrt(2)*c_q), np.nan)


def compare(out, plot):
	data = measured()
	curves = {}
	for config in ('single', 'coaxial'):
		model = computed(out, config)
		if not len(model):
			continue
		curves[config] = model
		meas = data[config]
		# The measured torque at the model's thrusts, from a quadratic fit of the
		# measured polar (C_Q against C_T), which smooths the reading scatter.
		fit = np.polyfit(meas[:, 0], meas[:, 1], 2)
		print(f'\n{config}: rotor 1, 500 ft/s (coefficients on one disk)')
		print(f'{"C_T":>8} {"C_Q oc_fly":>11} {"C_Q meas":>10} {"error":>7} {"FM oc_fly":>10} {"FM meas":>8}')
		for c_t, c_q in model:
			c_q_meas = np.polyval(fit, c_t)
			print(f'{c_t:8.5f} {c_q:11.3e} {c_q_meas:10.3e} {100*(c_q/c_q_meas - 1):+6.1f}% '
				f'{figure_of_merit(c_t, c_q):10.3f} {figure_of_merit(c_t, c_q_meas):8.3f}')
	if plot and curves:
		import matplotlib
		matplotlib.use('Agg')
		import matplotlib.pyplot as plt
		fig, axes = plt.subplots(1, 2, figsize = (10, 4))
		for config, colour in (('single', 'C0'), ('coaxial', 'C1')):
			meas = data[config]
			axes[0].plot(meas[:, 1]*1e4, meas[:, 0]*1e3, 'o', color = colour, mfc = 'none', label = f'{config}, measured')
			axes[1].plot(meas[:, 0]*1e3, figure_of_merit(meas[:, 0], meas[:, 1]), 'o', color = colour, mfc = 'none')
			if config in curves:
				model = curves[config]
				axes[0].plot(model[:, 1]*1e4, model[:, 0]*1e3, '-', color = colour, label = f'{config}, oc_fly')
				axes[1].plot(model[:, 0]*1e3, figure_of_merit(model[:, 0], model[:, 1]), '-', color = colour)
		axes[0].set_xlabel(r'$C_Q \times 10^4$')
		axes[0].set_ylabel(r'$C_T \times 10^3$')
		axes[1].set_xlabel(r'$C_T \times 10^3$')
		axes[1].set_ylabel('figure of merit')
		axes[1].set_ylim(0, 0.8)
		for ax in axes:
			ax.grid(alpha = 0.3)
		axes[0].legend(fontsize = 8)
		fig.suptitle('Harrington rotor 1, hover, 500 ft/s (NACA TN 2318)')
		fig.tight_layout()
		fig.savefig(plot, dpi = 120)


def main():
	ap = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
	sub = ap.add_subparsers(dest = 'cmd', required = True)
	p = sub.add_parser('run')
	p.add_argument('out')
	p.add_argument('--config', nargs = '+', choices = sorted(TARGETS), default = sorted(TARGETS))
	p.add_argument('--revs', type = int, default = 24)
	p.add_argument('--jobs', type = int, default = 4)
	p.add_argument('--ct', type = float, nargs = '+', help = 'only these total thrust coefficients')
	p.add_argument('--inflow', choices = INFLOWS, default = 'default', help = 'the Huang-Peters options; see above')
	p.add_argument('--order', type = int, nargs = 2, metavar = ('MO', 'ME'), help = "Huang-Peters order (default oc_fly's)")
	p.add_argument('--wake-trail', type = float, default = 4, help = 'wake_trail_distance')
	p.add_argument('--xtr', type = float, help = 'trip both surfaces at this chord fraction in place of the geometry\'s')
	p = sub.add_parser('compare')
	p.add_argument('out')
	p.add_argument('--plot')
	a = ap.parse_args()
	out = os.path.abspath(a.out)
	if a.cmd == 'run':
		runs = [(config, c_t) for config in a.config for c_t in TARGETS[config]
			if a.ct is None or any(abs(c_t - c) < 1e-9 for c in a.ct)]
		with ThreadPoolExecutor(a.jobs) as pool:
			for line in pool.map(lambda r: run_one(out, r[0], r[1], a.revs, a.inflow, a.wake_trail, a.xtr, a.order), runs):
				print(line, flush = True)
	else:
		compare(out, a.plot)


if __name__ == '__main__':
	main()
