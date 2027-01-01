#!/usr/bin/env python3
"""Fit HART-II's measured blade motion for hart_ii_params.json5.

Usage:
	python3 oc_fly/example/hart_ii/motion_fit.py [--data DIR]

Reads DLR's elastic flap and torsion of each blade (flap.<case>, tors.<case>;
see hart_data.py) and prints, for each case, the "motion" entries of the four
flap hinges and the "elastic_twist" list of hart_ii_params.json5.

Every blade flies its own motion. The test's blades 1 and 4 carried pressure
sensors, and blade 1 flew higher and twisted about 0.5 deg less nose-down
than the average; the airloads and the tip-vortex positions were measured on
it, while the thrust and the trim are of all four.

The fit, by least squares over all the stations and azimuths measured:
- torsion: (r/R - 0.22)/0.78 times 6 harmonics common to the blades, plus a
  mean and a 1/rev of each blade's own;
- flap: the same, on a hinge at 0.2125 R (0.35 m outboard of the pitch hinge),
  to the stations from 0.85 R out.
The blades' own parts repeat between BL and MN. In MV blades 2 and 3 miss many
azimuths, so its blades take the average of the other two cases'.

Blade 1 is oc_fly's blade 2, whose loads it records, and blade k + 1 is oc_fly's
(k + 2) mod 4.
"""

import argparse

import numpy as np

from hart_data import CASES, data_path

HARMONICS = 6
R = 2000.0	# mm
HINGE = 0.2125	# r/R
TWIST_START = 0.22	# r/R
NO_DATA = 999.0


def read_motion(path):
	"""blade (from 0), azimuth (deg), r/R and value of every measured point."""
	points = []
	blade, stations = -1, None
	with open(path) as lines:
		for line in lines:
			words = line.split()
			if not words:
				continue
			if words[0].startswith("#"):
				if "blade" in words:
					blade = int(words[-1]) - 1
				continue
			if words[0] == "psi/deg":
				stations = None
			elif stations is None:
				stations = [float(w) for w in words]
			elif len(words) == len(stations) + 1:
				points += [(blade, float(words[0]), r, float(w)) for r, w in zip(stations, words[1:]) if float(w) != NO_DATA]
	blades, psi, r, value = (np.array(column) for column in zip(*points))
	return blades.astype(int), psi, r, value


def fourier(psi_deg, harmonics):
	"""Columns 1, cos psi, sin psi, cos 2 psi, ..."""
	psi = np.radians(psi_deg)
	return np.column_stack([np.ones_like(psi)] + [f(k*psi) for k in range(1, harmonics + 1) for f in (np.cos, np.sin)])


def fit(path, shape, r_min, own=None):
	"""The common series, each blade's own (mean, cos, sin), which average to zero, and the rms residual. own, if given, is held."""
	blade, psi, r, value = read_motion(path)
	keep = r >= r_min
	blade, psi, r, value = blade[keep], psi[keep], r[keep], value[keep]
	common = fourier(psi, HARMONICS)*shape(r)[:, None]
	first = fourier(psi, 1)*shape(r)[:, None]
	if own is None:
		columns = [first[:, f]*((blade == b)*1.0 - (blade == 3)*1.0) for b in range(3) for f in range(3)]
		matrix = np.column_stack([common] + columns)
		solution = np.linalg.lstsq(matrix, value, rcond=None)[0]
		residual = value - matrix @ solution
		own = solution[common.shape[1]:].reshape(3, 3)
		own = np.vstack([own, -own.sum(0)])
		return solution[:common.shape[1]], own, np.sqrt(np.mean(residual**2))
	rest = value - (first*own[blade]).sum(1)
	solution = np.linalg.lstsq(common, rest, rcond=None)[0]
	return solution, own, np.sqrt(np.mean((rest - common @ solution)**2))


def all_cases(quantity, shape, r_min, data):
	"""fit for each case, with MV's blades taking the others' own parts."""
	fits = {case: fit(data_path(f"{quantity}.{case}", data), shape, r_min) for case in ("BL", "MN")}
	own = 0.5*(fits["BL"][1] + fits["MN"][1])
	fits["MV"] = fit(data_path(f"{quantity}.MV", data), shape, r_min, own)
	return {case: (fits[case][0], own, fits[case][2]) for case in CASES}


def model_blade(blade):
	return (blade + 2) % 4


def numbers(values):
	return "[" + ", ".join(f"{v:.5g}" for v in values) + "]"


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument("--data", help="where the DLR data are (default: $HART2_DATA, else data/)")
	args = parser.parse_args()

	torsion = all_cases("tors", lambda r: np.maximum(r - TWIST_START, 0.0)/(1.0 - TWIST_START), 0.3, args.data)
	flap = all_cases("flap", lambda r: np.maximum(r - HINGE, 0.0)/(1.0 - HINGE), 0.85, args.data)

	for case in CASES:
		print(f"// {case}: rms residual {torsion[case][2]:.2f} deg of torsion, {flap[case][2]:.1f} mm of flap")
		order = sorted(range(4), key=model_blade)
		for blade in order:
			series = flap[case][0].copy()
			series[:3] += flap[case][1][blade]
			# A positive hinge angle flaps the blade down, and the blade
			# azimuth is 180 deg from the measured one.
			angle = -np.arctan(series/((1.0 - HINGE)*R))
			sign = [(-1.0)**k for k in range(HARMONICS + 1)]
			cos = [angle[0]] + [sign[k]*angle[2*k - 1] for k in range(1, HARMONICS + 1)]
			sin = [sign[k]*angle[2*k] for k in range(1, HARMONICS + 1)]
			print(f'{{frame: "flap hinge_{model_blade(blade)}", blade_element_func: "flapping",	// blade {blade + 1}')
			print(f"	cos: {numbers(cos)},\n	sin: {numbers(sin)}}},")
		series = np.radians(torsion[case][0])
		print("elastic_twist: [")
		print(f'	{{rotor: "Main Rotor", r_start: {TWIST_START}, cos: {numbers([series[0], *series[1::2]])},')
		print(f"		sin: {numbers(series[2::2])}}},")
		for blade in order:
			own = np.radians(torsion[case][1][blade])
			print(f'	{{rotor: "Main Rotor", blade: {model_blade(blade)}, r_start: {TWIST_START}, cos: {numbers(own[:2])}, sin: {numbers(own[2:])}}},	// blade {blade + 1}')
		print("],\n")


if __name__ == "__main__":
	main()
