#!/usr/bin/env python3
"""Plot OpenCOPTER HART-II results against DLR's measurements.

Usage:
	plot_hart.py RUN_DIR [--cases BL MN MV] [--out DIR] [--data DIR] [--images DIR] [-p]
	             [--plots contours,airloads,wake,controls,spectra]

RUN_DIR is searched recursively for <case>/results.mat, as oc_fly writes it
when the parameter file asks for results (spanwise_time_series: [0.87],
element_trajectories: [...]), as compare_airloads.py does. The acoustic
predictions are read from <case>/acoustics/full_system under RUN_DIR (a
PSU-WOPWOP case on the deck oc_fly writes), as compare_acoustics.py does, with
libwopwopd from oc_fly/dependencies/wopwopd or from PYTHONPATH. Every figure
is written under --out (default: the current directory); -p makes the
presentation versions (sans-serif, SVG).

The plot groups, all of which are made by default when their inputs exist:
	contours   BVISPL contours, predicted and measured (Hart_<case>), and, with
	           --images, the overlays of the other groups' published results
	           (Hart_<case>_all, and for BL Hart_BL_cfd and Hart_BL_charm).
	airloads   M^2 c_n at 87% radius against the measurements: all harmonics,
	           the 10/rev high pass, and its advancing and retreating sides.
	wake       tip vortex trajectories in the y/R slices against the PIV
	           measurements, and vortex core sizes.
	controls   elastic twist and flapping of the blade against the values
	           fitted to the measurements.
	spectra    microphone spectra and pressure time histories, from the
	           measured microphone time histories (optional files, see
	           hart_data.py; the group is skipped when they are missing).

DLR's measurements are read with hart_data.py from --data (default:
$HART2_DATA, else data/ next to this script). The overlays use images of
other groups' published results, read from --images DIR (not in the
repository): US_<case>.JPG, KU_<case>.JPG, Onera_<case>.JPG, DLR_<case>.JPG,
UM_<case>.JPG, CHARM_<case>.png (optional) and, for the CFD figure,
hart_ii_bl_jia.JPG. File extensions are matched without regard to case. A
figure whose images are missing is skipped with a message.

Azimuth: oc_fly records the recorded blade's own azimuth
(span_element_blade_azimuth, OpenCOPTER's convention). The aerodynamic azimuth
the measurements use (0 deg downstream, 90 deg advancing) is
psi = 180 deg + sign(Omega) psi_blade, see compare_airloads.py. The twist and
flapping histories are indexed by iteration; their azimuth starts at the
aerodynamic azimuth of the first recorded span sample and advances with
blade_twist_azimuth. Older results without the blade azimuth fall back to
span_element_azimuth and blade_twist_azimuth.

Frames: the observers and the wake are in OpenCOPTER's frame, x downstream,
z up, rotor counterclockwise, so +y is the advancing side, as in the
measurements. The contour plots show y/R horizontally and -x/R vertically, so
the flow comes from the top, as in DLR's figures.
"""

import argparse
import csv
import glob
import math
import os
import re
import sys

import numpy as np
import scipy.io as sio
import scipy.signal as sig

import hart_data

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as font_manager

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "dependencies", "wopwopd"))

hart_cmap = matplotlib.colors.LinearSegmentedColormap.from_list("", ["#382685", "#2f44a1", "#3c5dad", "#63bfe0", "#91dfd8", "#d8f5f3", "#d0f4cb", "#f6f39a", "#ece231", "#fbca11", "#f59620", "#ef641f", "#df3123", "#ba49ae", "#9a3365", "#810e7d"])
cmap_lines = matplotlib.colors.LinearSegmentedColormap.from_list("", ["black", "black"])
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("", ["#648FFF", "#785EF0", "#DC267F", "#FE6100", "#FFB000"])


def find_font(name):
	"""name if matplotlib can find that font on this machine, else None (matplotlib's defaults are used)."""
	try:
		font_manager.findfont(font_manager.FontProperties(family=name), fallback_to_default=False)
	except ValueError:
		return None
	return name


TIMES = find_font("Times New Roman")
ARIAL = find_font("Arial")

font_size0 = 22
font_size1 = 17
font_size2 = 16
font_size25 = 14
font_size3 = 12
font_size36 = 10
font_size35 = 8


def font_dict(family, size):
	d = {'size': size, 'color': 'black', 'weight': 'normal', 'verticalalignment': 'bottom'}
	if family:
		d['fontname'] = family
	return d


label_font_text = font_dict(TIMES, font_size1)
label_font_present = font_dict(ARIAL, font_size1)
title_font_text = font_dict(TIMES, font_size1)
title_font_present = font_dict(ARIAL, font_size1)
title_font3_text = font_dict(TIMES, font_size25)


def style_ticks(ax, presentation, present_size=font_size1, present_font=None):
	"""Tick label fonts: Times at 12 pt for the paper figures, the given size (and font) for presentations."""
	for label in ax.get_xticklabels() + ax.get_yticklabels():
		if presentation:
			if present_font:
				label.set_fontname(present_font)
			label.set_fontsize(present_size)
		else:
			if TIMES:
				label.set_fontname(TIMES)
			label.set_fontsize(font_size3)


# Where the figures, the measurements and the other groups' images are; set by main().
OUT_DIR = "."
DATA_DIR = None
IMAGES_DIR = None
DPI = 500

# Rotor speed (rad/s) when a run's results.mat is not at hand: HART-II's 1041 rpm.
HART_OMEGA = 109.12

# Tilt (deg) that takes the recorded wake trajectories to the hub frame, which
# the PIV positions are in: the shaft angle of the runs (hart_ii_params.json5).
WAKE_TILT_DEG = 4.5

RADPS_2_HZ = 0.1591549433
R = 2

TITLE_DICT = {
	"BL": "Baseline",
	"MN": "Minimum Noise",
	"MV": "Minimum Vibration"
}

FLAPPING_AZIMUTH = {
	"BL": [
		-11.0,
		19.2,
		34.2,
		49.3,
		64.3,
		79.3,
		94.1,
		109.1,
		124.0,
		139.1,
		154.1,
		169.0,
		184.1,
		199.0,
		214.1,
		229.0,
		244.1,
		259.0,
		274.0,
		289.0,
		304.0,
		319.0,
		334.0,
		349.0,
		379.2
	],
	"MN": [
		-10.9,
		19.1,
		34.0,
		49.1,
		64.1,
		79.1,
		94.1,
		109.0,
		124.1,
		139.0,
		154.1,
		169.1,
		184.1,
		199.0,
		214.1,
		229.1,
		244.1,
		259.1,
		274.1,
		289.1,
		304.1,
		319.1,
		334.0,
		349.1,
		379.1
	],
	"MV": [
		-11.0,
		19.1,
		34.1,
		49.1,
		64.0,
		79.1,
		94.0,
		109.1,
		124.0,
		139.0,
		154.0,
		169.0,
		184.0,
		199.0,
		214.0,
		229.0,
		244.1,
		259.0,
		274.1,
		289.0,
		304.1,
		319.0,
		334.0,
		349.0,
		379.1
	]
}

FLAPPING_ANGLE = {
	"BL":
		np.arctan(2/(1.575*100)*
			np.asarray([
				-0.463,
				-0.777,
				-0.836,
				-0.933,
				-1.141,
				-1.356,
				-1.418,
				-1.457,
				-1.337,
				-1.181,
				-0.989,
				-0.827,
				-0.716,
				-0.643,
				-0.466,
				-0.251,
				-0.052,
				0.157,
				0.393,
				0.405,
				0.271,
				0.020,
				-0.260,
				-0.463,
				-0.777
			])
		),
	"MN": np.arctan(2/(1.575*100)*
			np.asarray([
				-0.906,
				-0.683,
				-0.403,
				-0.299,
				-0.584,
				-1.169,
				-1.728,
				-2.095,
				-2.060,
				-1.681,
				-1.227,
				-0.871,
				-0.711,
				-0.666,
				-0.650,
				-0.443,
				-0.031,
				 0.470,
				 0.890,
				 0.927,
				 0.574,
				-0.049,
				-0.627,
				-0.906,
				-0.683
			])
		),
	"MV": np.arctan(2/(1.575*100)*
			np.asarray([
				0.055,
				-0.139,
				-0.614,
				-1.263,
				-1.827,
				-1.993,
				-1.795,
				-1.383,
				-0.910,
				-0.628,
				-0.588,
				-0.691,
				-0.767,
				-0.672,
				-0.434,
				-0.005,
				 0.322,
				 0.400,
				 0.256,
				 0.033,
				-0.181,
				-0.189,
				-0.081,
				 0.055,
				-0.139
			])
		)
}

ELASTIC_TWIST_AZIMUTH = {
	"BL": [
		 19.225,
		 34.245,
		 49.265,
		 64.275,
		 79.285,
		 94.055,
		109.055,
		124.045,
		139.055,
		154.055,
		169.045,
		199.035,
		214.055,
		229.035,
		244.065,
		259.045,
		274.045,
		289.045,
		304.035,
		319.045,
		334.045,
		349.045
	],
	"MN": [
		 19.055,
		 34.045,
		 49.055,
		 64.055,
		 79.055,
		 94.055,
		109.045,
		124.055,
		139.045,
		154.055,
		169.055,
		199.045,
		214.055,
		229.055,
		244.055,
		259.055,
		274.055,
		289.065,
		304.055,
		319.065,
		334.045,
		349.055
	],
	"MV": [
		 19.055,
		 34.055,
		 49.055,
		 64.045,
		 79.055,
		 94.045,
		109.055,
		124.045,
		139.045,
		154.035,
		169.035,
		199.045,
		214.045,
		229.045,
		244.055,
		259.045,
		274.055,
		289.045,
		304.055,
		319.045,
		334.035,
		349.045
	]
}

ELASTIC_TWIST_ANGLE = {
	"BL":
		np.asarray([
			-0.74,
			-0.64,
			-0.63,
			-0.53,
			-0.15,
			-0.01,
			-0.23,
			-0.47,
			-1.06,
			-1.23,
			-1.32,
			-0.93,
			-0.77,
			-0.39,
			-0.11,
			 0.15,
			 0.30,
			 0.24,
			-0.03,
			-0.39,
			-0.66,
			-0.83
		]),
	"MN": np.asarray([
			 0.35,
			-0.50,
			-1.52,
			-1.76,
			-1.14,
			-0.35,
			-0.01,
			 0.55,
			 0.40,
			-0.62,
			-1.72,
			-2.18,
			-1.11,
			 0.11,
			 1.02,
			 1.16,
			 0.48,
			-0.60,
			-1.34,
			-1.33,
			-0.63,
			 0.08
		]),
	"MV": np.asarray([
			-2.24,
			-1.92,
			-1.02,
			 0.21,
			 1.53,
			 1.72,
			 0.73,
			-0.83,
			-2.14,
			-2.70,
			-2.09,
			 0.18,
			 0.68,
			 0.44,
			-0.35,
			-1.03,
			-1.15,
			-0.35,
			 0.63,
			 0.86,
			 0.48,
			-0.52
		]),
}


# oc_fly records rotor 0's blade 2: the loads at span_element_*, the twist and flapping histories.
RECORDED_BLADE = 2

# Plot groups, in the order they are made.
GROUPS = ("contours", "airloads", "wake", "controls", "spectra")


def data_file(name):
	"""Path of a DLR measurement file in the data directory, or None if it is not installed."""
	path = os.path.join(hart_data.data_dir(DATA_DIR), name)
	return path if os.path.exists(path) else None


def find_image(stem):
	"""Image IMAGES_DIR/stem.(jpg|jpeg|png), whatever the case of the name, or None."""
	if not IMAGES_DIR or not os.path.isdir(IMAGES_DIR):
		return None
	for name in sorted(os.listdir(IMAGES_DIR)):
		base, ext = os.path.splitext(name)
		if base.lower() == stem.lower() and ext.lower() in (".jpg", ".jpeg", ".png"):
			return os.path.join(IMAGES_DIR, name)
	return None


def save(stem, presentation, formats=("pdf", "png"), pad=0.0):
	"""Write the current figure to OUT_DIR/stem.<ext> (SVG for presentations) and close it."""
	for ext in (("svg",) if presentation else formats):
		path = os.path.join(OUT_DIR, f"{stem}.{ext}")
		plt.savefig(path, dpi=DPI, bbox_inches="tight", pad_inches=pad)
		print(f"wrote {path}")
	plt.close()


# ---------------------------------------------------------------- run directory

def find_results(run_dir, case):
	matches = sorted(glob.glob(os.path.join(run_dir, "**", case, "results.mat"), recursive=True))
	return matches[0] if matches else None


def find_full_system(run_dir, case):
	matches = sorted(glob.glob(os.path.join(run_dir, "**", case, "acoustics", "full_system", "OASPLdB.fn"), recursive=True))
	return os.path.dirname(matches[0]) if matches else None


def load_results(path):
	"""The arrays of results.mat the plots use, for rotor 0 and the recorded blade."""
	data = sio.loadmat(path)

	def array(key):
		return np.asarray(data[key])

	omega = float(array("omegas").ravel()[0])
	res = {"omega": omega}

	if "span_element_loading" in data:
		loading = array("span_element_loading")[0, 0, :]
		if "span_element_blade_azimuth" in data:
			psi_blade = array("span_element_blade_azimuth")[0, :]
			psi = np.mod(180.0 + np.sign(omega)*psi_blade, 360.0)
			psi_start = np.mod(180.0 + np.sign(omega)*psi_blade[0], 360.0)
		else:
			psi = array("span_element_azimuth")[0, :]
			psi_start = psi[0]
		order = np.argsort(psi)
		res["psi"] = psi[order]
		res["loading"] = loading[order]
		res["psi_start"] = psi_start

	if "blade_twist_azimuth" in data:
		iteration_azimuth = array("blade_twist_azimuth")[0, RECORDED_BLADE, :]
		# The histories are per iteration; the first one is the first recorded span sample.
		res["twist_azimuth"] = res.get("psi_start", iteration_azimuth[0]) + (iteration_azimuth - iteration_azimuth[0])
		res["elastic_twist"] = array("elastic_twist_array")[0, RECORDED_BLADE, :]
		res["flapping"] = array("blade_flapping_array")[0, RECORDED_BLADE, :]

	if "wake_element_trajectory" in data:
		res["target_y_slices"] = array("target_y_slices").ravel()
		res["wake_element_index"] = array("wake_element_index")[0]
		res["wake_element_trajectory"] = array("wake_element_trajectory")[0]
		res["wake_element_core_size"] = array("wake_element_core_size")[0]
		res["wake_0_core_size"] = array("wake_0_core_size")[RECORDED_BLADE, :]

	return res


# ---------------------------------------------------------------- measurements

def read_hart_contour_tecplot(filename: str):
	with open(filename, 'r') as tecfile:
		_ = tecfile.readline()
		_ = tecfile.readline()

		zone_header = tecfile.readline()
		zone_dictionary = {s[0].strip(): ''.join(s[1:]) for s in [s.split("=") for s in [s.strip() for s in zone_header[4:].split(',')]]}

		i_max = int(zone_dictionary["I"])
		j_max = int(zone_dictionary["J"])

		x_grid = np.zeros((i_max, j_max))
		y_grid = np.zeros((i_max, j_max))
		mid_freq = np.zeros((i_max, j_max))

		for j in range(j_max):
			for i in range(i_max):
				str_vals = tecfile.readline().split()
				x_grid[i, j] = float(str_vals[0])/R
				y_grid[i, j] = -float(str_vals[1])/R
				mid_freq[i, j] = float(str_vals[3])

		return x_grid, y_grid, mid_freq


def read_hart_wake_tecplot(filename: str):
	with open(filename, 'r') as tecfile:
		_ = tecfile.readline()
		_ = tecfile.readline()

		wake_points = []

		done = False
		while not done:
			zone_header = tecfile.readline().strip()
			if "ZONE" in zone_header[0:4]:
				zone_dictionary = {s[0]: ''.join(s[1:]) for s in [s.split("=") for s in [s.strip() for s in zone_header[4:].split(',')]]}
				num_points = int(zone_dictionary["I"])
				# Skip root vorticies
				if "inboard" not in zone_dictionary["T"]:
					for _ in range(num_points):
						point_line = tecfile.readline().split()
						data = (
							int(float(point_line[1])),
							float(point_line[3]),
							float(point_line[5])
						)
						wake_points.append(data)
				else:
					for _ in range(num_points):
						_ = tecfile.readline().split()
			else:
				done = True

	return wake_points


def read_hart_blade_data_tecplot(filename: str):
	with open(filename, 'r') as tecfile:
		_ = tecfile.readline()
		_ = tecfile.readline()

		zone_header = tecfile.readline().strip()
		zone_dictionary = {s[0]: ''.join(s[1:]) for s in [s.split("=") for s in [s.strip() for s in zone_header[4:].split(',')]]}

		num_points = int(zone_dictionary["I"])
		blade_data = np.zeros(num_points)

		for p_idx in range(num_points):
			blade_data[p_idx] = float(tecfile.readline().strip())

	return blade_data


def read_hart_microphone_data_tecplot(filename: str):
	with open(filename, 'r') as tecfile:
		for _ in range(4):
			tecfile.readline()

		num_points = 2048
		blade_data = np.zeros((2, num_points))

		for p_idx in range(num_points):
			blade_data[:, p_idx] = [float(x) for x in tecfile.readline().split()]

	return blade_data


def read_hart_microphone_data_csv(filename: str, channel: int):

	csv_idx = channel + 2
	num_points = 2048
	p = np.zeros((2, num_points))
	p_idx = 0

	with open(filename) as csvfile:

		mic_reader = csv.reader(csvfile)

		next(mic_reader)
		next(mic_reader)
		next(mic_reader)

		for row in mic_reader:
			if row and row[0] and row[0][0] != "#":
				p[0, p_idx] = row[0]
				p[1, p_idx] = row[csv_idx]
				p_idx = p_idx + 1

	return p


# Microphone time histories: file, CSV channel (None for a Tecplot file). Not in the repository.
MIC_FILES = {
	"BL": {"adv": ("bl_adv-M11-th.tec", None), "ret": ("bl_ret-M4-th.tec", None)},
	"MN": {"adv": ("MN_M10_th_sa.csv", 10), "ret": ("MN_M6_th_sa.csv", 6)},
	"MV": {"adv": ("MV_M11_th_sa.csv", 11), "ret": ("MV_M5_th_sa.csv", 5)},
}

# The microphones' positions (x downstream, y advancing, metres from the hub) and the time shift
# (s) that aligns the prediction's time with the measured revolution, per case and side.
MIC_POSITIONS = {
	"BL": {"adv": (-0.054*2, 0.905*2, 0.0135), "ret": (1.0*2, -0.672*2, 0.0135)},
	"MN": {"adv": (0.5, 1.36, 0.0137), "ret": (-2.0, -0.46, 0.0071)},
	"MV": {"adv": (0.0, 1.81, 0.0137), "ret": (-2.5, -0.894, 0.013)},
}


def read_hart_microphone_data(case, side):
	"""(2, 2048) array of time and pressure of a measured microphone, or None if the file is not installed."""
	name, channel = MIC_FILES[case][side]
	path = data_file(name)
	if path is None:
		return None
	return read_hart_microphone_data_tecplot(path) if channel is None else read_hart_microphone_data_csv(path, channel)


# ---------------------------------------------------------------- predicted noise

def read_namelist_grid(case_nam):
	"""Nominal observer grid (xMin..xMax, yMin..yMax) from the &ObserverIn block."""
	with open(case_nam) as f:
		text = f.read()
	block = re.search(r"&ObserverIn(.*?)\n/", text, re.S).group(1)
	values = {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*([-+0-9.eE]+)", block)}
	x = np.linspace(values["xMin"], values["xMax"], int(values["nbx"]))
	y = np.linspace(values["yMin"], values["yMax"], int(values["nby"]))
	return x, y


_wopwop_cache = {}


def read_wopwop(full_system):
	"""libwopwopd's parse of a PSU-WOPWOP case, kept for the next plot of the same case."""
	if full_system not in _wopwop_cache:
		from libwopwopd import parse_wopwop_results
		_wopwop_cache[full_system] = parse_wopwop_results(full_system, "case.nam")
	return _wopwop_cache[full_system]


TOTAL_NOISE = 2


def read_predicted(full_system):
	"""Predicted OASPL (dB) over (y, x), with the axis vectors x (downstream) and y (advancing)."""
	x, y = read_namelist_grid(os.path.join(full_system, "case.nam"))
	results = read_wopwop(full_system)
	levels = np.array([oaspl.functions[TOTAL_NOISE].data[0] for oaspl in results.oaspl_db])
	if levels.size != x.size*y.size:
		raise ValueError(f"{full_system}: {levels.size} observers, expected {x.size}x{y.size}")
	# WOPWOP writes the plane x fastest.
	levels = levels.reshape(y.size, x.size)
	grid_x = np.array(results.oaspl_db_grid.obs_x)
	if not np.all(np.diff(grid_x[0]) > 0):
		raise ValueError(f"{full_system}: unexpected observer ordering")
	return x, y, levels


def rotor_outline():
	phi = np.linspace(0, 2*math.pi, 1000)
	return np.cos(phi), np.sin(phi)


# ---------------------------------------------------------------- spectra

def plot_spectrum(case: str, full_system: str, side: str, presentation: bool, omega: float):
	mic_data = read_hart_microphone_data(case, side)
	mic_x, mic_y, t_shift = MIC_POSITIONS[case][side]
	suffix = side

	wopwop_results = read_wopwop(full_system)

	t_measured = np.linspace(0, 2.0*math.pi/omega, mic_data.shape[1])
	p_measured = mic_data[1,:]

	bpf = 17.36698741*4
	bvi_spl_start = bpf*6
	bvi_spl_end = bpf*20

	x, y = read_namelist_grid(os.path.join(full_system, "case.nam"))
	i = np.argmin(np.abs(y - mic_y))
	j = np.argmin(np.abs(x - mic_x))

	print(f'x = {x[j]}')
	print(f'y = {y[i]}')
	observer = wopwop_results.observer_pressures[i*x.size + j]
	t = np.asarray(observer.independent_axis)
	p = np.asarray(observer.functions[TOTAL_NOISE].data)

	t = t - t[0]

	t_start = np.argmin(np.abs(t - t_shift))

	t = t - t_shift
	t_end = np.argmin(np.abs(t - t_measured[-1]))

	fs = 1.0/(t[1] - t[0])
	fs_measured = 1.0/(t_measured[1] - t_measured[0])

	six_per_rev = 6*omega*RADPS_2_HZ

	measured_dt = t_measured[1] - t_measured[0]
	measured_sos = sig.butter(13, six_per_rev, 'highpass', output='sos', fs=1/measured_dt)
	p_measured = sig.sosfilt(measured_sos, p_measured)

	f, pxx = sig.welch(p, fs, detrend=False, scaling='spectrum', nperseg=len(p))
	f_measured, pxx_measured = sig.welch(p_measured, fs_measured, detrend=False, scaling='spectrum', nperseg=len(p_measured))

	spl = 10*np.log10(pxx/2.0e-5**2)
	spl_measured = 10*np.log10(pxx_measured/2.0e-5**2)

	plt.figure()
	plt.plot(f/bpf, spl, 'b', f_measured/bpf, spl_measured, 'r.-', linewidth=0.5, markersize=0.7)
	plt.legend(["Predicted", "Measured"])
	plt.xlim(bvi_spl_start/bpf, bvi_spl_end/bpf)
	plt.ylim([50, 110])
	save(f'Hart_{case}_spectrum_{suffix}', presentation)

	plt.figure()
	plt.plot(t[t_start:t_end], p[t_start:t_end], 'b', t_measured, p_measured, 'r.-', linewidth=0.5, markersize=0.7)
	plt.legend(["Predicted", "Measured"])
	save(f'Hart_{case}_acoustic_pressure_{suffix}', presentation)


# ---------------------------------------------------------------- BVISPL contours

def contour_data(case, full_system):
	"""The measured contour grid, and the predicted levels with their plotting axes (y/R, -x/R, levels over (x, y))."""
	x_grid, y_grid, measured = read_hart_contour_tecplot(hart_data.data_path(f"{case.lower()}-contour-meas.tec", DATA_DIR))
	x, y, levels = read_predicted(full_system)
	return (x_grid, y_grid, measured), (y/R, -x/R, levels.T), (x, y)


def image_extent(grid):
	"""Extent of the published contour images: y/R across, x/R up (the observer plane), as DLR plots them."""
	x, y = grid
	return [y[0]/R, y[-1]/R, x[0]/R, x[-1]/R]


def plot_acoustic_contours(case: str, full_system: str, presentation: bool):
	(x_grid, y_grid, measured), (pred_y, pred_x, predicted), _ = contour_data(case, full_system)

	rotor_x, rotor_z = rotor_outline()

	clevels = np.linspace(86, 118, 17)

	title_font = title_font_present if presentation else title_font_text
	label_font = label_font_present if presentation else label_font_text

	fig = plt.figure()
	plt.subplot(121)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt1 = plt.contourf(pred_y, pred_x, predicted, levels=clevels, cmap=hart_cmap)
	plt.ylabel('$x/R$', **label_font)
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	plt.title('Prediction', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	style_ticks(plt.gca(), presentation)

	ax1 = plt.subplot(122)
	ax1.tick_params(labelleft=False)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt.contourf(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap=hart_cmap)
	plt.title('Measured', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	style_ticks(plt.gca(), presentation)

	cax = fig.add_axes([0.93, 0.11, 0.02, 0.77])
	cb = fig.colorbar(plt1, cax, orientation='vertical')
	cb.set_label('BVI SPL [dB]', labelpad=20, **label_font)
	style_ticks(cax, presentation)

	save(f'Hart_{case}', presentation, formats=("png",))


def plot_acoustic_contours_all(case: str, full_system: str, presentation: bool):
	names = ("US", "KU", "Onera", "DLR", "UM")
	images = {name: find_image(f"{name}_{case}") for name in names}
	missing = [f"{name}_{case}" for name in names if images[name] is None]
	if missing:
		print(f"skipping Hart_{case}_all: no image in {IMAGES_DIR} for {', '.join(missing)}")
		return
	charm = find_image(f"CHARM_{case}") if case == "BL" else None
	if case == "BL" and charm is None:
		print(f"Hart_BL_all: no CHARM_BL image in {IMAGES_DIR}; leaving that panel out")

	(x_grid, y_grid, measured), (pred_y, pred_x, predicted), grid = contour_data(case, full_system)
	extent = image_extent(grid)

	rotor_x, rotor_z = rotor_outline()

	clevels = np.linspace(86, 118, 17)

	title_font = title_font_present if presentation else title_font3_text
	label_font = label_font_present if presentation else label_font_text

	def flow_arrows():
		plt.arrow(0, 1.75, 0, -0.5, length_includes_head=True, width=0.00001, head_width=0.05, color='k')
		plt.annotate(r'$\mathrm{\mu}$', (0.1, 1.5), fontsize=font_size36)
		plt.arrow(-0.25/2, -1.1, 0.25, 0.0, length_includes_head=True, width=0.00001, head_width=0.05, color='k')
		plt.annotate(r'$\Psi$, $\Omega$', (-0.2, -1.35), fontsize=font_size36)

	def panel(position, hide_x=False, hide_y=False):
		ax = plt.subplot(position)
		ax.tick_params(labelbottom=not hide_x, labelleft=not hide_y)
		return ax

	def finish(title):
		plt.title(title, **title_font)
		plt.ylim(-2, 2)
		plt.axis('scaled')
		style_ticks(plt.gca(), presentation)

	def image_panel(position, title, path, hide_x=False, hide_y=False, ylabel=False, xlabel=False):
		panel(position, hide_x, hide_y)
		plt.imshow(np.flipud(plt.imread(path)), interpolation='bilinear', origin='lower', extent=extent)
		finish(title)
		if ylabel:
			plt.ylabel('$x/R$', **label_font)
		if xlabel:
			plt.xlabel('$y/R$', labelpad=20, **label_font)

	fig = plt.figure(figsize=(7, 11))

	panel(331, hide_x=True)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=0.5)
	plt1 = plt.contourf(pred_y, pred_x, predicted, levels=clevels, cmap=hart_cmap)
	flow_arrows()
	plt.ylabel('$x/R$', **label_font)
	finish('OpenCOPTER')

	panel(332, hide_x=True, hide_y=True)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=0.5)
	plt.contourf(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap=hart_cmap)
	flow_arrows()
	finish('Measured')

	image_panel(333, 'US', images["US"], hide_x=True, hide_y=True)
	image_panel(334, 'KU', images["KU"], hide_x=True, ylabel=True)
	image_panel(335, 'Onera', images["Onera"], hide_x=(case == "BL"), hide_y=True, xlabel=(case != "BL"))
	image_panel(336, 'DLR', images["DLR"], hide_y=True, xlabel=True)
	image_panel(337, 'UM', images["UM"], ylabel=True, xlabel=True)

	if charm is not None:
		image_panel(338, 'CHARM', charm, hide_y=True, xlabel=True)

	cax = fig.add_axes([0.93, 0.08, 0.02, 0.8])
	cb = fig.colorbar(plt1, cax, orientation='vertical')
	cb.set_label('BVI SPL [dB]', labelpad=20, **label_font)
	style_ticks(cax, presentation, present_font=ARIAL)

	save(f'Hart_{case}_all', presentation)


def plot_acoustic_contours_cfd(case: str, full_system: str, presentation: bool):
	image = find_image("hart_ii_bl_jia")
	if image is None:
		print(f"skipping Hart_{case}_cfd: no hart_ii_bl_jia image in {IMAGES_DIR}")
		return

	(x_grid, y_grid, measured), (pred_y, pred_x, predicted), grid = contour_data(case, full_system)
	extent = image_extent(grid)

	rotor_x, rotor_z = rotor_outline()

	clevels = np.linspace(85, 120, 36)

	title_font = title_font_present if presentation else title_font_text
	label_font = label_font_present if presentation else label_font_text

	def label_contours(clabels):
		for label in clabels:
			if ARIAL:
				label.set_fontname(ARIAL)
			label.set_color("yellow")

	fig = plt.figure()
	plt.subplot(131)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt2 = plt.contour(pred_y, pred_x, predicted, levels=clevels, cmap=cmap_lines, linewidths=0.5)
	plt1 = plt.contourf(pred_y, pred_x, predicted, levels=clevels, cmap='plasma')
	clabels = plt.clabel(plt2, clevels, colors='k', fontsize=font_size35)
	plt.ylabel('$x/R$', **label_font)
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	plt.title('OpenCOPTER', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	label_contours(clabels)
	style_ticks(plt.gca(), presentation, present_size=font_size2, present_font=ARIAL)

	ax1 = plt.subplot(132)
	ax1.tick_params(labelleft=False)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt2 = plt.contour(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap=cmap_lines, linewidths=0.5)
	plt.contourf(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap='plasma')
	clabels = plt.clabel(plt2, clevels, colors='k', fontsize=font_size35)
	plt.title('Measured', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	label_contours(clabels)
	style_ticks(plt.gca(), presentation)

	ax1 = plt.subplot(133)
	ax1.tick_params(labelleft=False)
	arr = plt.imread(image)
	plt.imshow(np.fliplr(np.flipud(np.transpose(arr, [1, 0, 2]))), interpolation='bilinear', origin='lower', extent=extent)
	plt.title('OVERFLOW + \n SAMCart', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	plt.xlabel('$y/R$', labelpad=20, **label_font)

	cax = fig.add_axes([0.93, 0.2, 0.02, 0.6])
	cb = fig.colorbar(plt1, cax, orientation='vertical')
	cb.set_label('BVI SPL [dB]', labelpad=20, **label_font)
	style_ticks(cax, presentation, present_font=ARIAL)

	save(f'Hart_{case}_cfd', presentation, formats=("pdf",))


def plot_acoustic_contours_charm(case: str, full_system: str, presentation: bool):
	image = find_image(f"CHARM_{case}")
	if image is None:
		print(f"skipping Hart_{case}_charm: no CHARM_{case} image in {IMAGES_DIR}")
		return

	(x_grid, y_grid, measured), (pred_y, pred_x, predicted), grid = contour_data(case, full_system)
	extent = image_extent(grid)

	rotor_x, rotor_z = rotor_outline()

	clevels = np.linspace(85, 119, 18)

	title_font = title_font_present if presentation else title_font_text
	label_font = label_font_present if presentation else label_font_text

	def label_contours(clabels):
		for label in clabels:
			label.set_bbox(dict(facecolor='white', edgecolor='white', pad=0.01))

	fig = plt.figure()
	plt.subplot(131)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt2 = plt.contour(pred_y, pred_x, predicted, levels=clevels, cmap=cmap_lines, linewidths=0.5)
	plt1 = plt.contourf(pred_y, pred_x, predicted, levels=clevels, cmap=cmap)
	clabels = plt.clabel(plt2, clevels, colors='k', fontsize=font_size35)
	plt.ylabel('$x/R$', **label_font)
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	plt.title('OpenCOPTER', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	label_contours(clabels)
	style_ticks(plt.gca(), presentation, present_size=font_size2, present_font=ARIAL)

	ax1 = plt.subplot(132)
	ax1.tick_params(labelleft=False)
	plt.plot(rotor_x, rotor_z, 'k', linewidth=1.5)
	plt2 = plt.contour(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap=cmap_lines, linewidths=0.5)
	plt.contourf(x_grid[0,:], y_grid[:,0], measured, levels=clevels, cmap=cmap)
	clabels = plt.clabel(plt2, clevels, colors='k', fontsize=font_size35)
	plt.title('Measured', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	label_contours(clabels)
	style_ticks(plt.gca(), presentation)

	ax0 = plt.subplot(133)
	ax0.tick_params(labelleft=False)
	plt.imshow(np.flipud(plt.imread(image)), interpolation='bilinear', origin='lower', extent=extent)
	plt.title('CHARM', **title_font)
	plt.ylim(-2, 2)
	plt.axis('scaled')
	plt.xlabel('$y/R$', labelpad=20, **label_font)
	style_ticks(plt.gca(), presentation, present_size=font_size2, present_font=ARIAL)

	cax = fig.add_axes([0.93, 0.2, 0.02, 0.6])
	cb = fig.colorbar(plt1, cax, orientation='vertical')
	cb.set_label('BVI SPL [dB]', labelpad=20, **label_font)
	style_ticks(cax, presentation)

	save(f'Hart_{case}_charm', presentation, formats=("png", "pdf"))


# ---------------------------------------------------------------- blade airloads

def plot_blade_normal_pressures(case: str, presentation: bool, res):
	omega = abs(res["omega"])

	measured_blade_loading = read_hart_blade_data_tecplot(hart_data.data_path(f"CnM2_{case}_ca.tec", DATA_DIR))

	measured_mean = measured_blade_loading.mean()
	measured_blade_loading = measured_blade_loading - measured_mean

	blade_loading = res["loading"]

	computed_mean = blade_loading.mean()

	blade_loading = blade_loading - computed_mean

	measured_azimuth = np.linspace(0, 360, measured_blade_loading.size)
	computational_azimuth = res["psi"]

	plt.figure()
	plt.plot(measured_azimuth, measured_blade_loading, 'r.-', computational_azimuth, blade_loading, 'b', linewidth=0.5, markersize=0.7)
	plt.legend(['Measured', 'OpenCOPTER'], ncol=2, frameon=False, fancybox=False)
	if not presentation:
		plt.xlabel(r"$\psi$")
		plt.ylabel("$C_nM^2$")
	else:
		plt.xlabel(r"$\psi$", fontsize=font_size2)
		plt.ylabel("$C_nM^2$", fontsize=font_size2)
	plt.ylim(-0.2, 0.2)
	if not presentation:
		plt.xticks(ticks=np.linspace(0, 360, 5))
	else:
		plt.xticks(ticks=np.linspace(0, 360, 5), fontsize=font_size2)
		plt.yticks(fontsize=font_size2)
	plt.gca().set_aspect(400)
	save(f'Hart_{case}_normal_loading', presentation, pad=0.01)

	# 10/rev high pass
	measured_dt = (2.0*math.pi/omega)/measured_blade_loading.shape[0]
	computed_dt = (2.0*math.pi/omega)/blade_loading.shape[0]

	ten_per_rev = 10*omega*RADPS_2_HZ

	measured_sos = sig.butter(13, ten_per_rev, 'highpass', output='sos', fs=1/measured_dt)
	computed_sos = sig.butter(13, ten_per_rev, 'highpass', output='sos', fs=1/computed_dt)

	blade_loading = sig.sosfilt(computed_sos, blade_loading)
	measured_blade_loading = sig.sosfilt(measured_sos, measured_blade_loading)

	plt.figure()
	plt.plot(measured_azimuth, measured_blade_loading, 'r.-', computational_azimuth, blade_loading, 'b', linewidth=0.5, markersize=0.7)
	if not presentation:
		plt.xlabel(r"$\psi$")
		plt.ylabel("$C_nM^2$")
	else:
		plt.xlabel(r"$\psi$", fontsize=font_size2)
		plt.ylabel("$C_nM^2$", fontsize=font_size2)

	plt.legend(['Measured', 'OpenCOPTER'], ncol=2, frameon=False, fancybox=False)
	plt.ylim(-0.05, 0.05)

	if not presentation:
		plt.xticks(ticks=np.linspace(0, 360, 5))
	else:
		plt.xticks(ticks=np.linspace(0, 360, 5), fontsize=font_size2)
		plt.yticks(fontsize=font_size2)

	plt.gca().set_aspect(1000)
	save(f'Hart_{case}_normal_loading_hp', presentation, pad=0.01)

	measured_adv_side_range = np.logical_and(measured_azimuth < 90, measured_azimuth > 10)
	comp_adv_side_range = np.logical_and(computational_azimuth < 90, computational_azimuth > 10)

	measured_ret_side_range = np.logical_and(measured_azimuth < 360, measured_azimuth > 280)
	comp_ret_side_range = np.logical_and(computational_azimuth < 360, computational_azimuth > 280)

	plt.figure()
	plt.plot(measured_azimuth[measured_adv_side_range], measured_blade_loading[measured_adv_side_range], 'r.-', computational_azimuth[comp_adv_side_range], blade_loading[comp_adv_side_range], 'b', linewidth=0.5, markersize=0.7)
	if not presentation:
		plt.xlabel(r"$\psi$", fontsize=font_size0)
		plt.ylabel("$C_nM^2$", fontsize=font_size0)
	else:
		plt.xlabel(r"$\psi$", fontsize=font_size2)
		plt.ylabel("$C_nM^2$", fontsize=font_size2)

	plt.legend(['Measured', 'OpenCOPTER'], ncol=2, frameon=False, fancybox=False, fontsize=font_size1)
	plt.ylim(-0.05, 0.05)
	if not presentation:
		plt.xticks(ticks=np.linspace(10, 90, 9), fontsize=font_size0)
		plt.yticks(fontsize=font_size0)
	else:
		plt.xticks(ticks=np.linspace(10, 90, 9), fontsize=font_size2)
		plt.yticks(fontsize=font_size2)
	plt.gca().set_aspect(300)
	save(f'Hart_{case}_normal_loading_hp_adv', presentation, pad=0.01)

	plt.figure()
	plt.plot(measured_azimuth[measured_ret_side_range], measured_blade_loading[measured_ret_side_range], 'r.-', computational_azimuth[comp_ret_side_range], blade_loading[comp_ret_side_range], 'b', linewidth=0.5, markersize=0.7)
	plt.xlabel(r"$\psi$", fontsize=font_size0)
	plt.legend(['Measured', 'OpenCOPTER'], ncol=2, frameon=False, fancybox=False, fontsize=font_size1)
	plt.ylim(-0.05, 0.05)
	if not presentation:
		plt.xticks(ticks=np.linspace(280, 360, 9), fontsize=font_size0)
		plt.yticks(ticks=[], fontsize=font_size0)
	else:
		plt.xticks(ticks=np.linspace(280, 360, 9), fontsize=font_size2)
		plt.yticks(ticks=[], fontsize=font_size2)

	plt.gca().set_aspect(300)
	save(f'Hart_{case}_normal_loading_hp_ret', presentation, pad=0.01)


# ---------------------------------------------------------------- wake

# The PIV measurement points of each y/R slice (their indices in DLR's files, counted from zero),
# advancing side (positive y) first.
SLICE_INDICES = {
	0.4: (0, 8),
	0.55: (8, 16),
	0.7: (16, 23),
	0.85: (23, 28),
	0.97: (28, 30),
	-0.4: (30, 36),
	-0.55: (36, 42),
	-0.7: (42, 47),
	-0.85: (47, 51),
	-0.97: (51, 53),
}


def plot_wake_trajectory(case: str, presentation: bool, res):
	print(f'Plotting wake trajectory for {case}')

	measured_wake_ret = read_hart_wake_tecplot(hart_data.data_path(f"dnw_ret_{case.lower()}53.tec", DATA_DIR))
	measured_wake_adv = read_hart_wake_tecplot(hart_data.data_path(f"dnw_adv_{case.lower()}53.tec", DATA_DIR))

	measured_wake = measured_wake_adv + measured_wake_ret

	measured_wake.sort(key=lambda x: x[0])

	slice_indices = {round(k, 2): v for k, v in SLICE_INDICES.items()}

	wake_element_index = res['wake_element_index']
	wake_element_trajectory = res['wake_element_trajectory']
	wake_element_core_size = res['wake_element_core_size']

	for idx, target_y_slice in enumerate(res['target_y_slices']):

		measured_indices = slice_indices[round(float(target_y_slice), 2)]

		wake_data_points = list(filter(lambda x: x[0] >= (measured_indices[0] + 1) and x[0] <= measured_indices[1], measured_wake))

		measured_x = np.asarray([p[1]/R for p in wake_data_points])
		measured_z = np.asarray([p[2]/R for p in wake_data_points])

		wake_x = wake_element_trajectory[idx, 0, 0:wake_element_index[idx]]
		wake_z = wake_element_trajectory[idx, 1, 0:wake_element_index[idx]]

		i_cos_aoa = math.cos(WAKE_TILT_DEG*(math.pi/180.0))
		i_sin_aoa = math.sin(WAKE_TILT_DEG*(math.pi/180.0))

		x_tppc = (wake_x*i_cos_aoa - wake_z*i_sin_aoa)
		z_tppc = -(-wake_x*i_sin_aoa - wake_z*i_cos_aoa)

		if z_tppc.size > 0 and measured_z.size > 0:
			min_idx = np.argmin(np.abs(measured_x[0] - x_tppc))
			delta = measured_z[0] - z_tppc[min_idx]

			measured_z = measured_z - delta

		plt.figure()
		plt.plot(measured_x, measured_z, 'r*', x_tppc, z_tppc, 'b-', linewidth=0.5)
		plt.title(f'{TITLE_DICT[case.upper()]}: Y slice: {target_y_slice:.2f}')
		plt.legend(['Measured', 'OpenCOPTER'], ncol=2, frameon=False, fancybox=False)
		plt.xlim([-1.1, 1.1])
		plt.ylim([-0.1, 0.15])
		plt.gca().set_aspect(3)
		plt.xlabel("$x/R$")
		plt.ylabel("$z/R$")
		save(f'Hart_{case}_wake_y{target_y_slice:.2f}', presentation, pad=0.01)

		core_size = wake_element_core_size[idx, 0:wake_element_index[idx]]
		plt.figure()
		plt.plot(core_size, linewidth=0.5)
		plt.title(f'{TITLE_DICT[case.upper()]}: Core size, Y slice: {target_y_slice:.2f}')
		save(f'Hart_{case}_core_size_y{target_y_slice:.2f}', presentation, pad=0.01)

	plt.figure()
	plt.plot(res['wake_0_core_size'], linewidth=0.5)
	plt.title(f'{TITLE_DICT[case.upper()]}: Core size of the blade {RECORDED_BLADE} tip vortex')
	save(f'Hart_{case}_fil_core_size', presentation)


# ---------------------------------------------------------------- blade controls

def plot_blade_twist(case: str, presentation: bool, res):

	blade_twist_azimuth = res['twist_azimuth']

	elastic_twist_array = res['elastic_twist']

	plt.figure()
	plt.plot(blade_twist_azimuth, elastic_twist_array*(180.0/math.pi), 'b', linewidth=1.0)
	plt.plot(ELASTIC_TWIST_AZIMUTH[case], ELASTIC_TWIST_ANGLE[case], 'r*', linewidth=1.0, markersize=10)
	plt.xlabel(r'$\psi$ [$^\circ$]', fontsize=font_size0)

	if case == "BL":
		plt.ylabel(r'$\theta_e$ [$^\circ$]', fontsize=font_size0)
		plt.legend(['Fit', 'Measured'], ncol=2, frameon=False, fancybox=False, fontsize=font_size0)
		plt.yticks(fontsize=font_size0)
	else:
		plt.yticks(ticks = [], fontsize=font_size0)

	plt.xlim([0, 360])
	plt.ylim([-3, 2])
	plt.gca().set_aspect(60)
	plt.xticks(ticks=np.linspace(0, 360, 5), fontsize=font_size0)

	save(f'Hart_{case}_elastic_twist', presentation, pad=0.01)

	blade_flapping_array = res['flapping']

	plt.figure()
	plt.plot(blade_twist_azimuth, blade_flapping_array*(180.0/math.pi), 'b', linewidth=1.0)
	plt.plot(FLAPPING_AZIMUTH[case], FLAPPING_ANGLE[case]*(180.0/math.pi), 'r*', linewidth=1.0, markersize=10)
	if case == "BL":
		plt.ylabel(r'$\beta$ [$^\circ$]', fontsize=font_size0)
		plt.legend(['Fit', 'Measured'], ncol=2, frameon=False, fancybox=False, fontsize=font_size0)
		plt.yticks(fontsize=font_size0)
	else:
		plt.yticks(ticks = [], fontsize=font_size0)
	plt.xlim([0, 360])
	plt.ylim([-1.6, 0.8])
	plt.xlabel(r'$\psi$ [$^\circ$]', fontsize=font_size0)
	plt.xticks(ticks=np.linspace(0, 360, 5), fontsize=font_size0)
	plt.gca().set_aspect(120)
	save(f'Hart_{case}_flap', presentation, pad=0.01)


# ---------------------------------------------------------------- driver

def parse_groups(text):
	groups = [g.strip() for g in text.split(",") if g.strip()]
	unknown = [g for g in groups if g not in GROUPS]
	if unknown:
		raise argparse.ArgumentTypeError(f"unknown plot group {', '.join(unknown)}; choose from {', '.join(GROUPS)}")
	return groups


def main():
	global OUT_DIR, DATA_DIR, IMAGES_DIR

	parser = argparse.ArgumentParser("plot_hart", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument("run_dir", help="directory searched for <case>/results.mat and <case>/acoustics/full_system")
	parser.add_argument("--cases", nargs="+", default=list(hart_data.CASES), choices=list(hart_data.CASES))
	parser.add_argument("--out", default=".", help="directory for the figures (default: the current directory)")
	parser.add_argument("--data", help="directory of the HART-II measurements (default: $HART2_DATA, else data/ next to this script)")
	parser.add_argument("--images", help="directory of the other groups' published results, for the overlay figures")
	parser.add_argument("-p", action="store_true", help="plot for presentation", default=False, required=False)
	parser.add_argument("--plots", type=parse_groups, default=list(GROUPS),
		help=f"comma-separated plot groups, from {','.join(GROUPS)} (default: all whose inputs exist)")
	args = parser.parse_args()

	OUT_DIR = args.out
	DATA_DIR = args.data
	IMAGES_DIR = args.images
	os.makedirs(OUT_DIR, exist_ok=True)

	if not args.p:
		if TIMES:
			matplotlib.rcParams['font.family'] = 'serif'
			matplotlib.rcParams['font.serif'] = TIMES
			matplotlib.rcParams['mathtext.fontset'] = 'stix'
	elif ARIAL:
		matplotlib.rcParams['font.family'] = 'sans-serif'
		matplotlib.rcParams['font.sans-serif'] = ARIAL

	if args.images and not os.path.isdir(args.images):
		print(f"--images {args.images} is not a directory")
	elif "contours" in args.plots and not args.images:
		print("no --images DIR: skipping the overlays of other groups' results (Hart_<case>_all, Hart_BL_cfd, Hart_BL_charm)")

	for case in args.cases:
		print(f"\n== {case} ==")
		results_path = find_results(args.run_dir, case)
		full_system = find_full_system(args.run_dir, case)
		res = load_results(results_path) if results_path else None
		if res is None:
			print(f"{case}: no results.mat under {args.run_dir}; skipping the airloads, wake and controls groups")
		if full_system is None:
			print(f"{case}: no acoustics/full_system under {args.run_dir}; skipping the contours and spectra groups")
		else:
			print(f"{case}: acoustics in {full_system}")

		if "contours" in args.plots and full_system:
			if data_file(f"{case.lower()}-contour-meas.tec") is None:
				print(f"{case}: skipping contours: {case.lower()}-contour-meas.tec is not in {hart_data.data_dir(args.data)} (see hart_data.py)")
			else:
				plot_acoustic_contours(case, full_system, args.p)
				if args.images and os.path.isdir(args.images):
					plot_acoustic_contours_all(case, full_system, args.p)
					if case == "BL":
						plot_acoustic_contours_cfd(case, full_system, args.p)
						plot_acoustic_contours_charm(case, full_system, args.p)

		if "airloads" in args.plots and res:
			if "loading" not in res:
				print(f"{case}: skipping airloads: results.mat has no span_element_loading (run with spanwise_time_series: [0.87])")
			elif data_file(f"CnM2_{case}_ca.tec") is None:
				print(f"{case}: skipping airloads: CnM2_{case}_ca.tec is not in {hart_data.data_dir(args.data)} (see hart_data.py)")
			else:
				plot_blade_normal_pressures(case, args.p, res)

		if "wake" in args.plots and res:
			missing = [name for name in (f"dnw_adv_{case.lower()}53.tec", f"dnw_ret_{case.lower()}53.tec") if data_file(name) is None]
			if "wake_element_trajectory" not in res:
				print(f"{case}: skipping wake: results.mat has no wake_element_trajectory (run with element_trajectories)")
			elif missing:
				print(f"{case}: skipping wake: {', '.join(missing)} not in {hart_data.data_dir(args.data)} (see hart_data.py)")
			else:
				plot_wake_trajectory(case, args.p, res)

		if "controls" in args.plots and res:
			if "elastic_twist" not in res:
				print(f"{case}: skipping controls: results.mat has no blade twist histories")
			else:
				plot_blade_twist(case, args.p, res)

		if "spectra" in args.plots:
			omega = abs(res["omega"]) if res else HART_OMEGA
			for side in ("adv", "ret"):
				name = MIC_FILES[case][side][0]
				if full_system is None:
					pass
				elif data_file(name) is None:
					print(f"{case}: skipping the {side} spectrum: microphone file {name} is not in {hart_data.data_dir(args.data)} (see hart_data.py)")
				else:
					plot_spectrum(case, full_system, side, args.p, omega)


if __name__ == "__main__":
	main()
