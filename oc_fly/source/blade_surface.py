"""The shape of the blades, for drawing them. The aerodynamics does not use it."""

from os import path
import math

import numpy as np

from libopencopter import get_r

# Chordwise positions around a section, 0 at the leading edge: from the trailing
# edge over the upper surface and back along the lower one, closer together at
# both edges.
SURFACE_POINTS = 25
SURFACE_X = 0.5*(1.0 - np.cos(np.linspace(0.0, math.pi, SURFACE_POINTS)))
CONTOUR_X = np.concatenate((SURFACE_X[::-1], SURFACE_X[1:]))

def read_selig(filename):
	"""The x and y columns of a Selig-format airfoil file."""
	points = []
	with open(filename) as coordinate_file:
		for line in coordinate_file:
			try:
				x, y = map(float, line.split())
			except ValueError:
				continue
			points.append((x, y))
	if len(points) < 3 or points[0][0] < 0.5:
		raise ValueError(f"{filename} is not a Selig-format airfoil file")
	return np.transpose(points)

def naca4(digits, thickness = None):
	"""A NACA 4-digit section at the points of CONTOUR_X, with another thickness if one is given."""
	camber = 0.01*int(digits[0])
	crest = 0.1*int(digits[1])
	if thickness is None:
		thickness = 0.01*int(digits[2:])
	x = SURFACE_X
	half = 5.0*thickness*(0.2969*np.sqrt(x) - 0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1015*x**4)
	line = np.zeros_like(x)
	if camber > 0.0 and crest > 0.0:
		line = np.where(
			x < crest,
			camber/crest**2*(2.0*crest*x - x**2),
			camber/(1.0 - crest)**2*(1.0 - 2.0*crest + 2.0*crest*x - x**2)
		)
	return np.concatenate(((line + half)[::-1], (line - half)[1:]))

def section_contour(airfoil_desc, geom_directory):
	"""Heights of an airfoil's surface over the chord at CONTOUR_X.

	The shape is the airfoil's 'coordinates' file or its 'naca' 4-digit code. An
	airfoil with neither, such as a C81 deck, is drawn as a NACA 00xx of its
	'thickness'. Either key can be added to such an airfoil to draw its shape.
	"""
	if 'coordinates' in airfoil_desc:
		filename = path.join(geom_directory, airfoil_desc['coordinates'])
		x, y = read_selig(filename if path.exists(filename) else airfoil_desc['coordinates'])
		nose = int(np.argmin(x))
		# interp needs x to rise.
		upper = np.interp(SURFACE_X, x[nose::-1], y[nose::-1])
		lower = np.interp(SURFACE_X, x[nose:], y[nose:])
		return np.concatenate((upper[::-1], lower[1:]))

	if 'naca' in airfoil_desc:
		return naca4(str(airfoil_desc['naca']).upper().replace("NACA", "").strip())

	return naca4("0012", airfoil_desc.get('thickness', 0.12))

def rotor_contours(rotor, component_dict, geom_directory):
	"""Heights of the blade surfaces of a rotor, as build_base_vtu_rotor_surface takes them."""
	heights = []
	for blade in rotor.blades:
		airfoils = component_dict.get(blade.frame.name, {}).get("airfoils") or [{}]
		contours = [section_contour(airfoil, geom_directory) for airfoil in airfoils]
		ends = [airfoil.get("extent", [0.0, 1.0])[1] for airfoil in airfoils]
		for r in get_r(blade):
			# The first airfoil that reaches this far out, or else the last one.
			heights.append(contours[min(np.searchsorted(ends, r), len(ends) - 1)])
	return np.concatenate(heights).tolist()
