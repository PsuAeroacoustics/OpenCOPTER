#!/usr/bin/env python3
"""The NASA Langley ROBIN fuselage as source panels, for oc_fly.

The body and pylon are the analytic super-ellipse sections of Mineck and
Gorton, NASA/TM-2000-210286 (appendix), with the corrections of Hillier, Stock
and Gharakhani, AIAA J. 59(10), 2021 (Tables 1-2), without which the published
coefficients do not give a closed shape: a negative C4 in the nose and the front
of the pylon, the constant sections written as constants, and C7 = C8 = 1 for the
tail boom's exponent. The pylon is the one of the 2-m rotor test-system model
of TM-2000-210286, not the larger one of Freeman and Mineck, TM-80051.

Each quantity F of a section (height H, width W, centre height Z0 and exponent
N, over the half length l) is

	F = C6 + C7 [C1 + C2 ((x/l + C3)/C4)^C5]^(1/C8)

and the section is |2y/W|^N + |2(z - Z0)/H|^N = 1. Where the pylon stands on the
body each ring is the outer edge of the two, found along rays from the body's
section centre.

The panels are written in oc_fly's aircraft axes, in metres from the rotor hub:
x aft, y to starboard (the advancing side of the counter-clockwise rotor), z up.
The hub of the test is at (0.696, 0.051, 0.322) l in the body's axes, 2 in to
starboard of the centreline, and the body was yawed 1.2 deg nose left. With
--pitch the body is pitched nose up about the hub, so that with the flight
condition's aoa of minus that angle (the shaft tilted forward) the body is
level in the tunnel, as it was tested.

	python3 robin_body.py robin_body.obj [--pitch 3] [--stations 60] [--around 36]
"""
import argparse
import math

import numpy as np

# Half length of the 2-m model, m (78.70 in long).
HALF_LENGTH = 39.35*0.0254
HUB = np.array([0.696, 0.051, 0.322])	# over the half length
YAW_DEG = 1.2	# nose to port

# (x start, x end, {F: (C1..C8) or a constant})
BODY = [
	(0.0, 0.4, {
		'H': (1, -1, -0.4, -0.4, 1.8, 0, 0.25, 1.8),
		'W': (1, -1, -0.4, -0.4, 2.0, 0, 0.25, 2.0),
		'Z0': (1, -1, -0.4, -0.4, 1.8, -0.08, 0.08, 1.8),
		'N': (2, 3, 0, 0.4, 1, 0, 1, 1)}),
	(0.4, 0.8, {'H': 0.25, 'W': 0.25, 'Z0': 0.0, 'N': 5.0}),
	(0.8, 1.9, {
		'H': (1, -1, -0.8, 1.1, 1.5, 0.05, 0.2, 0.6),
		'W': (1, -1, -0.8, 1.1, 1.5, 0.05, 0.2, 0.6),
		'Z0': (1, -1, -0.8, 1.1, 1.5, 0.04, -0.04, 0.6),
		'N': (5, -3, -0.8, 1.1, 1, 0, 1, 1)}),
	(1.9, 2.0, {
		'H': (1, -1, -1.9, 0.1, 2, 0, 0.05, 2),
		'W': (1, -1, -1.9, 0.1, 2, 0, 0.05, 2),
		'Z0': 0.04, 'N': 2.0}),
]
PYLON = [
	(0.4, 0.8, {
		'H': (1, -1, -0.8, -0.4, 3, 0, 0.145, 3),
		'W': (1, -1, -0.8, -0.4, 3, 0, 0.166, 3),
		'Z0': 0.125, 'N': 5.0}),
	(0.8, 1.018, {
		'H': (1, -1, -0.8, 0.218, 2, 0, 0.145, 2),
		'W': (1, -1, -0.8, 0.218, 2, 0, 0.166, 2),
		'Z0': (1, -1, -0.8, 1.1, 1.5, 0.065, 0.06, 0.6),
		'N': 5.0}),
]


def _value(c, x):
	if not isinstance(c, tuple):
		return float(c)
	c1, c2, c3, c4, c5, c6, c7, c8 = c
	inner = c1 + c2*((x + c3)/c4)**c5
	return c6 + c7*max(inner, 0.0)**(1.0/c8)


def section(table, x):
	"""(H, W, Z0, N) at x/l, or None outside the table."""
	for start, end, f in table:
		if start <= x <= end:
			return tuple(_value(f[k], x) for k in ('H', 'W', 'Z0', 'N'))
	return None


def _inside(s, y, z):
	h, w, z0, n = s
	if h <= 0 or w <= 0:
		return False
	return abs(2*y/w)**n + abs(2*(z - z0)/h)**n <= 1.0


def ring(x, around):
	"""Points of the section at x/l, over l, from the top (phi = 0) round to starboard."""
	body = section(BODY, x)
	pylon = section(PYLON, x)
	h, w, z0, n = body
	points = []
	for phi in np.linspace(0.0, 2*math.pi, around, endpoint = False):
		s, c = math.sin(phi), math.cos(phi)
		denominator = (abs(0.5*h*s)**n + abs(0.5*w*c)**n)**(1.0/n)
		r = 0.25*h*w/denominator if denominator > 0 else 0.0
		if pylon is not None and _inside(pylon, (r + 1e-9)*s, z0 + (r + 1e-9)*c):
			# Out along the ray to the pylon's edge.
			lo, hi = r, 1.0
			for _ in range(60):
				mid = 0.5*(lo + hi)
				if _inside(pylon, mid*s, z0 + mid*c):
					lo = mid
				else:
					hi = mid
			r = lo
		points.append((x, r*s, z0 + r*c))
	return np.array(points)


def surface(stations, around):
	"""Panels x 4 corners x 3, over l, in the body's axes, outward normals."""
	# Cosine spacing packs the stations at the nose and the tail.
	xs = 1.0 - np.cos(np.linspace(0.0, math.pi, stations))
	# And more where the pylon starts and ends, which it does over a few
	# hundredths of l.
	xs = np.unique(np.concatenate([xs, np.linspace(0.38, 0.48, 11), np.linspace(0.94, 1.018, 14)]))
	rings = [ring(x, around) for x in xs]
	panels = []
	for a, b in zip(rings[:-1], rings[1:]):
		for j in range(around):
			k = (j + 1) % around
			panels.append([a[j], b[j], b[k], a[k]])
	panels = np.array(panels)
	# Drop the panels of no area at the closed nose and tail.
	twice_area = np.cross(panels[:, 2] - panels[:, 0], panels[:, 3] - panels[:, 1])
	panels = panels[np.linalg.norm(twice_area, axis = 1) > 1e-12]
	# Outward normals: the divergence theorem gives a positive volume.
	twice_area = np.cross(panels[:, 2] - panels[:, 0], panels[:, 3] - panels[:, 1])
	volume = np.sum(np.einsum('ij,ij->i', panels.mean(axis = 1), 0.5*twice_area))/3.0
	if volume < 0:
		panels = panels[:, ::-1]
	return panels


def to_aircraft(panels, pitch_deg):
	"""Over l in the body's axes to metres from the hub in the aircraft's axes."""
	p = (panels - HUB)*HALF_LENGTH
	yaw = math.radians(YAW_DEG)	# about z; positive takes the nose (-x) to port (-y)
	rz = np.array([[math.cos(yaw), -math.sin(yaw), 0], [math.sin(yaw), math.cos(yaw), 0], [0, 0, 1]])
	pitch = math.radians(pitch_deg)	# about y; positive takes the nose (-x) up
	ry = np.array([[math.cos(pitch), 0, math.sin(pitch)], [0, 1, 0], [-math.sin(pitch), 0, math.cos(pitch)]])
	return p@rz.T@ry.T


def write_obj(filename, panels, header):
	points, index = np.unique(np.round(panels.reshape(-1, 3), 10), axis = 0, return_inverse = True)
	index = index.reshape(-1, 4)
	with open(filename, 'w') as f:
		f.write(f'# {header}\n')
		for p in points:
			f.write(f'v {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n')
		for face in index:
			corners = list(dict.fromkeys(int(i) + 1 for i in face))
			f.write('f ' + ' '.join(map(str, corners)) + '\n')


def main():
	ap = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
	ap.add_argument('out')
	ap.add_argument('--pitch', type = float, default = 3.0, help = 'body nose up from the shaft normal, deg (the shaft tilt forward)')
	ap.add_argument('--stations', type = int, default = 60)
	ap.add_argument('--around', type = int, default = 36)
	a = ap.parse_args()
	panels = surface(a.stations, a.around)
	write_obj(a.out, to_aircraft(panels, a.pitch),
		f'ROBIN body and pylon (TM-2000-210286, corrected), m from the rotor hub: x aft, y starboard, z up; '
		f'body pitched {a.pitch:g} deg nose up and yawed {YAW_DEG:g} deg nose left. Made by robin_body.py.')
	print(f'{len(panels)} panels')


if __name__ == '__main__':
	main()
