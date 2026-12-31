#!/usr/bin/env python3
"""The panels of the bodies in an OpenVSP model, for a flight condition's "fuselage".

	vsp_surface.py MODEL.vsp3 PANELS.obj [--components NAME ...]

writes them to an obj file, which then works on computers without OpenVSP. This
needs OpenVSP's Python module, openvsp.
"""
import argparse

import numpy as np

# Types of component that are bodies. The others are lifting surfaces, rotors and
# hinges, which OpenCOPTER models in other ways, or have no surface of their own.
BODIES = {"fuselage", "pod", "stack", "ellipsoid", "bodyofrevolution"}

def read_vsp(filename, components = None):
	"""Corners of the panels, panels x 4 x 3, counter-clockwise seen from outside.

	The panels are the components' own tessellation in OpenVSP (Num_U and Num_W),
	with their symmetric copies. Where bodies intersect, they are joined into one
	surface by OpenVSP's CompGeom instead, in its triangles, joined in pairs into
	quadrilaterals where they are nearly flat. components names the ones to read; without
	it they are all the bodies in the model.
	"""
	try:
		import openvsp
	except ImportError as error:
		raise ImportError(f"{filename}: reading OpenVSP bodies needs OpenVSP's Python module, openvsp ({error}). "
			"Without it, use an obj file that vsp_surface.py made where it is installed") from error

	# ReadVSPFile only reports a missing file to OpenVSP's own list of errors.
	with open(filename):
		pass
	openvsp.ClearVSPModel()
	openvsp.ReadVSPFile(filename)
	openvsp.Update()
	found = [(openvsp.GetGeomName(geom), openvsp.GetGeomTypeName(geom), geom) for geom in openvsp.FindGeoms()]
	if components is None:
		chosen = [geom for geom in found if geom[1].lower() in BODIES]
	else:
		missing = sorted(set(components) - {name for name, _, _ in found})
		if missing:
			raise ValueError(f"{filename} has no component {', '.join(missing)}; it has {', '.join(name for name, _, _ in found)}")
		chosen = [geom for geom in found if geom[0] in components]
	if not chosen:
		raise ValueError(f"{filename} has no bodies; it has {', '.join(f'{name} ({kind})' for name, kind, _ in found) or 'no components'}")

	surfaces = []
	for name, _, geom in chosen:
		for surface in range(openvsp.GetTotalNumSurfs(geom)):
			u, w = (np.asarray(values) for values in openvsp.GetUWTess01(geom, surface))
			points = openvsp.CompVecPnt01(geom, surface, np.repeat(u, len(w)).tolist(), np.tile(w, len(u)).tolist())
			grid = np.array([[p.x(), p.y(), p.z()] for p in points]).reshape(len(u), len(w), 3)
			label = name if surface == 0 else f"{name}'s copy {surface}"
			surfaces.append((label, _panels(grid, f"{filename}, {label}")))
	if not _intersecting(surfaces):
		return np.concatenate([corners for _, corners in surfaces])
	return _union(openvsp, [geom for _, _, geom in chosen], filename)

def _union(openvsp, geoms, filename):
	"""The outer surface of bodies that intersect, from OpenVSP's CompGeom, in triangles joined into quadrilaterals where they can be."""
	import os
	import tempfile

	group = openvsp.SET_FIRST_USER
	for geom in openvsp.FindGeoms():
		openvsp.SetSetFlag(geom, group, geom in geoms)
	mesh = openvsp.ComputeCompGeom(group, False, 0)
	if not mesh:
		raise ValueError(f"{filename}: OpenVSP could not join the bodies that intersect")
	for geom in openvsp.FindGeoms():
		openvsp.SetSetFlag(geom, group, geom == mesh)
	with tempfile.TemporaryDirectory() as folder:
		stl = os.path.join(folder, "union.stl")
		openvsp.ExportFile(stl, group, openvsp.EXPORT_STL)
		with open(stl) as lines:
			triangles = np.array([[float(x) for x in line.split()[1:4]] for line in lines if line.lstrip().startswith("vertex")]).reshape(-1, 3, 3)
	size = np.ptp(triangles.reshape(-1, 3), axis = 0).max()
	corners = _quadrilaterals(triangles, size)
	if not _closed(corners, size):
		raise ValueError(f"{filename}: the joined bodies are not a closed surface")
	return corners

def _quadrilaterals(triangles, size, flat = np.radians(10.0)):
	"""Pairs of triangles that share a side, are convex together and bend by less than flat become quadrilaterals.

	A pair is joined across the longer side of the two first, which is how a
	tessellation's quadrilaterals were cut. The panels of a tessellation bend
	too, by a few degrees on a curved body.
	"""
	keys = [tuple(k) for k in np.round(triangles.reshape(-1, 3)/(1e-7*size)).astype(np.int64)]
	ids = {}
	corner = np.array([ids.setdefault(k, len(ids)) for k in keys]).reshape(-1, 3)
	normal = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
	normal /= np.linalg.norm(normal, axis = 1)[:, None]
	side_of = {}
	for t, (a, b, c) in enumerate(corner):
		for k, (p, q) in enumerate(((a, b), (b, c), (c, a))):
			side_of[(p, q)] = (t, k)
	pairs = []
	for (p, q), (t, k) in side_of.items():
		other = side_of.get((q, p))
		if other is None or other[0] < t:
			continue
		u = other[0]
		if np.dot(normal[t], normal[u]) < np.cos(flat):
			continue
		# t is (p, q, r) from side k: the quadrilateral is r, p, s, q.
		r = triangles[t, (k + 2)%3]
		s = triangles[u, (other[1] + 2)%3]
		P, Q = triangles[t, k], triangles[t, (k + 1)%3]
		n = normal[t] + normal[u]
		convex = (np.dot(n, np.cross(s - r, P - r)) < 0) != (np.dot(n, np.cross(s - r, Q - r)) < 0) and \
			(np.dot(n, np.cross(Q - P, r - P)) < 0) != (np.dot(n, np.cross(Q - P, s - P)) < 0)
		if convex:
			pairs.append((-np.linalg.norm(Q - P), t, u, k, other[1]))
	used = np.zeros(len(triangles), bool)
	quads = []
	for _, t, u, k, l in sorted(pairs):
		if used[t] or used[u]:
			continue
		used[t] = used[u] = True
		quads.append([triangles[t, (k + 2)%3], triangles[t, k], triangles[u, (l + 2)%3], triangles[t, (k + 1)%3]])
	single = triangles[~used]
	quads += list(np.concatenate([single, single[:, 2:3]], axis = 1))
	return np.array(quads)

def _panels(grid, label):
	"""Quadrilaterals of a closed surface from its grid of points, without the ones that have no area."""
	size = np.ptp(grid.reshape(-1, 3), axis = 0).max()
	quads = np.stack([grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:]], axis = 2).reshape(-1, 4, 3)
	twice_area = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1])
	# A side without length, at a nose or a tail, leaves a triangle. Two leave nothing.
	across = np.linalg.norm(quads - quads[:, [2, 3, 0, 1]], axis = 2).max(axis = 1)
	keep = np.linalg.norm(twice_area, axis = 1) > np.maximum(1e-6*across**2, 1e-12*size**2)
	quads, twice_area = quads[keep], twice_area[keep]
	if len(quads) == 0 or not _closed(quads, size):
		raise ValueError(f"{label} is not a closed surface: give it end caps in OpenVSP")
	# A symmetric copy is inside out.
	volume = np.einsum("ij,ij", quads.mean(axis = 1) - grid.reshape(-1, 3).mean(axis = 0), twice_area)
	return quads if volume > 0 else quads[:, ::-1]

def _closed(quads, size):
	"""Whether each side of a panel is a side of one other panel, run the other way."""
	keys = np.round(quads/(1e-7*size)).astype(np.int64)
	sides = np.stack([keys, np.roll(keys, -1, axis = 1)], axis = 2).reshape(-1, 2, 3)
	sides = sides[(sides[:, 0] != sides[:, 1]).any(axis = 1)]
	forward = {tuple(side.ravel()) for side in sides}
	return len(forward) == len(sides) and all(tuple(side[::-1].ravel()) in forward for side in sides)

def _solid_angle(points, quads):
	"""Solid angle of a closed surface at each point, over 4 pi: 1 inside and 0 outside."""
	total = np.zeros(len(points))
	for triangle in ([0, 1, 2], [0, 2, 3]):
		# van Oosterom and Strackee (1983)
		a, b, c = (quads[None, :, k] - points[:, None] for k in triangle)
		la, lb, lc = (np.linalg.norm(side, axis = 2) for side in (a, b, c))
		top = np.einsum("ijk,ijk->ij", a, np.cross(b, c))
		bottom = la*lb*lc + (a*b).sum(axis = 2)*lc + (b*c).sum(axis = 2)*la + (c*a).sum(axis = 2)*lb
		total += 2.0*np.arctan2(top, bottom).sum(axis = 1)
	return total/(4.0*np.pi)

def _intersecting(surfaces):
	"""Whether a panel of one body has its centre or a corner inside another."""
	for i, (_, quads) in enumerate(surfaces):
		points = np.concatenate([quads.mean(axis = 1), np.unique(quads.reshape(-1, 3), axis = 0)])
		for j, (_, other) in enumerate(surfaces):
			if i != j and any((_solid_angle(some, other) > 0.9).any() for some in np.array_split(points, len(points)//200 + 1)):
				return True
	return False

def write_obj(filename, corners, title):
	"""Write panels, panels x 4 x 3, to an obj file. Corners within 1e-6 m of each other become one."""
	points, index = np.unique(np.round(np.asarray(corners).reshape(-1, 3), 6) + 0.0, axis = 0, return_inverse = True)
	with open(filename, "w") as obj:
		obj.write(f"# {title}\n")
		for point in points:
			obj.write("v " + " ".join(f"{x:.6f}" for x in point) + "\n")
		for face in index.reshape(-1, 4).tolist():
			obj.write("f " + " ".join(str(v + 1) for v in dict.fromkeys(face)) + "\n")

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description = "Write the panels of the bodies in an OpenVSP model to an obj file.")
	parser.add_argument("model", help = "the vsp3 file")
	parser.add_argument("panels", help = "the obj file to write")
	parser.add_argument("--components", nargs = "+", metavar = "NAME", help = "the components to use (default: every body)")
	args = parser.parse_args()
	corners = read_vsp(args.model, args.components)
	write_obj(args.panels, corners, f"{args.model.split('/')[-1]}, made by vsp_surface.py")
	print(f"{args.panels}: {len(corners)} panels")
