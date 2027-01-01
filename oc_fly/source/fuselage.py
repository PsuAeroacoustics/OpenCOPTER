"""The fuselage of a flight condition: its surface, its pressures and their ParaView files."""

import base64
from os import path

import numpy as np

from libopencopter import Vec3
from vsp_surface import read_vsp

# Degrees of the fastest rotor between updates of the fuselage's flow before the saved revolutions.
UPDATE_ANGLE = 5.0

def read_obj(filename):
	"""Corners of the panels in a Wavefront obj file of triangles and quadrilaterals, panels x 4 x 3."""
	vertices, faces = [], []
	with open(filename) as obj:
		for number, line in enumerate(obj, 1):
			words = line.split()
			if not words or words[0] not in ("v", "f"):
				continue
			if words[0] == "v":
				vertices.append([float(word) for word in words[1:4]])
				continue
			corners = [int(word.split("/")[0]) for word in words[1:]]
			if len(corners) not in (3, 4):
				raise ValueError(f"{filename}, line {number}: a face of {len(corners)} corners; only triangles and quadrilaterals work")
			# Negative numbers count back from the latest vertex.
			corners = [c - 1 if c > 0 else len(vertices) + c for c in corners]
			if min(corners) < 0 or max(corners) >= len(vertices):
				raise ValueError(f"{filename}, line {number}: no such vertex")
			faces.append(corners if len(corners) == 4 else corners + corners[-1:])
	if not faces:
		raise ValueError(f"{filename} has no faces")
	return np.asarray(vertices)[np.asarray(faces)]

class Fuselage:
	"""The surface of a fuselage, in the aircraft's frame, and the pressures on it in the saved steps."""

	def __init__(self, corners, update_angle, speed):
		self.corners = corners
		self.update_angle = update_angle
		self.speed = speed
		twice_area = np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 1])
		self.area = 0.5*np.linalg.norm(twice_area, axis = 1)
		self.normal = 0.5*twice_area/self.area[:, None]
		self.center = corners.mean(axis = 1)
		self.pressure = []	# less that far upstream, over density, m^2/s^2
		self.velocity = []
		self.rotor_azimuth = []	# of each rotor's first blade, rad, 0 downstream
		self.vtu_steps = {}	# number of the file -> saved step

	def save(self, state, rotor_azimuth, vtu_step = None):
		"""Keep the pressures of this step, and write them to a ParaView file at the end if it has a number."""
		if vtu_step is not None:
			self.vtu_steps[vtu_step] = len(self.pressure)
		self.rotor_azimuth.append(rotor_azimuth)
		self.pressure.append(np.asarray(state.fuselage_pressures(), dtype = np.float32))
		self.velocity.append(np.asarray(state.fuselage_velocities(), dtype = np.float32).reshape(-1, 3))

	def pressure_coefficients(self):
		"""Steps x panels. Over the freestream's dynamic pressure; NaN in still air."""
		pressure = np.asarray(self.pressure)
		return 2.0*pressure/self.speed**2 if self.speed > 0 else np.full_like(pressure, np.nan)

	def forces(self, density):
		"""Force of the pressure on the fuselage, N, steps x 3, in the aircraft's frame."""
		return -density*np.asarray(self.pressure, dtype = float)@(self.normal*self.area[:, None])

	def write_vtp(self, base, frame):
		"""One file for each numbered step, with the same numbers as the rotor and wake files."""
		if not self.vtu_steps:
			return
		turn, offset = _global_to_local(frame)
		points, index = np.unique(np.round(self.corners.reshape(-1, 3), 9), axis = 0, return_inverse = True)
		points = (points - offset)@turn
		polygons = [list(dict.fromkeys(face)) for face in index.reshape(-1, 4).tolist()]
		head = (f'<Points>{_array("Points", points, 3)}</Points><Polys>'
			f'{_array("connectivity", np.concatenate(polygons), 1, "Int32")}'
			f'{_array("offsets", np.cumsum([len(p) for p in polygons]), 1, "Int32")}</Polys>')

		saved = list(self.vtu_steps.values())
		if self.speed > 0:
			name, values = "Cp", self.pressure_coefficients()[saved]
		else:
			name, values = "p_over_rho", np.asarray(self.pressure)[saved]
		mean = values.mean(axis = 0)
		for value, (number, step) in zip(values, self.vtu_steps.items()):
			with open(f"{base}_{number}.vtp", "w") as vtp:
				vtp.write('<?xml version="1.0"?>\n<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian" header_type="UInt32"><PolyData>'
					f'<Piece NumberOfPoints="{len(points)}" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="{len(polygons)}">'
					f'{head}<CellData Scalars="{name}">{_array(name, value)}{_array(name + "_mean", mean)}{_array(name + "_fluctuation", value - mean)}'
					f'{_array("velocity", self.velocity[step]@turn, 3)}</CellData></Piece></PolyData></VTKFile>\n')

def _global_to_local(frame):
	"""The matrix and the offset that take a global point to the frame's axes."""
	def local(point):
		p = frame.global_to_local(Vec3(point))
		return np.array([p[k] for k in range(3)])
	offset = local([0.0, 0.0, 0.0])
	return np.column_stack([local(axis) - offset for axis in np.eye(3).tolist()]), offset

def _array(name, values, components = 1, kind = "Float32"):
	data = np.ascontiguousarray(values, dtype = {"Float32": "<f4", "Int32": "<i4"}[kind]).tobytes()
	encoded = base64.b64encode(np.uint32(len(data)).astype("<u4").tobytes() + data).decode()
	return f'<DataArray type="{kind}" Name="{name}" NumberOfComponents="{components}" format="binary">{encoded}</DataArray>\n'

def set_fuselage(aircraft_state, aircraft, flight_condition, geom_directory, log_file):
	"""Put the flight condition's "fuselage", if it has one, in the flow, and return it.

	The axes of its surface file are the aircraft's: x aft, y to the advancing side
	of a counter-clockwise rotor, z up, turned by aoa, in m.
	"""
	settings = flight_condition.get("fuselage")
	if settings is None:
		return None
	unknown = set(settings) - {"surface", "components", "origin", "update_angle"}
	if unknown:
		raise ValueError(f"fuselage: unknown settings {sorted(unknown)}")
	if "surface" not in settings:
		raise ValueError("fuselage needs a surface, the name of an obj or a vsp3 file")
	update_angle = float(settings.get("update_angle", UPDATE_ANGLE))
	if not 0 < update_angle < float("inf"):
		raise ValueError("fuselage: update_angle must be positive")

	filename = path.join(geom_directory, settings["surface"])
	if not path.exists(filename):
		filename = settings["surface"]
	if filename.lower().endswith(".vsp3"):
		corners = read_vsp(filename, settings.get("components"))
	elif "components" in settings:
		raise ValueError("fuselage: components is only for a vsp3 file")
	else:
		corners = read_obj(filename)
	corners = corners + np.asarray(settings.get("origin", [0.0, 0.0, 0.0]), dtype = float)
	aircraft_state.set_fuselage(aircraft.root_frame, corners.ravel().tolist())
	log_file.write(f"Fuselage of {len(corners)} panels from {settings['surface']}\n")
	return Fuselage(corners, update_angle, abs(float(flight_condition["V_inf"])))
