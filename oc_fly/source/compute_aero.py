
import sys
import os

sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}../../dependencies/OpenCOPTER')
sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}../../dependencies/wopwopd')

from copy import deepcopy
from libopencopter import *
from libwopwopd import *
import wopwop_input_files_generator
import simulate_aircraft
from fuselage import set_fuselage
from simulated_vehicle import SimulatedVehicle
import numpy as np
import math
import scipy.io
from scipy.interpolate import interp1d

def derivative(f, x0, dx=1.0):
	"""Central first difference, as scipy.misc.derivative(f, x0, dx) computed (removed in SciPy 1.12)."""
	return (f(x0 + dx) - f(x0 - dx))/(2.0*dx)
import numpy as np
from multiprocessing import Queue
from traceback import print_exception
from os import path, makedirs

def static_motion(angle, vec, frame, rotor_inputs, r_idx):
	frame.set_rotation(vec, angle)

def fourier_motion(a: list[float], b: list[float], dt: float, frame: Frame, motion_axis: Vec3, azimuth_offset: float, rotor_inputs, _r_idx):
	h, _ = simulate_aircraft.fourier_series(a, b, 1.0, rotor_inputs[_r_idx].azimuth + azimuth_offset)

	frame.set_rotation(motion_axis, h)

def constant_motion(omega: float, dt: float, frame: Frame, motion_axis: Vec3, rotor_inputs, _r_idx):
	frame.set_rotation(motion_axis, rotor_inputs[_r_idx].azimuth)

# Standard drag-divergence constants (fitted to rotor profile-power data) and
# the transonic tip relief calibrated with them, from the library
# (CompressibleDragModel.standard and TipRelief.standard).
STANDARD_DRAG_DIVERGENCE = dict(zip(("m_dd0", "k_alpha", "k_dd", "m_dd_floor"), standard_drag_divergence()))
STANDARD_TIP_RELIEF = dict(zip(("dmach", "chords"), standard_tip_relief()))

def _resolve_input_path(filename, geom_directory):
	"""Resolve a file named in a geometry file: relative to the geometry file's directory first, then as given."""
	candidate = path.join(geom_directory, filename)
	return candidate if path.exists(candidate) else filename

def _create_neuralfoil(airfoil_desc, geom_directory):
	"""Build a NeuralFoil section model from an airfoil description.

	The section comes from 'coordinates' (a Selig-format file) or 'naca'
	(a 4-digit code). Optional keys: model_size, n_crit, xtr (both surfaces),
	xtr_upper, xtr_lower, reference_reynolds, table_alpha_step_deg,
	table_n_re.
	"""
	if not neuralfoil_available():
		raise RuntimeError("Airfoil type 'neuralfoil' needs an OpenCOPTER build with libNeuralFoil.")

	xtr = airfoil_desc.get('xtr', 1.0)
	options = dict(
		model_size = airfoil_desc.get('model_size', 'xlarge'),
		reference_reynolds = float(airfoil_desc.get('reference_reynolds', 1.0e6)),
		n_crit = float(airfoil_desc.get('n_crit', 9.0)),
		xtr_upper = float(airfoil_desc.get('xtr_upper', xtr)),
		xtr_lower = float(airfoil_desc.get('xtr_lower', xtr)),
		table_alpha_step_deg = float(airfoil_desc.get('table_alpha_step_deg', 0.1)),
		table_n_re = int(airfoil_desc.get('table_n_re', 48))
	)

	if ('coordinates' in airfoil_desc) == ('naca' in airfoil_desc):
		raise ValueError("A 'neuralfoil' airfoil needs exactly one of 'coordinates' (a Selig file) or 'naca' (a 4-digit code).")

	if 'coordinates' in airfoil_desc:
		return create_neuralfoil_from_selig_file(_resolve_input_path(airfoil_desc['coordinates'], geom_directory), **options)

	return create_neuralfoil_naca4(str(airfoil_desc['naca']), **options)

def _apply_compressibility(airfoil, airfoil_desc):
	"""Wrap a section model in the compressibility corrections its description asks for.

	'compressibility' is either "prandtl_glauert_drag_divergence" (both
	corrections, with the standard drag-divergence constants) or an object with
	the keys prandtl_glauert (bool), reference_mach, stall_taper_deg and
	drag_divergence (true for the standard constants, false, or an object with
	m_dd0, k_alpha, k_dd and optionally m_dd_floor).
	Prandtl-Glauert defaults to off for a model whose data already carries
	Mach number (a C81 deck), and on otherwise. The preset is refused for such
	a model: its drag rise is already in its tables, and drag divergence on
	top would count it twice. For a deck tabulated at low Mach only, ask for
	{"drag_divergence": true} explicitly.
	"""
	settings = airfoil_desc.get('compressibility')
	if settings is None or settings is False:
		return airfoil

	if settings == "prandtl_glauert_drag_divergence":
		if embeds_compressibility(airfoil):
			raise ValueError(
				'"compressibility": "prandtl_glauert_drag_divergence" on a model that already carries its Mach '
				'dependence (a C81 deck) would add the drag rise to the one in its tables. Leave it out, or, for a '
				'deck tabulated at low Mach only, give {"drag_divergence": true}.')
		settings = {"drag_divergence": True}
	elif not isinstance(settings, dict):
		raise ValueError(f"Unrecognized compressibility setting: {settings!r}")

	drag = settings.get('drag_divergence', False)
	if drag is True:
		drag = STANDARD_DRAG_DIVERGENCE
	elif drag is False or drag is None:
		drag = {"m_dd0": 0.0, "k_alpha": 0.0, "k_dd": 0.0}
	elif not isinstance(drag, dict):
		raise ValueError(f"Unrecognized drag_divergence setting: {drag!r}")

	return create_compressible_airfoil(
		airfoil,
		prandtl_glauert = bool(settings.get('prandtl_glauert', not embeds_compressibility(airfoil))),
		reference_mach = float(settings.get('reference_mach', 0.0)),
		m_dd0 = float(drag['m_dd0']),
		k_alpha = float(drag['k_alpha']),
		k_dd = float(drag['k_dd']),
		m_dd_floor = float(drag.get('m_dd_floor', 0.3)),
		stall_taper_deg = float(settings.get('stall_taper_deg', 5.0))
	)

def create_airfoil(airfoil_desc, geom_directory):
	"""Build the section model an airfoil description names, with any compressibility corrections."""
	af_type = airfoil_desc['type']
	airfoil = None
	if af_type == 'aerodas':
		airfoil = create_aerodas_from_xfoil_polar(path.join(geom_directory, airfoil_desc['xfoil_polar']), airfoil_desc['thickness'])
	elif af_type == 'thinaf': # ;)
		airfoil = ThinAirfoil(0)
	elif af_type == "C81":
		airfoil = load_c81_file(_resolve_input_path(airfoil_desc['filename'], geom_directory))
	elif af_type == "neuralfoil":
		airfoil = _create_neuralfoil(airfoil_desc, geom_directory)
	else:
		print(f"Unsupported airfoil type: {af_type}. Defaulting to ThinAirfoil theory")
		airfoil = ThinAirfoil(0)

	return _apply_compressibility(airfoil, airfoil_desc)

def apply_tip_relief(blade_airfoil, settings):
	"""Set a blade's transonic tip relief: true for the standard relief (a Mach decrement of 0.08 at the tip, over one chord), an object with dmach and optionally chords, or None/false for none.

	Tip relief lowers the Mach number drag is evaluated at near the tip: the
	drag-divergence correction sees the relieved Mach, and a C81 deck looks its
	drag up at it. Lift is unaffected, and airfoils with no Mach-dependent drag
	are unchanged.
	"""
	if settings is None or settings is False:
		return
	if settings is True:
		settings = STANDARD_TIP_RELIEF
	elif not isinstance(settings, dict):
		raise ValueError(f"Unrecognized tip_relief setting: {settings!r}")
	set_tip_relief(blade_airfoil, float(settings['dmach']), float(settings.get('chords', 1.0)))

def apply_yawed_flow(blade_airfoil, settings):
	"""Set how the flow along the span acts on a blade's sections: "friction" (or true) or "off" (or false/None, the default)."""
	if settings is None or settings is False or settings == 'off':
		return
	if settings is True:
		settings = 'friction'
	if settings != 'friction':
		raise ValueError(f"yawed_flow must be true, false, \"off\" or \"friction\", not {settings!r}")
	set_yawed_flow(blade_airfoil, settings)

def apply_root_drag(blade, settings):
	"""Set a blade's non-lifting root end from its "root_drag" object: r_start (over R), c_d (on the chord, on the velocity normal to the span) and optionally chord (over R; default the first section's)."""
	if settings is None:
		return
	if not isinstance(settings, dict):
		raise ValueError(f"root_drag must be an object, not {settings!r}")
	unknown = set(settings) - {'r_start', 'c_d', 'chord'}
	if unknown:
		raise ValueError(f"Unrecognized root_drag keys: {sorted(unknown)}")
	blade.set_root_drag(float(settings['r_start']), float(settings['c_d']), float(settings.get('chord', 0.0)))

def apply_near_wake(blade, settings):
	"""Set a blade's bound-circulation and trailed-wake model from its "near_wake" object.

	Keys, all optional: model ("near_wake", the only one),
	angle_deg (near-wake length in degrees of rotation, default 40),
	num_trailers (tip vortex plus inboard trailers; 0 or absent for the
	default, 2), inboard_core_radius (inboard trailer core
	in average chords, default 1.5), tolerance and max_iterations,
	shed_core_radius (core of the
	shed vortices in average chords; 0 or absent for the default, 0.25).
	reversed_tip_vortex (true trails a second, opposite tip vortex where the tip is loaded the
	other way from the circulation peak; default false),
	sheet_filaments (filaments that carry the outboard vortex sheet as it rolls up; 0 or absent
	for the default, 4; 1 for a single tip vortex), chord_samples (points across the chord for the
	trailed vortices' velocity; default 4, 1 for the quarter chord alone), far_wake_distance
	(average chords past which the trailed vortices act lumped; default 6).
	"""
	if settings is None:
		return
	if not isinstance(settings, dict):
		raise ValueError(f"near_wake must be an object, not {settings!r}")
	known = {'model', 'angle_deg', 'num_trailers', 'inboard_core_radius', 'tolerance', 'max_iterations', 'shed_core_radius', 'reversed_tip_vortex',
		'sheet_filaments', 'chord_samples', 'far_wake_distance'}
	unknown = set(settings) - known
	if unknown:
		raise ValueError(f"Unrecognized near_wake keys: {sorted(unknown)}")
	blade.set_near_wake(
		str(settings.get('model', 'near_wake')),
		float(settings.get('angle_deg', 40.0))*math.pi/180.0,
		int(settings.get('num_trailers', 0)),
		float(settings.get('inboard_core_radius', 1.5)),
		float(settings.get('tolerance', 1.0e-8)),
		int(settings.get('max_iterations', 50)),
		float(settings.get('shed_core_radius', 0.0)),
		bool(settings.get('reversed_tip_vortex', False)),
		int(settings.get('sheet_filaments', 0)),
		int(settings.get('chord_samples', 0)),
		float(settings.get('far_wake_distance', 0.0))
	)

def build_blade_airfoil(blade_object, elements, r_c, geom_directory):
	"""Build a blade's BladeAirfoil from its 'airfoils' list and apply its airfoil settings.

	Returns the BladeAirfoil and the interpolant of the section thickness
	over the element index fraction. blade_object is a blade description or
	an airfoil_definition entry; both carry 'airfoils' and optionally
	'tip_relief' and 'yawed_flow'.
	"""
	non_dim_length = 1.0 - r_c

	def element(r):
		# The element at radius r on the cosine-spaced blade; a radius
		# inboard of the root is the root, as the blade starts there.
		return int(round((1.0 - (1.0/math.pi)*math.acos(2.0*(min(max(r, r_c), 1.0) - r_c)/non_dim_length - 1.0))*elements))

	airfoils = []
	extents = []
	af_thickness = []
	af_r = []
	for airfoil_desc in blade_object['airfoils']:
		extent = [0, 0]
		af_extent = airfoil_desc['extent']
		airfoil = create_airfoil(airfoil_desc, geom_directory)

		extent[0] = element(af_extent[0])
		extent[1] = element(af_extent[1]) - 1
		if not extents and extent[0] != 0:
			raise ValueError(f"The first airfoil starts at r/R = {af_extent[0]}, outboard of the blade's root at {r_c:.4f}: "
				"start it at the root or inboard of it.")

		extents.append(extent)
		airfoils.append(airfoil)
		af_thickness.append(airfoil_desc['thickness'])
		af_r.append(0.5*(extent[0] + extent[1])/elements)

	if len(af_r) == 1:
		af_r.append(extent[1]/elements)
		af_thickness.append(af_thickness[0])

	blade_airfoil = BladeAirfoil(airfoils, extents)
	apply_tip_relief(blade_airfoil, blade_object.get('tip_relief'))
	apply_yawed_flow(blade_airfoil, blade_object.get('yawed_flow'))

	f_thickness = interp1d(af_r, af_thickness, bounds_error=False, fill_value='extrapolate')
	return blade_airfoil, f_thickness

def apply_blade_settings(blade, blade_object):
	"""Apply a blade description's near-wake and root-drag settings to a BladeGeometry."""
	apply_near_wake(blade, blade_object.get('near_wake'))
	apply_root_drag(blade, blade_object.get('root_drag'))

def build_blade(blade_object, requested_elements, geom_directory, R, frame):
	r_c = 0
	if "r_c" in blade_object:
		r_c = blade_object["r_c"]

	r = generate_radius_points(requested_elements, r_c)

	elements = len(r)

	blade_airfoil, f_thickness = build_blade_airfoil(blade_object, elements, r_c, geom_directory)

	x = np.zeros(elements)

	linear_x = None
	linear_r = None
	linear_c = None
	if 'x' in blade_object:
		linear_x = blade_object['x']
		if 'r' in blade_object:
			linear_r = blade_object['r']
		else:
			linear_r = np.linspace(r_c, 1.0, len(linear_x))
		f_x = interp1d(linear_r, linear_x)
		x = f_x(r)

	c = None
	if "AR" in blade_object:
		AR = blade_object["AR"]
		#c = ((1.0 - r_c)/AR)*np.ones(elements)
		c = (1.0/AR)*np.ones(elements)
		if linear_r is not None:
			#linear_c = ((1.0 - r_c)/AR)*np.ones(len(linear_r))
			linear_c = (1.0/AR)*np.ones(len(linear_r))
		else:
			linear_r = np.linspace(r_c, 1.0, elements)
			linear_x = np.zeros(len(linear_r))
			#linear_c = ((1.0 - r_c)/AR)*np.ones(len(linear_r))
			linear_c = (1.0/AR)*np.ones(len(linear_r))

	else:
		linear_c = blade_object['c']
		if linear_r is None:
			linear_x = np.zeros(len(linear_c))
			linear_r = np.linspace(r_c, 1.0, len(linear_c))

		f_c = interp1d(linear_r, linear_c)
		c = f_c(r)

	if "twist" in blade_object:
		linear_twist = blade_object["twist"]

		if linear_r is None:
			linear_x = np.zeros(len(linear_twist))
			linear_r = np.linspace(r_c, 1.0, len(linear_twist))

		f_twist = interp1d(linear_r, linear_twist)
		twist = f_twist(r)*(math.pi/180.0)
	else:
		theta_tw_1 = blade_object['theta_tw']
		twist = np.asarray([(_r - 0.75)*theta_tw_1*(1/(1 - r_c))*(math.pi/180.0) for _r in generate_radius_points(requested_elements, r_c)])

	x_over_c = np.asarray(linear_x)/np.asarray(linear_c)
	
	f_x_over_c = interp1d(linear_r, x_over_c, bounds_error=False, fill_value='extrapolate')

	linear_x_over_c_p = [derivative(f_x_over_c, _r, 1.0e-12) for _r in linear_r[3:-3]]

	f_x_over_c_p = interp1d(linear_r[3:-3], linear_x_over_c_p, bounds_error=False, fill_value='extrapolate')

	xp = f_x_over_c_p(r)

	thickness = f_thickness(r)

	# Build the geom of the blades
	blade = BladeGeometry(
		num_elements = elements,
		azimuth_offset = 0,
		average_chord = 0,
		airfoil = blade_airfoil,
		r_c = r_c
	)
	
	sweep = sweep_from_quarter_chord(r, x)

	#print(f'twist: {[t*(180/math.pi) for t in twist]}')

	# Convert from linear array format to OpenCOPTER chunk format
	set_r(blade, r)
	set_xi(blade, x)
	set_xi_p(blade, xp)
	set_twist(blade, twist)
	set_chord(blade, c)
	set_sweep(blade, sweep)
	set_thickness(blade, thickness)

	compute_blade_vectors(blade)

	blade.average_chord = R*np.sum(c)/len(c)
	blade.blade_length = R*(1.0 - r_c)
	blade.frame = frame
	apply_blade_settings(blade, blade_object)

	# if omega < 0:
	#     # neg_twist = -twist
	#     naca0012_xsection = [[(xsection[0] - 0.5), -xsection[1]] for xsection in naca0012_xsection]
	#     wopwop_input_files_generator.write_wopwop_geometry(naca0012_xsection, r, twist, R, real_chord, wopwop_data_path, r_idx, b_idx)
	# else:
	#     naca0012_xsection = [[-(xsection[0] - 0.5), -xsection[1]] for xsection in naca0012_xsection]
	#     wopwop_input_files_generator.write_wopwop_geometry(naca0012_xsection, r, twist, R, real_chord, wopwop_data_path, r_idx, b_idx)
	
	return blade


#def build_component(component_json, parent_frame, components_ref_dict, rotor_ref_dict, blade_ref_dict, components_dict, current_rotor_radius, requested_elements, geom_directory, motion_axis_dict, motion, trim_frame_name, trim_axis_dict, ref_count, did_deref):
def build_component(component_json, parent_frame, components_ref_dict, components_dict, current_rotor_radius, requested_elements, geom_directory, motion_axis_dict, motion, trim_frame_name, trim_axis_dict, ref_count, did_deref):

	# Nitya: What is did_dref for? Just for making sure that everything has an unique name!
	
	wings = []
	rotors = []
	blades = []

	# Dereference component if needed
	#did_deref = False
	if "ref" in component_json:
		did_deref = True
		referenced_component_name = component_json["ref"]

		if referenced_component_name in components_ref_dict:
			component_json = components_ref_dict[referenced_component_name]["obj"]
			ref_count = components_ref_dict[referenced_component_name]["ref_count"]
			components_ref_dict[referenced_component_name]["ref_count"] = ref_count + 1

	name = component_json["name"]
	frame_type = component_json["type"]
	origin = Vec3(component_json["origin"]) if "origin" in component_json else Vec3([0.0, 0.0, 0.0])
	# Nitya: Vec3 - from opencopter/math/package.d
	angle_axis = Vec3(component_json["axis"]) if "axis" in component_json else Vec3([1.0, 0.0, 0.0])
	angle = component_json["axis_angle"]*(math.pi/180.0) if "axis_angle" in component_json else 0.0

	actual_name = name
	if did_deref:
		actual_name = name + "_" + str(ref_count)

	components_dict[actual_name] = {
		"name": actual_name,
		"frame_type": frame_type,
		"origin": origin,
		"angle_axis": angle_axis,
		"angle": angle
	}

	if "airfoils" in component_json:
		components_dict[actual_name]["airfoils"] = component_json["airfoils"]

	if trim_frame_name is not None and trim_frame_name == name:
		trim_axis_dict[actual_name] = angle_axis

	if motion is not None:
		# Nitya: lambda is an anonymous function. For each element in the list, it's going to call the function lambda and add those to a new list and return that 

		matched_motions = list(filter(lambda x: x["frame"] == name, motion))
		matched_motions = matched_motions + list(filter(lambda x: x["frame"] == actual_name, motion))

		if len(matched_motions) > 0:
			if "axis_angle_function" not in component_json:
				raise Exception(f"No motion function defined for frame {name}")
			
			motion_axis_dict[actual_name] = (angle_axis, component_json["axis_angle_function"])

	if did_deref:
		name = component_json["name"] + "_" + str(ref_count)

	component_frame = Frame(angle_axis, angle, origin, parent_frame, name, frame_type)
	#location_in_local_frame = component_frame.get_origin_in_frame_coordinate(Vec4([origin[0], origin[1], origin[2], 1.0]))
	#component_frame.translate(Vec3([location_in_local_frame[0], location_in_local_frame[1], location_in_local_frame[2]]))
	# Nitya: Frame- opencopter/aircraft/geometry.d

	if frame_type == FrameType_rotor():

		current_rotor_radius = component_json["radius"]
		component_frame.set_rotation(Vec3([0.0, 0.0, 1.0]), math.pi)

	elif frame_type == FrameType_blade():

		if current_rotor_radius == None:
			raise Exception("Found blade component without a parent rotor")

		blades.append(build_blade(component_json, requested_elements, geom_directory, current_rotor_radius, component_frame))

	child_components = []

	if "children" in component_json:
		for child_component in component_json["children"]:
			#built_components, built_rotors, built_blades, built_wings = build_component(child_component, component_frame, components_ref_dict, rotor_ref_dict, blade_ref_dict, components_dict, current_rotor_radius, requested_elements, geom_directory, motion_axis_dict, motion, trim_frame_name, trim_axis_dict, ref_count, did_deref)
			built_components, built_rotors, built_blades, built_wings = build_component(child_component, component_frame, components_ref_dict, components_dict, current_rotor_radius, requested_elements, geom_directory, motion_axis_dict, motion, trim_frame_name, trim_axis_dict, ref_count, did_deref)

			rotors = rotors + built_rotors
			blades = blades + built_blades
			wings = wings + built_wings

			child_components.append(built_components)

			if frame_type == FrameType_rotor():
				if len(built_blades) > 1:
					raise Exception("Rotor has multiple blades on single attachment")

				built_blades[0].azimuth_offset = child_component["axis_angle"]*(math.pi/180.0)

	elif (frame_type != FrameType_blade()) and (frame_type != FrameType_wing()):
		raise Exception("Component has no children and is not of type 'blade'")
	
	if frame_type == FrameType_rotor():

		rotating_rotor_frame = Frame(Vec3([1.0, 0.0, 0.0]), 0.0, Vec3([0, 0, 0]), component_frame, name, frame_type)
		rotating_rotor_frame.children = child_components
		for child in child_components:
			child.parent = rotating_rotor_frame

		component_frame.name = component_frame.name + " fixed"
		component_frame.set_frame_type("connection")
		component_frame.children = [rotating_rotor_frame]

		rotor = build_rotor(blades, rotating_rotor_frame, current_rotor_radius)

		rotors.append(rotor)

		blades = []

	elif frame_type == FrameType_wing():
		component_frame.children = child_components
		wing = build_wing(component_frame, 8, 4, component_json)
		wings.append(wing)

	else:
		component_frame.children = child_components


	return component_frame, rotors, blades, wings

def build_wing(frame, num_span_elements, num_chord_elements, component_json):
	num_wing_parts = component_json["num_wing_parts"]
	wing_span = component_json["span"]
	wing_part_span = wing_span/num_wing_parts
	avg_chord = component_json["avg_chord"] if "avg_chord" in component_json else 0.1*wing_part_span
	root_chord = component_json["root_chord"] if "root_chord" in component_json else avg_chord
	tip_chord = component_json["tip_chord"] if "tip_chord" in component_json else avg_chord
	LE_sweep = component_json["LE_sweep"] if "LE_sweep" in component_json else 0.0
	TE_sweep = component_json["TE_sweep"] if "TE_sweep" in component_json else 0.0
	origin = component_json["origin"] if "origin" in component_json else [0.0, 0.0, 0.0]

	lamda = tip_chord/root_chord
	quarted_chord_sweep = math.tan(LE_sweep) - (root_chord - tip_chord)/(2.0*wing_span)
	
	wing_y = generate_spanwise_control_points(num_span_elements)

	chord_dist = np.asarray([(root_chord*(1.0 - (1.0 - lamda)*(abs(y)*2))) for y in wing_y])
	sweep_dist = np.asarray([(quarted_chord_sweep*abs(y)) for y in wing_y])
	twist_dist = np.asarray([0.0 for y in wing_y])

	wing = WingGeometry(
		num_wing_parts,
		origin = Vec3(origin),
		wing_span = wing_span
	)

	for wp_idx in range(num_wing_parts):
		if wp_idx % 2 == 0:
			loc = location_right_wing()
		else:
			loc = location_left_wing()

		wing_part_geom = build_wing_part_geometry(num_span_elements, num_chord_elements, Vec3([0.0, 0.0, 0.0]), avg_chord, root_chord, tip_chord, LE_sweep, TE_sweep, wing_span, loc)

		set_wing_chord(wing_part_geom,chord_dist)
		set_wing_twist(wing_part_geom, twist_dist)
		set_wing_sweep(wing_part_geom, sweep_dist)
		set_wing_y_span(wing_part_geom, wing_y)

		wing.wing_parts[wp_idx] = wing_part_geom
	

	wing.frame = frame

	print("\n wing frame name: ", wing.frame.name)
	set_wing_ctrl_pt_geometry(wing, num_wing_parts, num_chord_elements, 0.0)

	return wing
	
def build_rotor(blades, frame, radius):

	rotor = RotorGeometry(
		num_blades = len(blades),
		origin = Vec3([0.0, 0.0, 0.0]),
		radius = radius,
		solidity = len(blades)*blades[0].average_chord/(math.pi*radius)
	)

	rotor.blades = blades
	rotor.frame = frame

	return rotor

def count_rotors(component, rotor_ref_dict):
	num_rotors = 0

	if "type" in component:
		if "rotor" == component["type"]:
			num_rotors = 1

	if "ref" in component:
		referenced_component_name = component["ref"]
		if referenced_component_name in rotor_ref_dict:
			if "children" in rotor_ref_dict[referenced_component_name]:
				for child in rotor_ref_dict[referenced_component_name]["children"]:
					num_rotors = num_rotors + count_rotors(child) + 1
	else:
		if "children" in component:
			for child in component["children"]:
				num_rotors = num_rotors + count_rotors(child, rotor_ref_dict)

	return num_rotors

def count_wings(component, wing_ref_dict):
	num_wings = 0

	if "type" in component:
		if "wing" == component["type"]:
			num_wings = 1

	if "ref" in component:
		referenced_component_name = component["ref"]
		if referenced_component_name in wing_ref_dict:
			if "children" in wing_ref_dict[referenced_component_name]:
				for child in wing_ref_dict[referenced_component_name]["children"]:
					num_wings = num_wings + count_wings(child) + 1
	else:
		if "children" in component:
			for child in component["children"]:
				num_wings = num_wings + count_wings(child, wing_ref_dict)

	return num_wings

def _rotation_matrix(axis, angle):
	"""Rotation by angle (rad) about axis, as a 3x3 array."""
	k = np.asarray(axis, dtype=float)
	norm = np.linalg.norm(k)
	if norm == 0.0 or angle == 0.0:
		return np.eye(3)
	k = k/norm
	K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
	return np.eye(3) + math.sin(angle)*K + (1.0 - math.cos(angle))*(K @ K)

def blade_root_mismatches(geometry, components_ref_dict, tolerance=0.002):
	"""Blades whose frame does not start at their root cutout.

	A blade's sections sit at (r - r_c) R along its frame's span axis, so the
	frame chain from the rotor to the blade must place the blade frame at r_c R
	from the shaft: through the hinge offsets, or the blade's own origin. Where
	it does not, every section is at a different radius than its r says. Returns
	(blade name, rotor name, distance of the blade frame from the shaft over R,
	r_c) for each blade off by more than tolerance R, with the frames at their
	static angles.
	"""
	mismatches = []

	def walk(component, transform, rotor):
		if "ref" in component:
			entry = components_ref_dict.get(component["ref"])
			if entry is None:
				return
			component = entry["obj"]
		local = np.eye(4)
		local[:3, :3] = _rotation_matrix(component.get("axis", [1.0, 0.0, 0.0]), component.get("axis_angle", 0.0)*math.pi/180.0)
		local[:3, 3] = component.get("origin", [0.0, 0.0, 0.0])
		if component.get("type") == "rotor":
			# Distances are measured in the rotor's own frame, from its shaft.
			transform = np.eye(4)
			rotor = component
		else:
			transform = transform @ local
		if component.get("type") == "blade" and rotor is not None:
			radius = float(rotor["radius"])
			r_c = float(component.get("r_c", 0.0))
			root = math.hypot(transform[0, 3], transform[1, 3])/radius
			if abs(root - r_c) > tolerance:
				mismatches.append((component["name"], rotor.get("name", ""), root, r_c))
			return
		for child in component.get("children", []):
			walk(child, transform, rotor)

	for child in geometry.get("children", []):
		walk(child, np.eye(4), None)
	return mismatches

def build_aircraft(geometry, requested_elements, geom_directory, motion, trim_frame_name):
	print("building aircraft")

	components_ref_dict = {}
	# blade_ref_dict = {}
	# rotor_ref_dict = {}
	# wing_ref_dict = {}
	components_dict = {}
	if "blades" in geometry:
		for blade_obj in geometry['blades']:
			#blade_ref_dict[blade_obj["name"]] = {"obj": blade_obj, "ref_count": 0}
			components_ref_dict[blade_obj["name"]] = {"obj": blade_obj, "ref_count": 0}

	if "components" in geometry:
		for component_obj in geometry["components"]:
			components_ref_dict[component_obj["name"]] = {"obj": component_obj, "ref_count": 0}

	if "rotors" in geometry:
		for rotor_obj in geometry["rotors"]:
			#rotor_ref_dict[rotor_obj["name"]] = {"obj": rotor_obj, "ref_count": 0}
			components_ref_dict[rotor_obj["name"]] = {"obj": rotor_obj, "ref_count": 0}

	if "wings" in geometry:
		for wing_obj in geometry["wings"]:
			#wing_ref_dict[wing_obj["name"]] = {"obj": wing_obj, "ref_count": 0}
			components_ref_dict[wing_obj["name"]] = {"obj": wing_obj, "ref_count": 0}

	for blade_name, rotor_name, root, r_c in blade_root_mismatches(geometry, components_ref_dict):
		print(f"WARNING: blade {blade_name} of rotor {rotor_name} starts {root:.4f} R from the shaft, but its r_c is {r_c:.4f}. "
			"Sections sit at (r - r_c) R along the blade frame, so place that frame at r_c R (hinge offsets or the blade's origin).",
			file=sys.stderr)

	num_rotors = 0
	for child in geometry["children"]:
		#num_rotors = count_rotors(child, rotor_ref_dict) + num_rotors
		num_rotors = count_rotors(child, components_ref_dict) + num_rotors

	num_wings = 0
	for child in geometry["children"]:
		#num_wings = count_wings(child, rotor_ref_dict) + num_wings
		num_wings = count_wings(child, components_ref_dict) + num_wings

	aircraft = Aircraft(num_rotors, num_wings)

	motion_dict = {}
	trim_axis_dict = {}

	#root_frame, rotors, _, wings = build_component(geometry, aircraft.root_frame, components_ref_dict, rotor_ref_dict, blade_ref_dict, components_dict, None, requested_elements, geom_directory, motion_dict, motion, trim_frame_name, trim_axis_dict, 0, False)
	root_frame, rotors, _, wings = build_component(geometry, aircraft.root_frame, components_ref_dict, components_dict, None, requested_elements, geom_directory, motion_dict, motion, trim_frame_name, trim_axis_dict, 0, False)

	aircraft.rotors = rotors
	aircraft.wings = wings
	
	#print("num_wing_parts: ", wings[0].wing_parts[0].len())
	aircraft.root_frame.name = root_frame.name
	aircraft.root_frame.children = root_frame.children
	aircraft.root_frame.set_frame_type(FrameType_aircraft())

	aircraft.root_frame.update(Mat4_identity())

	return aircraft, motion_dict, trim_axis_dict, components_dict

def flap_hinge_offset(rotor, flap_frames):
	"""Distance of a rotor's flap hinge from its shaft, over its radius.

	The hinge is the frame a prescribed flapping motion drives (one named in
	flap_frames, or a per-blade copy of it with a two-character suffix), found
	between the rotor's first blade and the rotor; without one, the blade's
	parent, which integrated flapping rotates. The frames must be at their
	static angles.
	"""
	blade_frame = rotor.blades[0].frame
	hinge = blade_frame.parent
	frame = blade_frame.parent
	while frame is not None and frame.name != rotor.frame.name:
		if frame.name in flap_frames or frame.name[0:-2] in flap_frames:
			hinge = frame
			break
		frame = frame.parent
	position = hinge.global_position()
	local = rotor.frame.global_to_local(position)
	return math.hypot(local[0], local[1])/rotor.radius

MAX_INFLOW_ORDER = 8	# some pairs above this are numerically unstable

def per_rotor_bools(settings, name, num_rotors, default):
	"""One bool per rotor from a setting that is a bool (for every rotor) or a list of exactly one bool per rotor; default (a list, one per rotor) if the setting is absent."""
	if name not in settings:
		return list(default)
	value = settings[name]
	if isinstance(value, bool):
		return [value]*num_rotors
	if isinstance(value, list) and len(value) == num_rotors and all(isinstance(v, bool) for v in value):
		return list(value)
	raise ValueError(f"{name} must be true or false, or a list of {num_rotors} of them, one per rotor; got {value!r}")

def per_rotor_inflow_orders(settings, num_rotors):
	"""One Huang-Peters order (Mo, Me) per rotor from "inflow_order", one pair [Mo, Me] of integers from 1 to MAX_INFLOW_ORDER for every rotor or a list of exactly one such pair per rotor; None if the setting is absent."""
	value = settings.get("inflow_order")
	if value is None:
		return None

	def is_pair(pair):
		return (isinstance(pair, (list, tuple)) and len(pair) == 2
				and all(isinstance(o, int) and not isinstance(o, bool) and 1 <= o <= MAX_INFLOW_ORDER for o in pair))

	if is_pair(value):
		return [tuple(value)]*num_rotors
	if isinstance(value, (list, tuple)) and len(value) == num_rotors and all(is_pair(pair) for pair in value):
		return [tuple(pair) for pair in value]
	raise ValueError(f"inflow_order must be one pair [Mo, Me] of integers from 1 to {MAX_INFLOW_ORDER}, or a list of {num_rotors} such pairs, one per rotor; got {value!r}")

def rotor_speeds(motions, rotors):
	"""The rotors' angular velocities, from the 'rotation' motion of each one's
	frame, in the order of the rotors."""
	speeds = {m['frame']: m['omega'] for m in motions or [] if m.get('blade_element_func') == "rotation"}
	missing = [rotor.frame.name for rotor in rotors if rotor.frame.name not in speeds]
	if missing:
		raise ValueError(f"no motion with blade_element_func 'rotation' for rotor frame(s) {missing}; there are some for {list(speeds)}")
	return np.asarray([speeds[rotor.frame.name] for rotor in rotors])

def shed_wake_counts(computational_parameters, omegas):
	"""Time steps between shed vortex releases, and shed vortices kept, per
	rotor; both must round to at least 1."""
	if len(omegas) == 0:
		return [], []

	d_psi = computational_parameters["d_psi"]*math.pi/180.0
	shed_history_angle = np.asarray(computational_parameters["shed_history_angle"])*math.pi/180.0
	shed_release_angle = computational_parameters["shed_release_angle"]*math.pi/180.0

	# Each rotor's own turn in a time step: d_psi is the fastest one's.
	step_angle = d_psi*np.abs(omegas)/np.max(np.abs(omegas))

	release_ratio = np.round(shed_release_angle/step_angle).astype(dtype=np.int64)
	if np.min(release_ratio) < 1:
		raise ValueError(f'shed_release_angle ({math.degrees(shed_release_angle)} deg) must round to at least one time step of d_psi ({math.degrees(d_psi)} deg)')

	shed_history = np.round(shed_history_angle/(release_ratio*step_angle)).astype(dtype=np.int64)
	if np.min(shed_history) < 1:
		raise ValueError(f'shed_history_angle ({np.degrees(shed_history_angle).tolist()} deg) must round to at least one shed_release_angle ({math.degrees(shed_release_angle)} deg)')

	return shed_history.tolist(), release_ratio.tolist()

def compute_aero(log_file, args, output_base, do_compute, case, result_queue):

	flight_condition = case.condition
	computational_parameters = case.computational_parameters
	results = case.results
	observer = case.observer
	acoustics = case.acoustics
	wake_history_length = case.wake_lengths
	rotorcraft_system = case.aircraft
	motion_vec_dict = case.motion_vec_dict
	trim_vec_dict = case.trim_vec_dict
	bwi_params = case.bwi_params

	num_rotors = rotorcraft_system.rotors.length()
	num_wings = rotorcraft_system.wings.length()
	print("number of wings: ", num_wings)

	omegas = rotor_speeds(flight_condition['motion'], rotorcraft_system.rotors)

	d_psi = computational_parameters["d_psi"]*math.pi/180.0
	dt = d_psi/np.max(np.abs(omegas))

	motion_lambdas = []
	wopwop_motion = {}

	if "motion" in flight_condition:
		def ends_with_blade(frame):
			if frame.get_frame_type() == FrameType_blade():
				the_blade = None
				for rotor in rotorcraft_system.rotors:
					for blade in rotor.blades:
						if blade.frame == frame:
							the_blade = blade
				return (True, the_blade)
			else:
				for child in frame.children:
					has_blade, blade = ends_with_blade(child)
					if has_blade:
						return (has_blade, blade)

			return (False, None)
			
		def get_rotor(rotor_frame):
			print(f'looking for rotor frame {rotor_frame}')
			for r_idx, rotor in enumerate(rotorcraft_system.rotors):
				print("rotor ", r_idx, "\tframe = ", rotor.frame )
				if rotor_frame == rotor.frame:
					return (rotor, r_idx)
				
		def build_motion_lambdas(parent_frame, rotor, azimuth_offset, r_idx):
			sub_motion_lambdas = []

			#print("parant frame type = ", parent_frame.get_frame_type())
			for child in parent_frame.children:
				#print("child frame type = ", child.get_frame_type())
				if (child.get_frame_type() == FrameType_rotor()):
					(rotor, r_idx) = get_rotor(child)
					log_file.write(f"Rotor {child.name} is rotor {r_idx}\n")	

				if (rotor is not None) and (rotor.blades.length() == len(parent_frame.children)):
					print(f'looking for blade down node {child.name}')
					has_blade, blade = ends_with_blade(child)
					if has_blade:
						print(f"found blade. azimuth offset: {blade.azimuth_offset}")
						azimuth_offset = blade.azimuth_offset

				for child_motion in flight_condition["motion"]:
					child_motion = deepcopy(child_motion)
					if (child.name == child_motion["frame"]) or (child.name[0:-2] == child_motion["frame"]):
						if motion_vec_dict[child.name][1] == "fourier":
							log_file.write(f"Adding fourier motion lambda for frame {child.name} with azimuth offset {azimuth_offset}. Part of rotor {r_idx}\n")
							motion_lambda = lambda rotor_inputs, cos=child_motion["cos"], sin=child_motion.get("sin", []), dt=dt, frame=child, vec=motion_vec_dict[child.name][0], azimuth_offset=azimuth_offset, _r_idx=r_idx: fourier_motion(cos, sin, dt, frame, vec, azimuth_offset, rotor_inputs, _r_idx)
							wopwop_motion[child.name] = {"type": "fourier", "A": child_motion["cos"], "B": child_motion.get("sin", []), "vector": motion_vec_dict[child.name][0]}

						elif motion_vec_dict[child.name][1] == "constant":
							omega = child_motion["omega"]
							log_file.write(f"Adding constant motion lambda for frame {child.name}. Part of rotor {r_idx}. omega = {omega}, vector = {motion_vec_dict[child.name][0][0]}, {motion_vec_dict[child.name][0][1]}, {motion_vec_dict[child.name][0][2]}\n")
							motion_lambda = lambda rotor_inputs, _r_idx=r_idx, _omega=omega, dt=dt, frame=child, vec=motion_vec_dict[child.name][0]: constant_motion(_omega, dt, frame, vec, rotor_inputs, _r_idx)
							wopwop_motion[child.name] = {"type": "constant", "omega": omega, "vector": motion_vec_dict[child.name][0]}

						elif motion_vec_dict[child.name][1] == "static":
							log_file.write(f"Adding static motion lambda for frame {child.name}\n")
							angle = child_motion["angle"]*(math.pi/180.0)
							vector =  motion_vec_dict[child.name][0]
							print("frame_name = ",child.name, "ange = ", angle, "vec = ", vector[0], ' ', vector[1], ' ', vector[2])
							motion_lambda = lambda rotor_inputs, _r_idx=r_idx, angle=angle, frame=child, vec=motion_vec_dict[child.name][0]: static_motion(angle, vec, frame, rotor_inputs, _r_idx)

						sub_motion_lambdas.append(deepcopy(motion_lambda))

				sub_motion_lambdas = sub_motion_lambdas + build_motion_lambdas(child, rotor, azimuth_offset, r_idx)

			return sub_motion_lambdas

		motion_lambdas = build_motion_lambdas(rotorcraft_system.root_frame, None, 0, 0)
	
	trim_lambdas = []

	def build_trim_lambda(in_frame):
		lambdas = []
		for frame_name, axis in trim_vec_dict.items():
			if in_frame.name == frame_name:
				lambdas.append(lambda a: in_frame.set_rotation(axis, a))

		for child in in_frame.children:
			lambdas = lambdas + build_trim_lambda(child)

		return lambdas

	for r_idx, rotor in enumerate(rotorcraft_system.rotors):
		blade_lambdas = []
		for b_idx in range(rotor.blades.length()):
			blade_lambdas = blade_lambdas + build_trim_lambda(rotor.frame.children[b_idx])

		trim_lambdas.append(blade_lambdas)

	density = flight_condition["density"]
	dynamic_viscosity = 18.03e-6

	shed_history, release_ratio = shed_wake_counts(computational_parameters, omegas)
	
	print(f'shed_history: {shed_history}, release_ratio: {release_ratio}')
	requested_elements = computational_parameters["spanwise_elements"]

	R = np.asarray([rotor.radius for rotor in rotorcraft_system.rotors])

	mus = flight_condition["V_inf"]/(np.abs(omegas)*R)

	log_file.write(f'mus: {mus}\n')
	log_file.write(f'omegas: {omegas}\n')

	collectives = None
	if "collective" in flight_condition:
		collectives = np.asarray(flight_condition["collective"])*np.pi/180
	else:
		collectives = 3.0*np.ones(num_rotors)*np.pi/180

	atmo = Atmosphere(density = density, dynamic_viscosity = dynamic_viscosity, speed_of_sound = flight_condition["sos"])
	
	wake_history_revs = np.ceil(np.asarray(wake_history_length)*d_psi/(2.0*math.pi)).astype(int)
	log_file.write(f'wake_history_revs: {wake_history_revs}\n')
	
	wopwop_data_path = f'{output_base}/acoustics/data'

	if not path.isdir(wopwop_data_path):
		makedirs(wopwop_data_path, exist_ok=True)

	log_file.write(f'wake_history_length: {wake_history_length}\n') # this must be a list of integers

	num_blades = [rotor.blades.length() for rotor in rotorcraft_system.rotors]
	num_wing_parts = [wing.wing_parts.length() for wing in rotorcraft_system.wings]
	print("num_wing_parts: ", num_wing_parts)

	r = generate_radius_points(requested_elements)
	elements = len(r)
	log_file.write(f"requested_elements: {requested_elements}, actual elements:  {elements}\n")

	span_elements = 8
	chord_elements = 4

	if "span_elements" in computational_parameters:
		span_elements = computational_parameters["span_elements"]
	# Round up to whole chunks, as the D side does; rounding down left the last lattice chunk NaN.
	span_chunks = math.ceil(span_elements/chunk_size())

	if "chord_elements" in computational_parameters:
		chord_elements = computational_parameters["chord_elements"]

	log_file.write(f"Freestream vel: {flight_condition['V_inf']} m/s\n")

	# Create and setup the input state. This would be the
	# sort of input a dynamics simulator might feed into
	# the aero model.
	rotorcraft_input_state = AircraftInputState(num_rotors, num_blades, num_wings)

	rotorcraft_system.root_frame.rotate(Vec3([0, 1, 0]), flight_condition["aoa"]*(math.pi/180.0))

	for r_idx in range(num_rotors):

		initial_phase = 0
		if 'initial_phase' in flight_condition:
			initial_phase = flight_condition['initial_phase'][r_idx]*(math.pi/180.0)

		rotorcraft_input_state.rotor_inputs[r_idx].angular_velocity = omegas[r_idx]
		rotorcraft_input_state.rotor_inputs[r_idx].angular_accel = 0
		rotorcraft_input_state.rotor_inputs[r_idx].azimuth = initial_phase # azimuths[r_idx]

		r_0 = computational_parameters['r_0'][r_idx]
		if 'r_0' in flight_condition:
			r_0 = flight_condition['r_0'][r_idx]

		for b_idx in range(num_blades[r_idx]):
			rotorcraft_input_state.rotor_inputs[r_idx].r_0[b_idx] = r_0*rotorcraft_system.rotors[r_idx].blades[b_idx].average_chord/rotorcraft_system.rotors[r_idx].radius
			rotorcraft_input_state.rotor_inputs[r_idx].blade_flapping[b_idx] = 0
			rotorcraft_input_state.rotor_inputs[r_idx].blade_flapping_rate[b_idx] = 0
			if 'collective_groups' in flight_condition:
				collective_idx = [idx for idx, x in enumerate(flight_condition['collective_groups']) if r_idx in x][0]
				rotorcraft_input_state.rotor_inputs[r_idx].blade_pitches[b_idx] = collectives[collective_idx]
			else:
				rotorcraft_input_state.rotor_inputs[r_idx].blade_pitches[b_idx] = collectives[r_idx]

	flap_frames = [m['frame'] for m in flight_condition.get('motion', []) if m.get('blade_element_func') == 'flapping']
	for r_idx, rotor in enumerate(rotorcraft_system.rotors):
		offset = flap_hinge_offset(rotor, flap_frames)
		rotorcraft_input_state.rotor_inputs[r_idx].flap_hinge_offset = offset
		log_file.write(f"Rotor {r_idx}: flap hinge {offset:.4f} R from the shaft\n")
	
	# One lifting surface per wing; each wing's inflow model needs its own.
	wing_lift_surfaces = []
	for w_idx in range(num_wings):
		rotorcraft_input_state.wing_inputs[w_idx].angle_of_attack = flight_condition["aoa"]*(math.pi/180.0)
		rotorcraft_input_state.wing_inputs[w_idx].freestream_velocity = flight_condition['V_inf']
	
		###
		# initialize the wing lifting surface and wing inflow here// check if span and chord nodes are different for that
		###


		wing_lift_surface = WingLiftSurf(num_wing_parts[w_idx])

	#set_circulation_to_zero(wing_lift_surface)

		for wp_idx in range(num_wing_parts[w_idx]):
			wing_part_lift_surf = WingPartLiftingSurf(span_elements, chord_elements)
			wing_lift_surface.wing_part_lift_surf[wp_idx] = wing_part_lift_surf

	#print("wing_circulation = ", wing_lift_surface.wing_part_lift_surf[0].spanwise_filaments[0].chunks[0].gamma)

		set_wing_vortex_geometry(wing_lift_surface, rotorcraft_system.wings[w_idx], span_chunks, chord_elements)
		wing_lift_surfaces.append(wing_lift_surface)
		
		print("wing vortex geometry is set")

	# Order (4, 2), or (2, 1) for a two-bladed rotor, unless inflow_order gives
	# it. The wake convects with this field, and with two blades the higher
	# states are forced at twice per revolution. At a shallow wake angle a few
	# states resolve that poorly: at mu 0.164 the 1/7-scale AH-1/OLS wake is
	# smooth with (2, 1) but kinks by a chord or more with (4, 2) or (6, 4).
	inflow_orders = per_rotor_inflow_orders(flight_condition, num_rotors)
	def huang_peters(rotor_idx):
		order = (2, 1) if num_blades[rotor_idx] == 2 else (4, 2)
		if inflow_orders is not None:
			order = inflow_orders[rotor_idx]
			log_file.write(f"Rotor {rotor_idx}: Huang-Peters inflow of order ({order[0]}, {order[1]})\n")
		return HuangPeters(*order, rotorcraft_system.rotors[rotor_idx], rotorcraft_input_state.rotor_inputs[rotor_idx], dt)

	if "inflow_model" in flight_condition:
		if isinstance(flight_condition["inflow_model"], list):
			def create_inflow(name, rotor_idx):
				if name == "huang_peters":
					return huang_peters(rotor_idx)

				elif name == "null_inflow":
					return NullInflow(rotorcraft_system.rotors[rotor_idx], rotorcraft_input_state.rotor_inputs[rotor_idx])
			
			rotorcraft_inflows = [create_inflow(name, rotor_index) for rotor_index, name in enumerate(flight_condition["inflow_model"])]
		else:
			if flight_condition["inflow_model"] == "huang_peters":
				rotorcraft_inflows = [huang_peters(r_idx) for r_idx in range(num_rotors)]
			elif flight_condition["inflow_model"] == "null_inflow":
				rotorcraft_inflows = [NullInflow(rotorcraft_system.rotors[r_idx], rotorcraft_input_state.rotor_inputs[r_idx]) for r_idx in range(num_rotors)]
	else:
		rotorcraft_inflows = [huang_peters(r_idx) for r_idx in range(num_rotors)]
	
	# Each of these settings is one bool for every rotor, or one per rotor.
	#  inflow_in_plane: convect the wake with the in-plane components of the
	#    Huang-Peters induced velocity as well as the axial one.
	#  inflow_thrust_scaled_loads: scale the loads of the model to the rotor's
	#    thrust. On by default for Huang-Peters rotors.
	#  inflow_streamtube: map the field below the disk into the streamtube the
	#    rotor's own tip vortices bound (hover, climb, slow descent). On by
	#    default for Huang-Peters rotors. With it, inflow_in_plane and
	#    inflow_thrust_scaled_loads that are off, and the other rotors'
	#    through-flow, apply with the map's weight: fully below 5 deg of wake
	#    skew, not at all past 15 deg, so forward flight is as without the map.
	all_off = [False]*num_rotors
	on_for_huang_peters = [isinstance(inflow, HuangPeters) for inflow in rotorcraft_inflows]
	in_plane = per_rotor_bools(flight_condition, "inflow_in_plane", num_rotors, all_off)
	thrust_scaled_loads = per_rotor_bools(flight_condition, "inflow_thrust_scaled_loads", num_rotors, on_for_huang_peters)
	streamtube = per_rotor_bools(flight_condition, "inflow_streamtube", num_rotors, on_for_huang_peters)

	def huang_peters_only(name, r_idx, rotor_inflow):
		if not isinstance(rotor_inflow, HuangPeters):
			raise ValueError(f"{name} needs the huang_peters inflow model (rotor {r_idx})")

	for r_idx, rotor_inflow in enumerate(rotorcraft_inflows):
		if in_plane[r_idx]:
			huang_peters_only("inflow_in_plane", r_idx, rotor_inflow)
			rotor_inflow.set_in_plane_velocities(True)
			log_file.write(f"Rotor {r_idx}: wake convected with the in-plane induced velocity\n")

		if thrust_scaled_loads[r_idx]:
			huang_peters_only("inflow_thrust_scaled_loads", r_idx, rotor_inflow)
			log_file.write(f"Rotor {r_idx}: loads of the inflow model scaled to the thrust\n")
		if isinstance(rotor_inflow, HuangPeters):
			rotor_inflow.set_thrust_scaled_loads(thrust_scaled_loads[r_idx])

		if streamtube[r_idx]:
			huang_peters_only("inflow_streamtube", r_idx, rotor_inflow)
			rotor_inflow.set_streamtube_mapping(True)
			log_file.write(f"Rotor {r_idx}: field below the disk mapped into the streamtube of its tip vortices, with thrust-scaled loads, in-plane convection and through-flow coupling below 15 deg of wake skew\n")

	wing_inflows = [WingInflow(rotorcraft_system.wings[w_idx], rotorcraft_input_state.wing_inputs[w_idx], wing_lift_surfaces[w_idx]) for w_idx in range(num_wings)]
	#print(len(wing_inflows))
	print("instantiated inflows")


	# AircraftState is the top level container for holding the current
	# aerodynamic state of the tandem_system. It breaks down into rotors
	# the the individual blades. There is a series of functions provided
	# to turn internal state data into a linear array.
	rotorcraft_state = None
	fuselage = None
	if do_compute:
		rotorcraft_state = CreateAircraftState(num_rotors, num_blades, elements, num_wings, num_wing_parts, span_elements, chord_elements, rotorcraft_system, rotorcraft_inflows, wing_inflows, [math.copysign(1.0, omega) for omega in omegas])
		rotorcraft_state.freestream = Vec4([flight_condition["V_inf"], 0, 0, 0])
		fuselage = set_fuselage(rotorcraft_state, rotorcraft_system, flight_condition, args.geom_directory, log_file)

	print(f'num_blades: {num_blades}')
	a1 = 6.5e-5
	if "a1" in computational_parameters:
		a1 = computational_parameters['a1']

	hybrid = False
	if "hybrid" in flight_condition:
		hybrid = flight_condition['hybrid']

	if args.hybrid:
		hybrid = True

	# Setup the wake history. We need at minimum 2 timesteps worth of history for the update.
	# Increasing the history increases computation time with the current implementation
	log_file.write(f'wake_history_length: {wake_history_length}\n')
	rotor_wake_history = WakeHistory(num_rotors, num_blades, wake_history_length, 2, elements, shed_history, release_ratio, a1, hybrid)
	
	try:
		vehicle = SimulatedVehicle(
			rotorcraft_system,
			rotorcraft_state,
			rotorcraft_input_state,
			rotorcraft_inflows,
			rotor_wake_history,
			motion_lambdas,
			trim_lambdas,
			case.name
		)

		rotorcraft_thrusts, rotorcraft_namelists, results_dictionary = simulate_aircraft.simulate_aircraft(
			log_file,
			vehicle,
			atmo,
			elements,
			args.ws,
			output_base,
			f'{output_base}/vtu',
			f'{output_base}/acoustics',
			do_compute,
			flight_condition,
			computational_parameters,
			observer,
			acoustics,
			wake_history_length,
			results,
			wopwop_motion,
			bwi_params,
			args.geom_directory,
			args.blades,
			case.component_dict,
			fuselage
		)

		if do_compute:
			# results_dictionary = {}
			for r_idx in range(num_rotors):
				actual_wake_history = wake_history_length[r_idx] if wake_history_length[r_idx]%chunk_size() == 0 else wake_history_length[r_idx] + (chunk_size() - wake_history_length[r_idx]%chunk_size())
				wake_trajectories = np.zeros((num_blades[r_idx], 3, actual_wake_history))
				wake_core_sizes = np.zeros((num_blades[r_idx], actual_wake_history))

				for b_idx in range(num_blades[r_idx]):
					wake_trajectories[b_idx, 0, :] = get_wake_x_component(rotor_wake_history.history[0].rotor_wakes[r_idx].tip_vortices[b_idx])
					wake_trajectories[b_idx, 1, :] = get_wake_y_component(rotor_wake_history.history[0].rotor_wakes[r_idx].tip_vortices[b_idx])
					wake_trajectories[b_idx, 2, :] = get_wake_z_component(rotor_wake_history.history[0].rotor_wakes[r_idx].tip_vortices[b_idx])
					wake_core_sizes[b_idx,  :] = get_wake_r_c_component(rotor_wake_history.history[0].rotor_wakes[r_idx].tip_vortices[b_idx])

				results_dictionary[f'wake_{r_idx}_trajectory'] = wake_trajectories
				results_dictionary[f'wake_{r_idx}_core_size'] = wake_core_sizes
				
			results_dictionary["rotor_c_t"] = rotorcraft_thrusts
			results_dictionary["rotor_collectives"] = [rotorcraft_input_state.rotor_inputs[r_idx].blade_pitches[0] for r_idx in range(num_rotors)]
			results_dictionary["rotor_chis"] = [rotorcraft_inflows[r_idx].wake_skew() for r_idx in range(num_rotors)]

			scipy.io.savemat(f"{output_base}/results.mat", results_dictionary)

			if args.vtu_results:
				if results is not None:
					if 'inflow_slices' in results:
						for slice_idx, inflow_slice in enumerate(results["inflow_slices"]):
							res_x = inflow_slice["resolution"][0]
							res_y = inflow_slice["resolution"][1]
							res_z = inflow_slice["resolution"][2]

							deltas = Vec3([inflow_slice["slice_size"][0]/res_x, inflow_slice["slice_size"][1]/res_y, inflow_slice["slice_size"][2]/res_z])
							start = Vec3(inflow_slice["slice_start"])

							# The induced velocity that convects the wake.
							write_inflow_vtu(f"{output_base}/inflow_model_slice_{slice_idx}.vtu", rotorcraft_state, rotor_wake_history.history[0], deltas, start, res_x, res_y, res_z)

					if 'wake_slices' in results:
						for slice_idx, inflow_slice in enumerate(results["wake_slices"]):
							res_x = inflow_slice["resolution"][0]
							res_y = inflow_slice["resolution"][1]
							res_z = inflow_slice["resolution"][2]

							deltas = Vec3([inflow_slice["slice_size"][0]/res_x, inflow_slice["slice_size"][1]/res_y, inflow_slice["slice_size"][2]/res_z])
							start = Vec3(inflow_slice["slice_start"])

							# The induced velocity the loads see.
							write_wake_field_vtu(f"{output_base}/wake_field_slice_{slice_idx}.vtu", rotorcraft_state, rotor_wake_history.history[0], deltas, start, res_x, res_y, res_z)

		cases = []
		if (acoustics is not None) and (observer is not None):
			print("Acoustics for individual rotors")
			print(f"args.fs: {args.fs}")
			print(f"num_rotors: {num_rotors}")
			if (num_rotors > 1) and (args.fs is False):
				print("Acoustics for individual rotors 1")
				for r_idx, namelist in enumerate(rotorcraft_namelists[0:num_rotors]):
					print(f"Acoustics for individual rotor {r_idx}")
					wopwop_case_path = f'{output_base}/acoustics/rotor_{r_idx}/'

					if not path.isdir(wopwop_case_path):
						makedirs(wopwop_case_path, exist_ok=True)

					single_rotor_case = Casename()
					single_rotor_case.caseNameFile = "case.nam"
					single_rotor_case.globalFolderName = wopwop_case_path
					single_rotor_case.namelist = namelist

					cases.append(single_rotor_case)


			wopwop_case_path = f'{output_base}/acoustics/full_system/'

			if not path.isdir(wopwop_case_path):
				makedirs(wopwop_case_path, exist_ok=True)

			full_system_case = Casename()
			full_system_case.caseNameFile = "case.nam"
			full_system_case.globalFolderName = wopwop_case_path
			full_system_case.namelist = rotorcraft_namelists[-1]

			cases.append(full_system_case)

		cases_tuple = [(case.caseNameFile, case.globalFolderName) for case in cases]
		for case in cases:
			write_namelist(case.namelist, f'{case.globalFolderName}/{case.caseNameFile}')

	except FloatingPointError as e:
		print(f"Simulation failed with floating point error: {e}")
		cases_tuple = None
	except Exception as e:
		print(f"Simulation failed with error: {e}")
		print(print_exception(e))
		cases_tuple = None

	# A forked process exits without flushing the log file it inherited.
	log_file.flush()
	result_queue.put(cases_tuple)
	result_queue.join()
