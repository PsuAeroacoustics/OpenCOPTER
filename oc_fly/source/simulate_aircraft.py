from ast import operator
import sys
import os
#from memory_profiler import profile

sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}/dependencies/OpenCOPTER')
sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}/dependencies/wopwopd')

from libopencopter import *
from libwopwopd import *
import wopwop_input_files_generator
import blade_surface
import numpy as np
from scipy.integrate import simpson
import scipy.io
import math
import time

from simulated_vehicle import SimulatedVehicle

from os import path, makedirs

TRIM_MODE_COLLECTIVE = 0
TRIM_MODE_SHARED_COLLECTIVE = 1
TRIM_MODE_RPM = 2

def fourier_series(a: list[float], b: list[float], w: float, azimuth: float):
	"""A Fourier series in the azimuth and its derivative by azimuth.

	a[0] + sum over k >= 1 of a[k] cos(k w azimuth) + b[k-1] sin(k w azimuth):
	a holds the mean and the cosine terms, b the sine terms from k = 1. Either
	list may be short or empty, and a missing entry counts as zero.
	"""
	h = 0
	h_star = 0

	for idx in range(max(len(a), len(b) + 1)):
		a_k = a[idx] if idx < len(a) else 0.0
		b_k = b[idx - 1] if 0 < idx <= len(b) else 0.0

		cos = math.cos(w*float(idx)*azimuth)
		sin = math.sin(w*float(idx)*azimuth)

		h = h + a_k*cos + b_k*sin

		if idx > 0:
			h_star = h_star + (-w*float(idx)*a_k*sin) + w*float(idx)*b_k*cos

	return (h, h_star)

def flapping_at_azimuth(a: list[float], b: list[float], w: float, azimuth: float):
	return fourier_series(a, b, w, azimuth)

def upward_flapping_at_azimuth(a: list[float], b: list[float], axis_y: float, azimuth: float):
	"""The upward flapping angle of a blade, and its derivative by azimuth.

	fourier_motion turns the hinge by the series in the blade's own azimuth,
	the hinge's, about its axis. A blade lies along the x axis of its frame, so
	a positive angle about +y flaps it down. The azimuth is 180 deg from the
	standard one (0 downstream), which changes the sign of the odd harmonics.
	"""
	h, h_star = flapping_at_azimuth(a, b, 1.0, azimuth)
	return (-axis_y*h, -axis_y*h_star)

def blades_below_frame(aircraft, name):
	"""The (rotor, blade) indices of the blades that hang from the frame called name."""
	found = []
	for rotor_idx, rotor in enumerate(aircraft.rotors):
		for blade_idx, blade in enumerate(rotor.blades):
			frame = blade.frame
			while frame is not None and frame.name not in (name, rotor.frame.name):
				frame = frame.parent
			if frame is not None and frame.name == name:
				found.append((rotor_idx, blade_idx))
	return found

def elastic_twist_at_azimuth(a: list[float], b: list[float], azimuth: float):
	"""The twist and its derivative by azimuth."""
	return fourier_series(a, b, 1.0, azimuth)

def convergence_settings(computational_parameters):
	"""convergence_type, "wake" by default, and the component of the wake it
	compares, "z" by default."""
	convergence_type = computational_parameters.get('convergence_type', 'wake')
	if convergence_type not in ('wake', 'trim', 'run_for'):
		raise ValueError(f"convergence_type must be 'wake', 'trim' or 'run_for', not {convergence_type!r}")
	orientation = computational_parameters.get('wake_convergence_orientation', 'z')
	if orientation not in ('x', 'y', 'z'):
		raise ValueError(f"wake_convergence_orientation must be 'x', 'y' or 'z', not {orientation!r}")
	return convergence_type, orientation

def simulate_aircraft(log_file, vehicle: SimulatedVehicle, atmo, elements, write_wake, output_base, vtu_output_path, wopwop_output_path, do_compute, flight_condition, computational_parameters, observer, acoustics, wake_lengths, results, wopwop_motion, bwi_params, geom_directory, blade_output = "both", component_dict = {}, fuselage = None):
	if not path.isdir(wopwop_output_path):
		makedirs(wopwop_output_path, exist_ok=True)

	if not path.isdir(vtu_output_path):
		makedirs(vtu_output_path, exist_ok=True)

	num_rotors = vehicle.input_state.rotor_inputs.length()
	num_wings = vehicle.input_state.wing_inputs.length()
	print("\n num_wings = ", num_wings, "\n")

	omegas = np.asarray([vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity for rotor_idx in range(num_rotors)])

	log_file.write(f'num_rotors: {num_rotors}\n')
	num_blades = [vehicle.aircraft.rotors[rotor_idx].blades.length() for rotor_idx in range(vehicle.aircraft.rotors.length())]

	# d_psi = computational_parameters['d_psi']

	# dt = d_psi*(math.pi/180.0)/np.max(np.abs(omegas))
	# iter_per_rev = 360/d_psi

	d_psi = computational_parameters['d_psi']

	dt = d_psi*(math.pi/180.0)/np.max(np.abs(omegas))

	# Whole time steps in a revolution of the slowest rotor in the system.
	min_max_omega_ratio = np.max(np.abs(omegas))/np.min(np.abs(omegas))
	iter_per_rev = int(np.round(360/d_psi*min_max_omega_ratio))

	d_psi = d_psi*np.abs(omegas)/np.max(np.abs(omegas))

	vtk_rotors = [build_base_vtu_rotor(vehicle.aircraft.rotors[rotor_idx]) for rotor_idx in range(num_rotors)]
	vtk_surfaces = []
	if write_wake and blade_output != "line":
		vtk_surfaces = [
			build_base_vtu_rotor_surface(rotor, blade_surface.CONTOUR_X.tolist(), blade_surface.rotor_contours(rotor, component_dict, geom_directory))
			for rotor in vehicle.aircraft.rotors
		]
	vtk_wake = build_base_vtu_wake(vehicle.wake_history.history[0])
	vtk_wing = [build_base_vtu_wing(vehicle.aircraft.wings[w_idx]) for w_idx in range(num_wings)]

	for r_idx in range(num_rotors):
		origin = vehicle.aircraft.rotors[r_idx].frame.global_position()
		#print(f'{vehicle.aircraft.rotors[r_idx].frame.name} location: {origin[0]}, {origin[1]}, {origin[2]}')

	for wing_idx in range(num_wings):
		#print("writing wing vtu")
		origin = vehicle.aircraft.wings[wing_idx].frame.global_position()
		#print(f'{vehicle.aircraft.wings[wing_idx].frame.name} location: {origin[0]}, {origin[1]}, {origin[2]}')
	
	#C_T_len = int(round(2.0*math.pi/(dt*max(abs(omegas)))))
	C_T_len = np.round(2.0*math.pi/(dt*np.abs(omegas))).astype(dtype=np.int64)

	num_rotors = vehicle.input_state.rotor_inputs.length()
	average_C_T_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	average_F_arrays = np.zeros((3, C_T_len.max()))
	average_C_Mx_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	average_C_My_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	average_C_Q_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	
	average_theta_1c_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	average_theta_1s_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]

	average_C_Ts = np.zeros(num_rotors)
	average_C_Mxs = np.zeros(num_rotors)
	average_C_Mys = np.zeros(num_rotors)
	average_C_Qs = np.zeros(num_rotors)
	average_Qs = np.zeros(num_rotors)
	average_Ts = np.zeros(num_rotors)
	average_Fs = np.zeros(3)
	average_Mxs = np.zeros(num_rotors)
	average_Mys = np.zeros(num_rotors)
	average_theta = np.zeros(num_rotors)
	min_theta = np.zeros(num_rotors)
	max_theta = np.zeros(num_rotors)
	theta_rms = np.zeros(num_rotors)
	average_theta_1c = np.zeros(num_rotors)
	average_theta_1s = np.zeros(num_rotors)

	average_chi_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_rotors)]
	average_chis = np.zeros(num_rotors)

	loading_data = ZoneVectorData(elements)

	loading_data.set_x_loading_array(np.zeros(elements, dtype=np.single))
	loading_data.set_y_loading_array(np.zeros(elements, dtype=np.single))

	naca0012_xsection = naca0012()

	wopwop_data_path = f'{wopwop_output_path}/data'

	loading_files = []

	post_conv_revolutions = 2
	if "post_conv_revolutions" in computational_parameters:
		post_conv_revolutions = computational_parameters["post_conv_revolutions"]
	
	trackBWIevents = False
	if "trackBWIevents" in computational_parameters:
		trackBWIevents = computational_parameters["trackBWIevents"]

	log_file.write(f"post_conv_revolutions: {post_conv_revolutions}\n")
	# Of the recorded loads and motion, the first and the last included.
	recorded_samples = int(round(post_conv_revolutions*iter_per_rev)) + 1
	# A case run for its loads alone may have no acoustics settings.
	thickness_noise = bool(acoustics is not None and acoustics.get("thickness_noise_flag", True))
	if do_compute:

		bpm_file_header = BPMFileHeader(
			_num_sections = elements,
			_sections_are_uniform = False,
			_includes_section_chord = True,
			_includes_section_length = True,
			_includes_section_te_thickness = True,
			_includes_scetion_te_flow_angle = True,
			_includes_tip_lift_curve_slope = False,
			_includes_section_aoa = True,
			_includes_section_freestream = True
		)
		if (trackBWIevents):
			bwi_file_header = BWIFileHeader(
				_sections_are_uniform = True,
				_includes_section_chord = True,
				_includes_section_length = False,
				_includes_section_freestream = False
			)

		loading_files = [[wopwop_input_files_generator.build_wopwop_loading(rotor, blade, recorded_samples, wopwop_data_path) for blade in rotor.blades] for rotor in vehicle.aircraft.rotors]
		bpm_files = []
		bwi_files = []
		for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
			bpm_files.append([])
			bwi_files.append([])
			for blade_idx, blade in enumerate(rotor.blades):
				section_lengths = np.zeros(elements, dtype=np.single)
				r = get_r(rotor.blades[0])
				tallied_length = blade.r_c
				for idx, mid in enumerate(r):
					section_lengths[idx] = 2.0*(mid - tallied_length)
					tallied_length = tallied_length + section_lengths[idx]
					
				section_lengths = rotor.radius*section_lengths

				real_c = rotor.radius*np.asarray(get_chord(blade), dtype=np.single)
				
				bpm_files[rotor_idx].append(wopwop_input_files_generator.build_wopwop_bpm(rotor_idx, blade_idx, recorded_samples, bpm_file_header, real_c, section_lengths, wopwop_data_path))
				if (trackBWIevents):
					bwi_files[rotor_idx].append(wopwop_input_files_generator.build_wopwop_bwi(rotor_idx, blade_idx, recorded_samples, bwi_file_header, real_c, section_lengths, wopwop_data_path))
	
	for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
		for blade in rotor.blades:
			wopwop_input_files_generator.write_wopwop_geometry(naca0012_xsection, wopwop_data_path, rotor, blade, thickness_noise, omegas[rotor_idx])

	log_file.write("Performing simulation\n")

	trim = False
	moment_trim = False

	trim_algo = 'he'

	trim_mode = TRIM_MODE_COLLECTIVE
	num_trim_groups = num_rotors
	collective_groups = [list(range(num_rotors))]
	collective_force_components = []
	if "trim_mode" in flight_condition:
		if flight_condition["trim_mode"] == "collective":
			trim_mode = TRIM_MODE_COLLECTIVE
		elif flight_condition["trim_mode"] == "shared_collective":
			trim_mode = TRIM_MODE_SHARED_COLLECTIVE
			num_trim_groups = 1
			if "collective_groups" in flight_condition:
				num_trim_groups = len(flight_condition["collective_groups"])
				collective_groups = flight_condition["collective_groups"]

			if "collective_force_components" in flight_condition:
				collective_force_components = flight_condition["collective_force_components"]
			else:
				raise Exception("collective_force_components not specified in parameters file in shared collective trim mode")
			
		elif flight_condition["trim_mode"] == "rpm":
			if "collective_groups" in flight_condition:
				num_trim_groups = len(flight_condition["collective_groups"])
				collective_groups = flight_condition["collective_groups"]
			else:
				collective_groups = [[rotor_idx] for rotor_idx in range(num_rotors)]

			trim_mode = TRIM_MODE_RPM
			needs_trim = [True for _ in range(num_trim_groups)]
			settle_timer = np.zeros(num_rotors)
			# A group shares a speed; each rotor keeps its direction of rotation.
			rotor_signs = np.copysign(1.0, omegas)
			if "T" not in flight_condition:
				raise ValueError("trim_mode 'rpm' needs the thrust to trim to as 'T', in N: at a fixed c_t it changes with the speed")

	radii = [vehicle.aircraft.rotors[rotor_idx].radius for rotor_idx in range(num_rotors)]

	average_theta_arrays = [np.zeros(C_T_len[r_idx]) for r_idx in range(num_trim_groups)]

	if trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
		trim_omegas = [np.asarray([abs(vehicle.input_state.rotor_inputs[r_idx].angular_velocity) for r_idx in collective_groups[trim_group]]).mean() for trim_group in range(num_trim_groups)]
		total_blades = [np.asarray([vehicle.aircraft.rotors[r_idx].blades.length() for r_idx in collective_groups[trim_group]]).sum() for trim_group in range(num_trim_groups)]
		trim_sigmas = [np.asarray([vehicle.aircraft.rotors[r_idx].solidity for r_idx in collective_groups[trim_group]]).mean() for trim_group in range(num_trim_groups)]
		trim_chords = [np.asarray([vehicle.aircraft.rotors[r_idx].blades[0].average_chord for r_idx in collective_groups[trim_group]]).mean() for trim_group in range(num_trim_groups)]
		#trim_radii = [np.asarray([vehicle.aircraft.rotors[r_idx].radius for r_idx in collective_groups[trim_group]]).mean() for trim_group in range(num_trim_groups)]
		trim_radii = [total_blades[trim_group]*trim_chords[trim_group]/trim_sigmas[trim_group] for trim_group in range(num_trim_groups)]
		
		trim_areas = [math.pi*trim_radii[trim_group]**2.0 for trim_group in range(num_trim_groups)]
		print(f'trim_omegas: {trim_omegas}')
		trim_norms = [(atmo.density*trim_areas[trim_group]*trim_radii[trim_group]**2.0*abs(trim_omegas[trim_group])**2.0) for trim_group in range(num_trim_groups)]
		print(f'trim_areas: {trim_areas}')
		print(f'trim_radii: {trim_radii}')
		print(f'trim_norms: {trim_norms}')
	elif trim_mode == TRIM_MODE_RPM:
		trim_norms = [(atmo.density*math.pi*radii[collective_groups[trim_group_idx][0]]**4.0*abs(omegas[collective_groups[trim_group_idx][0]])**2.0) for trim_group_idx in range(num_trim_groups)]

	c_t_bars = None
	c_mx_bars = None
	c_my_bars = None
	if "c_t" in flight_condition:
		trim = True
		c_t_bars = flight_condition["c_t"]

	elif "T" in flight_condition:
		trim = True
		if trim_mode == TRIM_MODE_COLLECTIVE:
			c_t_bars =  [flight_condition["T"][rotor_idx]/(atmo.density*math.pi*vehicle.aircraft.rotors[rotor_idx].radius**4.0*abs(omegas[rotor_idx])**2.0) for rotor_idx in range(num_rotors)]
		elif (trim_mode == TRIM_MODE_SHARED_COLLECTIVE) or (trim_mode == TRIM_MODE_RPM):
			#c_t_bars =  [flight_condition["T"][trim_group] for trim_group in range(num_trim_groups)]
			c_t_bars = [flight_condition["T"][trim_group]/trim_norms[trim_group] for trim_group in range(num_trim_groups)]
	
	

	if "c_mx" in flight_condition and "c_my" in flight_condition:
		moment_trim = True
		c_mx_bars = [flight_condition["c_mx"][rotor_idx]*atmo.density*math.pi*vehicle.aircraft.rotors[rotor_idx].radius**5.0*abs(omegas[rotor_idx])**2.0 for rotor_idx in range(num_rotors)]
		c_my_bars = [flight_condition["c_my"][rotor_idx]*atmo.density*math.pi*vehicle.aircraft.rotors[rotor_idx].radius**5.0*abs(omegas[rotor_idx])**2.0 for rotor_idx in range(num_rotors)]

	elif "Mx" in flight_condition and "My" in flight_condition:
		moment_trim = True
		c_mx_bars = flight_condition["Mx"]
		c_my_bars = flight_condition["My"]

		log_file.write(f'c_mx_bars: {c_mx_bars}, c_my_bars: {c_my_bars}\n')

	if "trim_algo" in flight_condition:
		trim_algo = flight_condition["trim_algo"]
	elif "trim_algo" in computational_parameters:
		trim_algo = computational_parameters["trim_algo"]

	#Ks = 0.4*np.ones(num_trim_groups)
	if trim_mode == TRIM_MODE_RPM:
		Ks = 0.00005*np.ones(num_trim_groups)
		taus = 0.0000001*np.ones(num_trim_groups)
		error = np.ones((num_trim_groups, 3))
		for trim_group_idx in range(num_trim_groups):
			average_C_T_arrays[collective_groups[trim_group_idx][0]][:] = flight_condition["T"][trim_group_idx]/(atmo.density*math.pi*radii[collective_groups[trim_group_idx][0]]**4.0*abs(omegas[collective_groups[trim_group_idx][0]])**2.0)
			#average_Ts[collective_groups[trim_group_idx][0]] = flight_condition["T"][trim_group_idx]
		#Ks = 10*np.ones(num_trim_groups)
		#taus = 20*np.ones(num_trim_groups)
	elif trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
		Ks = 1000*np.ones(num_trim_groups)
		#Ks = 0.01*np.ones(num_trim_groups)
		taus = 0.4*np.ones(num_trim_groups)
	else:
		Ks = 0.4*np.ones(num_trim_groups)
		taus = 4*np.ones(num_trim_groups)
	#taus = 0.4*np.ones(num_trim_groups)
	moment_Ks = np.ones((num_rotors, 2))
	moment_taus = np.ones((num_rotors, 2))

	# HART II aerodas constants
	moment_Ks[0, 0] = 0.3
	moment_Ks[0, 1] = 0.3

	moment_taus[0, 0] = 2.5
	moment_taus[0, 1] = 2.5

	thetas = np.zeros((num_trim_groups, 2))
	betas = np.zeros((num_rotors, max(num_blades), 2))
	
	last_thetas = np.zeros(num_trim_groups)
	moment_thetas = np.zeros((num_rotors, 2*2))

	theta_1s = np.zeros(num_rotors)
	theta_1c = np.zeros(num_rotors)

	# Prescribed cyclic pitch, in degrees per rotor, in the rotor's own
	# azimuth: theta = theta_0 + theta_1c cos(psi) + theta_1s sin(psi). It is
	# held when the hub moments are not trimmed, and is the starting point
	# when they are.
	if 'theta_1c' in flight_condition:
		theta_1c[:] = np.asarray(flight_condition['theta_1c'], dtype=float)*(math.pi/180.0)
	if 'theta_1s' in flight_condition:
		theta_1s[:] = np.asarray(flight_condition['theta_1s'], dtype=float)*(math.pi/180.0)
	moment_thetas[:, 1] = theta_1s
	moment_thetas[:, 3] = theta_1c

	rotor_phases = [0 for _ in range(num_rotors)]

	for rotor_idx in range(num_trim_groups):
		last_thetas[rotor_idx] = 10000
		if trim_mode == TRIM_MODE_COLLECTIVE:
			thetas[rotor_idx, 1] = vehicle.input_state.rotor_inputs[rotor_idx].blade_pitches[0]
		elif trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
			thetas[rotor_idx, 1] = vehicle.input_state.rotor_inputs[ collective_groups[rotor_idx][0]].blade_pitches[0]
		if trim_mode == TRIM_MODE_RPM:
			thetas[rotor_idx, 1] = abs(vehicle.input_state.rotor_inputs[collective_groups[rotor_idx][0]].angular_velocity)

	rotor_trim_group = list(range(num_rotors))
	if trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
		rotor_trim_group = [None]*num_rotors
		for trim_group, group in enumerate(collective_groups):
			for rotor_idx in group:
				rotor_trim_group[rotor_idx] = trim_group
	fixed_blade_pitches = [
		[get_blade_pitch(vehicle.input_state, rotor_idx, blade_idx) for blade_idx in range(num_blades[rotor_idx])]
		for rotor_idx in range(num_rotors)
	]

	curr_c_ts = np.zeros(num_rotors)
	curr_forces = np.zeros(num_trim_groups)
	#current_ac_forces = Vec4(0)

	curr_c_mxs = np.zeros(num_rotors)
	curr_c_mys = np.zeros(num_rotors)

	last_wake_points = [None for _ in range(num_rotors)]
	last_C_T = [100 for _ in range(num_rotors)]
	last_ac_fz = 10000
	last_C_Mx = [100 for _ in range(num_rotors)]
	last_C_My = [100 for _ in range(num_rotors)]

	wake_l2 = [1000 for _ in range(num_rotors)]
	sim_done = False
	converged = False
	converged_revolutions = 0
	iteration = 0
	acoustic_iteration = 0
	spanwise_element_iteration = 0#[0 for _ in range(num_rotors)]
	aoa_update_iter = 0

	start_time = time.perf_counter_ns()

	theta_3 = 0
	psi_3 = 0

	temp_wake_array_x = np.zeros(wake_lengths[0])
	temp_wake_array_y = np.zeros(wake_lengths[0])
	temp_wake_array_z = np.zeros(wake_lengths[0])
	temp_wake_array_r_c = np.zeros(wake_lengths[0])

	temp_wake_array_x_ts = [[np.zeros(wake_lengths[r_idx]) for _ in range(num_blades[r_idx])] for r_idx in range(num_rotors)]
	temp_wake_array_y_ts = [[np.zeros(wake_lengths[r_idx]) for _ in range(num_blades[r_idx])] for r_idx in range(num_rotors)]
	temp_wake_array_z_ts = [[np.zeros(wake_lengths[r_idx]) for _ in range(num_blades[r_idx])] for r_idx in range(num_rotors)]

	track_wake_element = 'element_trajectories' in results
	track_span_element = 'spanwise_time_series' in results
	track_piv_window = 'piv_window' in results
	# Every blade's spanwise normal and in-plane loads over the output
	# revolutions, for hub loads such as the in-plane force and the flap
	# hinge moment.
	track_blade_loads = bool(results.get('blade_load_history', False))
	track_fuselage = fuselage is not None and (write_wake or bool(results.get('fuselage_pressure_history', False)))
	if fuselage is not None:
		vehicle.ac_state.set_fuselage_update(max(1, round(fuselage.update_angle/float(np.max(d_psi)))))

	start_recording = False
	done_recording = False

	target_span_elements = []
	target_span_chunk_index = []
	target_span_element_index = []

	if track_span_element:
		target_span_elements = results['spanwise_time_series']

		target_span_chunk_index = [[0 for _ in range(len(target_span_elements))] for _ in range(num_rotors)]
		target_span_element_index = [[0 for _ in range(len(target_span_elements))] for _ in range(num_rotors)]

		for t_idx, target_span_element in enumerate(target_span_elements):
			for rotor_idx in range(num_rotors):
				closest_element_dist = math.inf
				for chunk_idx in range(vehicle.aircraft.rotors[rotor_idx].blades[0].chunks.len()):
					for sub_idx in range(chunk_size()):
						element_dist = abs(target_span_element - vehicle.aircraft.rotors[rotor_idx].blades[0].chunks[chunk_idx].r[sub_idx])
						if element_dist < closest_element_dist:
							target_span_chunk_index[rotor_idx][t_idx] = chunk_idx
							target_span_element_index[rotor_idx][t_idx] = sub_idx
							closest_element_dist = element_dist

	collective_pitch_array = np.zeros((num_rotors, recorded_samples))
	if track_blade_loads:
		blade_load_dC_T = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_dC_Db = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_azimuth = np.zeros((num_rotors, max(num_blades), recorded_samples))
		blade_load_u_t = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_u_r = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_dC_R = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_totals = np.zeros((num_rotors, max(num_blades), recorded_samples, 5))
		blade_load_u_p = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
		blade_load_aoa_eff = np.zeros((num_rotors, max(num_blades), recorded_samples, elements))
	cos_pitch_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	sin_pitch_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	hhc_pitch_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	blade_flapping_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	blade_flapping_der_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	elastic_twist_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	blade_twist_array = np.zeros((num_rotors, max(num_blades), recorded_samples))
	blade_twist_azimuth = np.zeros((num_rotors, max(num_blades), recorded_samples))

	# Nitya: checking if these gets stored in the matlab file!

	class Interaction:
		def __init__(self):
			self.t = []
			self.blade_idx = []
			self.wake_idx = []
			self.directionVec_bv = []
			self.secIdx = []
			self.vortex_directionVec = []
			self.blade_directionVec = []
			self.normalVec = []
			self.missDist = []
			self.missDist2 = []
			self.gamma = []
			self.Cd = []
			self.r_c = []
			self.l = []
			self.secLen = []
			self.a0 = []
			self.b_e = []
			self.psi = []
			self.ID = []
			self.tipV_idx = []
			self.gamma0 = 0.0
			self.gamma00 = []
			self.Uref = []
			self.L0 = []
			self.rotorIdx = []

	class interaction_plot:
		def __init__(self):
			self.ID = []
			self.psi = []
			self.secIdx = []
			self.rotorIdx = []
			self.tipV_idx = []
	
	BWI_plot =  [[[interaction_plot() for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(recorded_samples)]
	print(len(BWI_plot), len(BWI_plot[0]), len(BWI_plot[0][0]))

	temp_u_p = np.zeros(elements)
	temp_dC_T = np.zeros(elements)
	temp_buffer = np.zeros(elements)
	blade_inflow_distribution = np.zeros((num_rotors, max(num_blades), elements))
	blade_loading_distribution = np.zeros((num_rotors, max(num_blades), elements))

	blade_induced_drag_distribution = np.zeros((num_rotors, max(num_blades), elements))
	blade_profile_drag_distribution = np.zeros((num_rotors, max(num_blades), elements))
	blade_dynamic_aoa_distribution = np.zeros((num_rotors, max(num_blades), elements))

	target_y_slices = []
	piv_slices = []
	piv_window_x = []
	piv_window_z = []
	if track_piv_window:
		piv_slices = results["piv_window"]["y"]
		piv_window_x = results["piv_window"]["x"]
		piv_window_z = results["piv_window"]["z"]
	
	if track_wake_element:
		target_y_slices = results['element_trajectories']

	convergence_rev_multiple = 1
	if "convergence_rev_multiple" in computational_parameters:
		convergence_rev_multiple = computational_parameters["convergence_rev_multiple"]

	span_element_loading = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_af_loading = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_aoa_eff = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_aoa = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_up = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_inflow_angle = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_theta = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_gamma = np.zeros((num_rotors, len(target_span_elements), int(convergence_rev_multiple*iter_per_rev)))
	span_element_azimuth = np.zeros((num_rotors, int(convergence_rev_multiple*iter_per_rev)))
	# Azimuth, in degrees, of the recorded blade when its loads were computed,
	# in OpenCOPTER's convention (rotor input azimuth plus blade offset).
	span_element_blade_azimuth = np.zeros((num_rotors, int(convergence_rev_multiple*iter_per_rev)))

	wake_element_index = np.zeros((num_rotors, len(target_y_slices)), dtype=int)
	piv_window_index = np.zeros((num_rotors, max(num_blades), len(piv_slices)), dtype=int)
	wake_element_blade = np.zeros((num_rotors, len(target_y_slices)), dtype=int)
	wake_element_found = [[False for _ in range(len(target_y_slices))] for _ in range(num_rotors)]

	wake_element_trajectory = np.zeros((num_rotors, len(target_y_slices), 2, recorded_samples))
	wake_element_core_size = np.zeros((num_rotors, len(target_y_slices), recorded_samples))
	
	wake_element_piv = np.zeros((num_rotors, max(num_blades), len(piv_slices), 2, recorded_samples))

	if num_wings != 0:
		span_chunks = vehicle.aircraft.wings[0].wing_parts[0].chunks.len()
		chord_pts = vehicle.aircraft.wings[0].wing_parts[0].ctrl_chunks.len()/span_chunks
		wing_up = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()) , int(chord_pts), int(convergence_rev_multiple*iter_per_rev)))
		wing_ut = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()) , int(chord_pts), int(convergence_rev_multiple*iter_per_rev)))
		wing_gamma = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()) , int(chord_pts), int(convergence_rev_multiple*iter_per_rev)))
		wing_A_kl = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()) , int(chord_pts), int(convergence_rev_multiple*iter_per_rev)))
		wing_part_dC_L = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()), int(convergence_rev_multiple*iter_per_rev)))
		wing_part_span_dist = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()), int(convergence_rev_multiple*iter_per_rev)))
		wing_part_dC_L_dim = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(span_chunks*chunk_size()), int(convergence_rev_multiple*iter_per_rev)))
		wing_part_CL = np.zeros((vehicle.aircraft.wings[0].wing_parts.len(), int(convergence_rev_multiple*iter_per_rev)))

	actual_wake_history = [wake_lengths[r_idx] if wake_lengths[r_idx]%chunk_size() == 0 else wake_lengths[r_idx] + (chunk_size() - wake_lengths[r_idx]%chunk_size()) for r_idx in range(num_rotors)]
	#wake_trajectory_timehistories = [np.zeros((int((post_conv_revolutions + 1)*iter_per_rev), num_blades[r_idx], 3, actual_wake_history[r_idx])) for r_idx in range(num_rotors)]

	wake_trail_iterations = max(actual_wake_history)

	convergence_type, convergence_orientation = convergence_settings(computational_parameters)
	# Whole revolutions, of the slowest rotor, here and below: the results are recorded by the revolution.
	run_for = math.ceil(flight_condition['run_for']) if convergence_type == 'run_for' else None
	# A run that does not meet its criterion by this revolution goes on to its results as it is.
	max_revolutions = math.ceil(computational_parameters.get('max_revolutions', max(200, 3*(wake_trail_iterations/iter_per_rev + 2))))

	if 'psi_3' in flight_condition:
		psi_3 = flight_condition['psi_3']*(math.pi/180.0)
	
	if 'theta_3' in flight_condition:
		theta_3 = flight_condition['theta_3']*(math.pi/180.0)

	blade_flapping = None
	# The flapping of single blades whose own hinge frame has a motion.
	own_blade_flapping = {}
	elastic_twist = None
	distributed_twist = {}

	# for rotor_idx in range(num_rotors):
	# 	#write_rotor_vtu(f"{vtu_output_path}/rotor", 1000000000, rotor_idx, vtk_rotors[rotor_idx], vehicle.ac_state.rotor_states[rotor_idx], vehicle.input_state.rotor_inputs[rotor_idx], vehicle.aircraft.rotors[rotor_idx])
	# 	write_rotor_vtu(f"{vtu_output_path}/rotor", 1000000000, rotor_idx, vtk_rotors[rotor_idx], vehicle.ac_state.rotor_states[rotor_idx], vehicle.aircraft.rotors[rotor_idx])
	
	convergence_rev_multiple = 1
	if "convergence_rev_multiple" in computational_parameters:
		convergence_rev_multiple = computational_parameters["convergence_rev_multiple"]

	for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
		wopwop_motion[rotor.frame.name]["omega"] = vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity

	max_l2 = 1000
	average_step = 0
	if do_compute:

		for m in flight_condition["motion"]:
			if 'blade_element_func' in m:
				if m['blade_element_func'] == 'flapping':
					hinges = [name for name in wopwop_motion if m['frame'] in (name, name[0:-2])]
					axis_y = wopwop_motion[hinges[0]]["vector"][1] if hinges else 1.0
					flapping = lambda az, a=m['cos'], b=m.get('sin', []), axis_y=axis_y: upward_flapping_at_azimuth(a, b, axis_y, az)
					# The blades of the hinges it moves; of every rotor when none is found.
					own_blades = [blade for name in hinges or [m['frame']] for blade in blades_below_frame(vehicle.aircraft, name)]
					for own_blade in own_blades:
						own_blade_flapping[own_blade] = flapping
					if not own_blades:
						blade_flapping = flapping
				elif m['blade_element_func'] == 'pitching':
					elastic_twist = lambda az, a=m['cos'], b=m.get('sin', []): elastic_twist_at_azimuth(a, b, az)

		# Prescribed elastic twist of a rotor's blades, linear in r/R from
		# zero at r_start (default the centre, and zero inboard of it): a
		# Fourier series in the standard azimuth (0 downstream), radians at the
		# tip. An entry with a blade is for that blade alone; entries add up.
		rotor_names = [rotor.frame.name for rotor in vehicle.aircraft.rotors]
		for twist in flight_condition.get('elastic_twist', []):
			if twist['rotor'] not in rotor_names:
				raise ValueError(f"elastic_twist rotor must name a rotor frame ({rotor_names}), not {twist['rotor']!r}")
			r_start = float(twist.get('r_start', 0.0))
			if not 0.0 <= r_start < 1.0:
				raise ValueError(f"elastic_twist r_start must be from 0 to below 1, not {r_start}")
			rotor_idx = rotor_names.index(twist['rotor'])
			blades = range(num_blades[rotor_idx])
			if 'blade' in twist:
				if twist['blade'] not in blades:
					raise ValueError(f"elastic_twist blade must be from 0 to {num_blades[rotor_idx] - 1}, not {twist['blade']!r}")
				blades = [twist['blade']]
			for blade_idx in blades:
				distributed_twist.setdefault((rotor_idx, blade_idx), []).append((list(twist['cos']), list(twist.get('sin', [])), r_start))

		z_loading = np.zeros(elements, dtype=np.single)
		radial_loading = np.zeros(elements)
		y_loading = np.zeros(elements, dtype=np.single)
		aoa_array = np.zeros(elements, dtype=np.single)
		u_t = np.zeros(elements, dtype=np.single)
		u_p_array = np.zeros(elements, dtype=np.single)
		u = np.zeros(elements, dtype=np.single)

		if convergence_type == 'wake':
			for rotor_idx in range(num_rotors):
				if convergence_orientation == 'x':
					last_wake_points[rotor_idx] = np.asarray(get_wake_x_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))
				elif convergence_orientation == 'y':
					last_wake_points[rotor_idx] = np.asarray(get_wake_y_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))
				elif convergence_orientation == 'z':
					last_wake_points[rotor_idx] = np.asarray(get_wake_z_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))

		while not sim_done:
			#print("iteration: ", iteration)
			if (iteration > 0) and (iteration % int(convergence_rev_multiple*iter_per_rev) == 0):
				#print("rev = ", iteration/iter_per_rev)
				max_l2 = 0 if convergence_type == 'trim' else 1000
				for rotor_idx in range(num_rotors):
					if convergence_type == 'wake':
						wake_points = []
						if convergence_orientation == 'x':
							wake_points = np.asarray(get_wake_x_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))
						elif convergence_orientation == 'y':
							wake_points = np.asarray(get_wake_y_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))
						elif convergence_orientation == 'z':
							wake_points = np.asarray(get_wake_z_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[0]))

						wake_l2[rotor_idx] = np.sqrt(np.mean(np.power((wake_points - last_wake_points[rotor_idx]), 2.0)))

						last_wake_points[rotor_idx] = wake_points

						if "convergence_rotor" in computational_parameters:
							max_l2 = wake_l2[computational_parameters["convergence_rotor"]]
						else:
							max_l2 = np.abs(wake_l2).max()

					elif convergence_type == 'trim':
						# Means over a revolution, as the trim takes them.
						C_T_delta = np.abs(average_C_Ts[rotor_idx] - last_C_T[rotor_idx])
						C_Mx_delta = np.abs(average_C_Mxs[rotor_idx] - last_C_Mx[rotor_idx])
						C_My_delta = np.abs(average_C_Mys[rotor_idx] - last_C_My[rotor_idx])

						max_l2 = max([max_l2, C_T_delta, C_Mx_delta, C_My_delta])

						last_C_T[rotor_idx] = average_C_Ts[rotor_idx]
						last_C_Mx[rotor_idx] = average_C_Mxs[rotor_idx]
						last_C_My[rotor_idx] = average_C_Mys[rotor_idx]

				if (max_l2 is not None) and (max_l2 <= computational_parameters["convergence_criteria"]) and (iteration > (wake_trail_iterations + 2*iter_per_rev)):
					if not converged:
						log_file.write(f"Simulation reached convergence criteria: {max_l2}\n")

					converged = True

			if convergence_type == 'run_for':
				if not converged and iteration >= run_for*iter_per_rev:
					converged = True
					print("converged = ", converged)
			elif not converged and iteration >= max_revolutions*iter_per_rev:
				converged = True
				message = f"NOT CONVERGED after {max_revolutions:g} revolutions (max_revolutions): convergence_type '{convergence_type}' last changed by {max_l2}, above {computational_parameters['convergence_criteria']}; going on to the results"
				print(message)
				log_file.write(message + "\n")

			#if iteration % 1 == 0:
			if iteration % iter_per_rev == 0:
				now = time.perf_counter_ns()
				elapsed = now - start_time

				cyclic_inputs = ""
				if moment_trim:
					cyclic_inputs = ''.join([f' θ1c_{rotor_idx}: {average_theta_1c[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])+''.join([f' θ1s_{rotor_idx}: {average_theta_1s[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])

				if trim_mode == TRIM_MODE_COLLECTIVE:
					log_file.write(
						f'{elapsed/(1000**3):.5f}: rotor rev: {iteration/iter_per_rev:.3f},'
						+f'{average_step/(1000**3):.5f}: '
						+''.join([f' C_T{rotor_idx}: {average_C_Ts[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' T{rotor_idx}: {average_Ts[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' P{rotor_idx}: {average_Qs[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' Mx_{rotor_idx}: {average_Mxs[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' My_{rotor_idx}: {average_Mys[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' θ{rotor_idx}: {average_theta[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' θmin{rotor_idx}: {min_theta[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' θmax{rotor_idx}: {max_theta[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' θRMS{rotor_idx}: {theta_rms[rotor_idx]*(180.0/math.pi):.4f},' for rotor_idx in range(num_rotors)])
						+cyclic_inputs
						+''.join([f' χ{rotor_idx}: {average_chis[rotor_idx]:.2f},' for rotor_idx in range(num_rotors)])
						+f' combined_C_T: {average_C_Ts.sum():.5f}, max L_2: {max_l2}\n'
					)
				elif trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
					log_file.write(
						f'{elapsed/(1000**3):.5f}: rotor rev: {iteration/iter_per_rev:.3f},'
						+''.join([f' C_T{rotor_idx}: {average_C_Ts[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' T{trim_group}: {curr_forces[trim_group]*trim_norms[trim_group]:.4f},' for trim_group in range(num_trim_groups)])
						+''.join([f' P{rotor_idx}: {average_Qs[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' θ{trim_group}: {average_theta[trim_group]*(180.0/math.pi):.4f},' for trim_group in range(num_trim_groups)])
						+''.join([f' θmin{trim_group}: {min_theta[trim_group]*(180.0/math.pi):.4f},' for trim_group in range(num_trim_groups)])
						+''.join([f' θmax{trim_group}: {max_theta[trim_group]*(180.0/math.pi):.4f},' for trim_group in range(num_trim_groups)])
						+''.join([f' θRMS{trim_group}: {theta_rms[trim_group]*(180.0/math.pi):.4f},' for trim_group in range(num_trim_groups)])
						+cyclic_inputs
						+''.join([f' χ{rotor_idx}: {average_chis[rotor_idx]:.2f},' for rotor_idx in range(num_rotors)])
						+f' max L_2: {max_l2}\n'
						#+f' combined_C_T: {average_C_Ts.sum():.5f}, max L_2: {max_l2}\n'
					)
				elif trim_mode == TRIM_MODE_RPM:
					log_file.write(
						f'{elapsed/(1000**3):.5f}: rotor rev: {iteration/iter_per_rev:.3f},'
						+''.join([f' C_T{rotor_idx}: {average_C_Ts[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' T{trim_group_idx}: {np.sum([average_Ts[rotor_idx] for rotor_idx in collective_groups[trim_group_idx]]):.4f},' for trim_group_idx in range(num_trim_groups)])
						+''.join([f' P{rotor_idx}: {average_Qs[rotor_idx]:.4f},' for rotor_idx in range(num_rotors)])
						+''.join([f' Ω{rotor_idx}: {vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity*9.5493:.4f},' for rotor_idx in range(num_rotors)])
						+cyclic_inputs
						+''.join([f' χ{rotor_idx}: {average_chis[rotor_idx]:.2f},' for rotor_idx in range(num_rotors)])
						+f' max L_2: {max_l2}\n'
						#+f' combined_C_T: {average_C_Ts.sum():.5f}, max L_2: {max_l2}\n'
					)

				average_step = 0
				# log_file.write(f'theta: {[theta*(180.0/math.pi) for theta in get_theta(vehicle.ac_state.rotor_states[0].blade_states[0])]}\n')
				# log_file.write(f'aoa: {[aoa*(180.0/math.pi) for aoa in get_aoa(vehicle.ac_state.rotor_states[0].blade_states[0])]}\n')
				# log_file.write(f'aoa_eff: {[aoa*(180.0/math.pi) for aoa in get_aoa_eff(vehicle.ac_state.rotor_states[0].blade_states[0])]}\n')
				# log_file.write(f'inflow_angle: {[aoa*(180.0/math.pi) for aoa in get_inflow_angle(vehicle.ac_state.rotor_states[0].blade_states[0])]}\n')
				# log_file.write(f'u_p: {get_u_p(vehicle.ac_state.rotor_states[0].blade_states[0])}\n')
				# log_file.write(f'u_t: {get_u_t(vehicle.ac_state.rotor_states[0].blade_states[0])}\n')
				# log_file.write(f'gamma: {get_gamma(vehicle.ac_state.rotor_states[0].blade_states[0])}\n')
				# log_file.write(f'd_gamma: {get_d_gamma(vehicle.ac_state.rotor_states[0].blade_states[0])}\n')
				# log_file.write(f'dC_T: {get_dC_T(vehicle.ac_state.rotor_states[0].blade_states[0])}\n')

				start_time = now
				log_file.flush()

				if converged and not sim_done:
					if converged_revolutions >= post_conv_revolutions:
						sim_done = True

					converged_revolutions = converged_revolutions + 1

			basic_aircraft_rotor_dynamics(vehicle.input_state, dt)

			for motion_lambda in vehicle.motion_lambdas:
				motion_lambda(vehicle.input_state.rotor_inputs)

			if trim_mode == TRIM_MODE_RPM:
				applied_collective = [pitch[0] for pitch in fixed_blade_pitches]
			else:
				applied_collective = thetas[:, 1].copy()
			if converged:
				applied_theta_1c = theta_1c.copy()
				applied_theta_1s = theta_1s.copy()

			# Apply the controls at the azimuth advanced above, before computing loads.
			for rotor_idx in range(num_rotors):
				rotor_input = vehicle.input_state.rotor_inputs[rotor_idx]
				for blade_idx in range(num_blades[rotor_idx]):
					azimuth = rotor_input.azimuth + vehicle.aircraft.rotors[rotor_idx].blades[blade_idx].azimuth_offset
					if trim_mode == TRIM_MODE_RPM or rotor_trim_group[rotor_idx] is None:
						collective = fixed_blade_pitches[rotor_idx][blade_idx]
					else:
						collective = applied_collective[rotor_trim_group[rotor_idx]]
					pitch = collective
					# d(pitch)/d(azimuth), for the section's pitch rate.
					pitch_star = 0.0
					# Only collective trim flies cyclic, 3/rev HHC and the
					# prescribed elastic twist; shared-collective and RPM
					# trim fly the collective alone, as they always have.
					if trim_mode == TRIM_MODE_COLLECTIVE:
						pitch += (theta_1c[rotor_idx]*math.cos(azimuth)
								  + theta_1s[rotor_idx]*math.sin(azimuth)
								  + theta_3*math.cos(3.0*azimuth - (psi_3 - math.pi)))
						pitch_star += (theta_1s[rotor_idx]*math.cos(azimuth)
									   - theta_1c[rotor_idx]*math.sin(azimuth)
									   - 3.0*theta_3*math.sin(3.0*azimuth - (psi_3 - math.pi)))
						if rotor_idx == 0 and elastic_twist:
							twist, twist_star = elastic_twist(azimuth - math.pi)
							pitch += twist
							pitch_star += twist_star
					if ((rotor_idx == 1 and vehicle.name == "helinovi") or
							(rotor_idx == 0 and vehicle.name == "helinovi_tr")):
						delta_3 = math.radians(flight_condition["delta_3"])
						# The hinge pitches a blade down as it flaps up.
						pitch -= (1 if blade_idx == 0 else -1)*math.tan(delta_3)*betas[rotor_idx, 0, 0]
						# betas[..., 1] is by |omega| t, not the signed azimuth.
						pitch_star -= (1 if blade_idx == 0 else -1)*math.tan(delta_3)*betas[rotor_idx, 0, 1]*math.copysign(1.0, rotor_input.angular_velocity)
					elif (flapping := own_blade_flapping.get((rotor_idx, blade_idx), blade_flapping)) is not None:
						# rad/s, positive up.
						_, flap_rate = flapping(azimuth)
						rotor_input.blade_flapping_rate[blade_idx] = rotor_input.angular_velocity*flap_rate
					set_blade_pitch(vehicle.input_state, rotor_idx, blade_idx, pitch)
					set_blade_pitch_rate(vehicle.input_state, rotor_idx, blade_idx, rotor_input.angular_velocity*pitch_star)
					if (rotor_idx, blade_idx) in distributed_twist:
						r_blade = np.asarray(get_r(vehicle.aircraft.rotors[rotor_idx].blades[blade_idx]), dtype=float)
						deflection = np.zeros_like(r_blade)
						deflection_star = np.zeros_like(r_blade)
						for twist_cos, twist_sin, r_start in distributed_twist[rotor_idx, blade_idx]:
							tip_twist, tip_twist_star = elastic_twist_at_azimuth(twist_cos, twist_sin, azimuth - math.pi)
							# Over the tip twist: r/R when r_start is 0.
							shape = np.maximum(r_blade - r_start, 0.0)/(1.0 - r_start)
							deflection += tip_twist*shape
							deflection_star += tip_twist_star*shape
						set_blade_twist_deflection(vehicle.input_state, rotor_idx, blade_idx, deflection.tolist())
						set_blade_twist_rate(vehicle.input_state, rotor_idx, blade_idx, (rotor_input.angular_velocity*deflection_star).tolist())

			if converged and fuselage is not None and acoustic_iteration == 0:
				# Smooth loads for the acoustics, and pressures at every step.
				vehicle.ac_state.set_fuselage_update(1)

			step_start = time.perf_counter_ns()

			# print('before step iteration:', iteration)

			step(vehicle.ac_state, vehicle.aircraft, vehicle.input_state, vehicle.wake_history, atmo, iteration, dt, trackBWIevents, converged)
			average_step = average_step + (time.perf_counter_ns() - step_start)
			# print('after step iteration:', iteration)
			
			# for rotor_idx in range(num_rotors):
			# 	for blade_idx in range(num_rotors):
			# 		for rotor_idx_2 in range(num_rotors):

			# 			len1 = vehicle.wake_history.history[0].rotor_wakes[rotor_idx].interaction_perRotor[rotor_idx_2].blade_vortex_interaction.length()
			# 			len2 = vehicle.wake_history.history[0].rotor_wakes[rotor_idx].interaction_perRotor[rotor_idx_2].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length()
			
			if any(math.isnan(rotor_state.C_T) for rotor_state in vehicle.ac_state.rotor_states):
				raise FloatingPointError("Simulation failed: Encountered NaN in rotor thrust")
			
			average_F_arrays[0,iteration % C_T_len.max()] = vehicle.ac_state.forces[0]
			average_F_arrays[1,iteration % C_T_len.max()] = vehicle.ac_state.forces[1]
			average_F_arrays[2,iteration % C_T_len.max()] = vehicle.ac_state.forces[2]

			average_Fs[0] = average_F_arrays[0,:].mean()
			average_Fs[1] = average_F_arrays[1,:].mean()
			average_Fs[2] = average_F_arrays[2,:].mean()

			for rotor_idx, rotor_state in enumerate(vehicle.ac_state.rotor_states):
				
				average_C_T_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = rotor_state.C_T
				average_C_Q_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = rotor_state.C_Q
				average_C_Mx_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = rotor_state.C_Mx
				average_C_My_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = rotor_state.C_My
				average_chi_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = vehicle.inflows[rotor_idx].wake_skew()*180.0/math.pi
				
				if trim_mode == TRIM_MODE_COLLECTIVE:
					average_theta_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = thetas[rotor_idx,1]
				average_theta_1c_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = theta_1c[rotor_idx]
				average_theta_1s_arrays[rotor_idx][iteration % C_T_len[rotor_idx]] = theta_1s[rotor_idx]

				average_C_Ts[rotor_idx] = np.sum(average_C_T_arrays[rotor_idx])/C_T_len[rotor_idx]
				average_C_Mxs[rotor_idx] = np.sum(average_C_Mx_arrays[rotor_idx])/C_T_len[rotor_idx]
				average_C_Mys[rotor_idx] = np.sum(average_C_My_arrays[rotor_idx])/C_T_len[rotor_idx]
				average_C_Qs[rotor_idx] = np.sum(average_C_Q_arrays[rotor_idx])/C_T_len[rotor_idx]

				if trim_mode == TRIM_MODE_COLLECTIVE:
					average_theta[rotor_idx] = np.sum(average_theta_arrays[rotor_idx])/C_T_len[rotor_idx]
					min_theta[rotor_idx] = average_theta_arrays[rotor_idx].min()
					max_theta[rotor_idx] = average_theta_arrays[rotor_idx].max()
					theta_rms[rotor_idx] = np.sqrt(np.power(average_theta_arrays[rotor_idx], 2.0).mean())

				average_theta_1c[rotor_idx] = np.sum(average_theta_1c_arrays[rotor_idx])/C_T_len[rotor_idx]
				average_theta_1s[rotor_idx] = np.sum(average_theta_1s_arrays[rotor_idx])/C_T_len[rotor_idx]

				average_Ts[rotor_idx] = average_C_Ts[rotor_idx]*atmo.density*math.pi*radii[rotor_idx]**4.0*abs(omegas[rotor_idx])**2.0
				average_Mxs[rotor_idx] = average_C_Mxs[rotor_idx]*atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**2.0
				average_Mys[rotor_idx] = -average_C_Mys[rotor_idx]*atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**2.0
				average_Qs[rotor_idx] = average_C_Qs[rotor_idx]*atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**3.0

				average_chis[rotor_idx] = np.sum(average_chi_arrays[rotor_idx])/C_T_len[rotor_idx]

			if trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
				for trim_group in range(num_trim_groups):
					average_theta_arrays[trim_group][iteration % C_T_len[trim_group]] = thetas[trim_group,1]
					average_theta[trim_group] = np.sum(average_theta_arrays[trim_group])/C_T_len[trim_group]
					min_theta[trim_group] = average_theta_arrays[trim_group].min()
					max_theta[trim_group] = average_theta_arrays[trim_group].max()
					theta_rms[trim_group] = np.sqrt(np.power(average_theta_arrays[trim_group], 2.0).mean())

			if moment_trim:
				for rotor_idx, rotor_state in enumerate(vehicle.ac_state.rotor_states):
					curr_c_mxs[rotor_idx] = rotor_state.C_Mx*atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**2.0
					curr_c_mys[rotor_idx] = rotor_state.C_My*atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**2.0
				
				def moment_trim_ode(theta, tau, c_mx_bar, c_my_bar, K, curr_c_mx, curr_c_my, N, rotor_idx):
					a = 8.0/(math.pi*vehicle.aircraft.rotors[rotor_idx].solidity)
					b = flight_condition['moment_trim_const'][rotor_idx]*(1.0/(math.pi*vehicle.aircraft.rotors[rotor_idx].solidity))
					return np.asarray([
						1.0/(tau[0])*(K[0]*(-a*(c_mx_bar - curr_c_mx)/N + b*(c_my_bar - curr_c_my)/N) - theta[0]),
						theta[0],
						-1.0/(tau[1])*(K[1]*(a*(c_my_bar - curr_c_my)/N + b*(c_mx_bar - curr_c_mx)/N) + theta[2]),
						theta[2]
					])

				for rotor_idx, rotor_state in enumerate(vehicle.ac_state.rotor_states):
					N = atmo.density*math.pi*radii[rotor_idx]**5.0*abs(omegas[rotor_idx])**2.0

					moment_thetas[rotor_idx,:] = moment_thetas[rotor_idx,:] + dt*abs(omegas[rotor_idx])*moment_trim_ode(moment_thetas[rotor_idx,:], moment_taus[rotor_idx,:], c_mx_bars[rotor_idx], c_my_bars[rotor_idx], moment_Ks[rotor_idx,:], curr_c_mxs[rotor_idx], -curr_c_mys[rotor_idx], N, rotor_idx)
					theta_1s[rotor_idx] = moment_thetas[rotor_idx,1]
					theta_1c[rotor_idx] = moment_thetas[rotor_idx,3]

			if trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
				for trim_group in range(num_trim_groups):
					curr_forces[trim_group] = average_Fs[collective_force_components[trim_group]]/trim_norms[trim_group]
					
			if trim:
				for trim_group_idx in range(num_trim_groups):
					if trim_mode == TRIM_MODE_RPM:
						c_t_bars[trim_group_idx] = flight_condition["T"][trim_group_idx]#/(atmo.density*math.pi*radii[trim_group_idx]**4.0*abs(omegas[trim_group_idx])**2.0)
						#c_t_bars[trim_group_idx] = flight_condition["T"][trim_group_idx]/(atmo.density*math.pi*radii[collective_groups[trim_group_idx][0]]**4.0*abs(omegas[collective_groups[trim_group_idx][0]])**2.0)
						v = [vehicle.ac_state.rotor_states[rotor_idx].C_T*(atmo.density*math.pi*radii[rotor_idx]**4.0*abs(omegas[rotor_idx])**2.0) for rotor_idx in collective_groups[trim_group_idx]]
						#v = [vehicle.ac_state.rotor_states[rotor_idx].C_T for rotor_idx in collective_groups[trim_group_idx]]
						#print(f"trim_group_idx: {trim_group_idx} collective_groups[trim_group_idx]: {collective_groups[trim_group_idx]} v: {v}")
						curr_c_ts[trim_group_idx] = np.sum(v)
						#curr_c_ts[trim_group_idx] = np.sum([vehicle.ac_state.rotor_states[rotor_idx].C_T for rotor_idx in collective_groups[trim_group_idx]])
					else:
						curr_c_ts[trim_group_idx] = vehicle.ac_state.rotor_states[trim_group_idx].C_T

				def trim_ode(theta, tau, c_t_bar, K, curr_c_t):
					return np.asarray([
						1/tau*(K*6/(2.0*math.pi*vehicle.aircraft.rotors[0].solidity)*(c_t_bar - curr_c_t) - theta[0]),
						theta[0]
					])

				if trim_mode == TRIM_MODE_COLLECTIVE:
					for rotor_idx, rotor_state in enumerate(vehicle.ac_state.rotor_states):
						if trim_algo == 'he':
							thetas[rotor_idx,:] = thetas[rotor_idx,:] + dt*abs(omegas[rotor_idx])*trim_ode(thetas[rotor_idx,:], taus[rotor_idx], c_t_bars[rotor_idx], Ks[rotor_idx], curr_c_ts[rotor_idx])
						elif trim_algo == 'lympany':
							thetas[rotor_idx,1] = thetas[rotor_idx,1] + 3.0/(math.pi*vehicle.aircraft.rotors[rotor_idx].solidity)*(c_t_bars[rotor_idx] - curr_c_ts[rotor_idx])
				elif trim_mode == TRIM_MODE_SHARED_COLLECTIVE:
					for trim_group in range(num_trim_groups):
						if trim_algo == 'he':
							thetas[trim_group,:] = thetas[trim_group,:] + dt*abs(np.mean(trim_omegas))*trim_ode(thetas[trim_group,:], taus[trim_group], c_t_bars[trim_group], Ks[trim_group], curr_forces[trim_group])
							print(f'c_t_bars[{trim_group}]: {c_t_bars[trim_group]}, curr_forces[{trim_group}]: {curr_forces[trim_group]} delta: {c_t_bars[trim_group] - curr_forces[trim_group]} thetas[{trim_group}, 1]: {thetas[trim_group, 1]*(180.0/math.pi)}')
						elif trim_algo == 'lympany':
							thetas[trim_group, 1] = thetas[trim_group, 1] + 3.0/(math.pi*vehicle.aircraft.rotors[collective_groups[trim_group][0]].solidity)*(c_t_bars[trim_group] - curr_forces[trim_group])
							print(f'c_t_bars[{trim_group}]: {c_t_bars[trim_group]}, curr_forces[{trim_group}]: {curr_forces[trim_group]} delta: {c_t_bars[trim_group] - curr_forces[trim_group]} thetas[{trim_group}, 1]: {thetas[trim_group, 1]*(180.0/math.pi)}')
				elif trim_mode == TRIM_MODE_RPM:
					if (iteration % 1 == 0) and not converged:
						for trim_group_idx in range(num_trim_groups):
							if needs_trim[trim_group_idx]:
								error[trim_group_idx, 2] = error[trim_group_idx, 1]
								error[trim_group_idx, 1] = error[trim_group_idx, 0]
								error[trim_group_idx, 0] = c_t_bars[trim_group_idx] - curr_c_ts[trim_group_idx]

								de = 1/(2*dt)*(3.0*error[trim_group_idx, 0] - 4*error[trim_group_idx, 1] + error[trim_group_idx, 2])

								thetas[trim_group_idx,1] = thetas[trim_group_idx,1] + Ks[trim_group_idx]*error[trim_group_idx, 0] + de*taus[trim_group_idx]

			if trim_mode == TRIM_MODE_RPM:
				if (iteration % 1 == 0) and not converged:
					for trim_group_idx in range(num_trim_groups):
						if needs_trim[trim_group_idx]:

							for rotor_idx in collective_groups[trim_group_idx]:
								omegas[rotor_idx] = rotor_signs[rotor_idx]*thetas[trim_group_idx, 1]
								vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity = omegas[rotor_idx]

							if iteration > wake_trail_iterations:
								c_t_delta = np.sum([average_Ts[rotor_idx] for rotor_idx in collective_groups[trim_group_idx]]) - c_t_bars[trim_group_idx]

								if abs(c_t_delta/c_t_bars[trim_group_idx]) <= 0.05:

									vehicle.input_state.rotor_inputs[rotor_idx].angular_accel = 0
									settle_timer[trim_group_idx] = 0
						else:
							settle_timer[trim_group_idx] = settle_timer[trim_group_idx] + 1

							c_t_delta = np.sum([average_Ts[rotor_idx] for rotor_idx in collective_groups[trim_group_idx]]) - c_t_bars[trim_group_idx]
							if (abs(c_t_delta ) > 5.0e-5) and (settle_timer[trim_group_idx] >= 2*iter_per_rev):
								print(f"Starting trim for rotor {trim_group_idx}")
								needs_trim[trim_group_idx] = True

				#if not converged:
				dt = computational_parameters['d_psi']*(math.pi/180.0)/np.max(np.abs(np.asarray(omegas)))
			numBladesArray = np.zeros(num_rotors, dtype=int)
			for rotor_idx, rotor_state in enumerate(vehicle.ac_state.rotor_states):
				
				numBladesArray[rotor_idx] = rotor_state.blade_states.length()
				# print(numBladesArray)
				if ((rotor_idx == 1) and (vehicle.name == "helinovi")) or ((rotor_idx == 0) and (vehicle.name == "helinovi_tr")):
					# The two blades teeter as one, by beta where blade 0 is and -beta
					# where blade 1 is, positive up. Half the difference of their
					# moments about the hub (over rho pi R^3 (Omega R)^2) drives it
					# against the centrifugal force; the damping and the stiffness of
					# the pitch-flap coupling are in those moments. The Lock number
					# is rho a c R^4/I, a = 2 pi, with the chord at three quarters
					# of the radius.
					blade = vehicle.aircraft.rotors[rotor_idx].blades[0]
					chord = np.interp(0.75, get_r(blade), get_chord(blade))
					moment = 0.5*(rotor_state.blade_states[0].C_My - rotor_state.blade_states[1].C_My)
					gamma = flight_condition["lock_number"][rotor_idx]
					delta_3 = flight_condition["delta_3"]*(math.pi/180.0)

					# By |omega| t; the rate first, or the undamped motion would grow.
					d_psi_rotor = dt*abs(omegas[rotor_idx])
					betas[rotor_idx, 0, 1] += d_psi_rotor*(gamma*moment/(2.0*chord) - betas[rotor_idx, 0, 0])
					betas[rotor_idx, 0, 0] += d_psi_rotor*betas[rotor_idx, 0, 1]

					# The solver takes rad/s.
					flap_rate = abs(omegas[rotor_idx])*betas[rotor_idx, 0, 1]

					# About the hinge, skewed by delta_3: beta of flap turns it by
					# beta/cos(delta_3), and a positive angle is down.
					for blade_idx, up in enumerate((1.0, -1.0)):
						vehicle.aircraft.rotors[rotor_idx].blades[blade_idx].frame.parent.set_rotation(Vec3([math.sin(delta_3), math.cos(delta_3), 0]), -up*betas[rotor_idx, 0, 0]/math.cos(delta_3))
						vehicle.input_state.rotor_inputs[rotor_idx].blade_flapping_rate[blade_idx] = up*flap_rate

			loading_data.time = dt*acoustic_iteration

			if converged:
				collective_pitch_array[:len(applied_collective), acoustic_iteration] = applied_collective

				# print('converged: acoustic_iteration:', acoustic_iteration);
				write_vtu = write_wake and (converged_revolutions >= (post_conv_revolutions - 1))
				if track_fuselage:
					# OpenCOPTER's azimuth is 180 deg from the standard one (0 downstream).
					rotor_azimuth = [(get_blade_azimuth(vehicle.aircraft, vehicle.input_state, rotor_idx, 0) - math.pi)%(2.0*math.pi) for rotor_idx in range(num_rotors)]
					fuselage.save(vehicle.ac_state, rotor_azimuth, acoustic_iteration if write_vtu else None)
				if write_vtu:
					for rotor_idx in range(num_rotors):
						print("writing rotor and wake vtu")
						if blade_output != "surface":
							write_rotor_vtu(f"{vtu_output_path}/rotor", acoustic_iteration, rotor_idx, vtk_rotors[rotor_idx], vehicle.ac_state.rotor_states[rotor_idx], vehicle.aircraft.rotors[rotor_idx])
						if blade_output != "line":
							write_rotor_surface_vtu(f"{vtu_output_path}/rotor_surface", acoustic_iteration, rotor_idx, vtk_surfaces[rotor_idx], vehicle.ac_state.rotor_states[rotor_idx], vehicle.aircraft.rotors[rotor_idx])
						write_wake_vtu(f"{vtu_output_path}/wake", acoustic_iteration, vtk_wake, vehicle.wake_history.history[0])
					
					for wing_idx in range(num_wings):
						print("writing wing vtu")
						write_wing_vtu(f"{vtu_output_path}/wing", acoustic_iteration, wing_idx, vtk_wing[wing_idx], vehicle.ac_state.wing_states[wing_idx], vehicle.aircraft.wings[wing_idx])

				if (spanwise_element_iteration >= convergence_rev_multiple*iter_per_rev) and start_recording:
					done_recording = True

				if iteration%(convergence_rev_multiple*iter_per_rev) == 0 and not done_recording:
					start_recording = True

				if acoustic_iteration == 0:
					for rotor_idx in range(num_rotors):
						rotor_phases[rotor_idx] = vehicle.input_state.rotor_inputs[rotor_idx].azimuth
				

				if start_recording and not done_recording and num_wings != 0:
					for wp_idx, wp_state in enumerate(vehicle.ac_state.wing_states[0].wing_part_states):
						#print("ctrl_chunk_len = ", wp_state.ctrl_chunks.len())
						for chord_idx in range(int(chord_pts)):
							for span_idx in range(span_chunks):
								for c_idx in range(chunk_size()):
									chunk_idx = chord_idx*span_chunks + span_idx
								#print("c_idx = ", c_idx)
									wp_up = wp_state.ctrl_chunks[chunk_idx].ctrl_pt_up[c_idx]
									wp_ut = wp_state.ctrl_chunks[chunk_idx].ctrl_pt_ut[c_idx]
								#gamma = wing_lift_surf.wing_part_lift_surf[wp_idx].spanwise_filaments[chord_idx].chunks[0].gamma[span_idx]
								#A_kl = wing_lift_surf.wing_part_lift_surf[wp_idx].spanwise_filaments[chord_idx].chunks[0].A_kl[span_idx]

									wrt_idx = span_idx * chunk_size() + c_idx
									#print("write idx = ", wrt_idx)
									wing_up[wp_idx, wrt_idx, chord_idx, spanwise_element_iteration] = wp_up
									wing_ut[wp_idx, wrt_idx, chord_idx, spanwise_element_iteration] = wp_ut
								#wing_gamma[wp_idx, span_idx, chord_idx, spanwise_element_iteration] = gamma
								#wing_A_kl[wp_idx, span_idx, chord_idx, spanwise_element_iteration] = A_kl
						
						for span_ch_idx in range(span_chunks):
							for ch_idx in range(chunk_size()):
								wp_d_CL = wp_state.chunks[span_ch_idx].dC_L[ch_idx]
								wp_d_CL_mult_v_sq = wp_state.chunks[span_ch_idx].dCL_dim[ch_idx]
								wp_span_dist = vehicle.aircraft.wings[0].wing_parts[wp_idx].chunks[span_ch_idx].y_span[ch_idx]
								span_idx = span_ch_idx*chunk_size() + ch_idx
								wing_part_dC_L[wp_idx, span_idx, spanwise_element_iteration] = wp_d_CL
								wing_part_span_dist[wp_idx, span_idx, spanwise_element_iteration] = wp_span_dist
								wing_part_dC_L_dim[wp_idx, span_idx, spanwise_element_iteration] = wp_d_CL_mult_v_sq

						#print("wing_CL = ", vehicle.ac_state.wing_states[0].C_L)
						wing_part_CL[wp_idx, spanwise_element_iteration] = vehicle.ac_state.wing_states[0].C_L

				for rotor_idx, rotor in enumerate(vehicle.ac_state.rotor_states):

					wake_idx =  [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					bladeSec_idx = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					blade_directionVec = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					directionVec_bv = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					vortex_directionVec = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))]for _ in range(num_rotors)] for _ in range(num_rotors)]
					normalVec = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					missDist = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					gammaSec =[[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					gammaVortex = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					r_c = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					C_d = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					l = [[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]
					secLen =[[[[[] for _ in range(max(num_blades))] for _ in range(max(num_blades))] for _ in range(num_rotors)] for _ in range(num_rotors)]

					blade_idx = 2
					if (rotor_idx > 0) or ((rotor_idx == 0) and (vehicle.name == "helinovi_tr")):
						blade_idx = 0
					blade_idx = min(blade_idx, num_blades[rotor_idx] - 1)

					if start_recording and not done_recording:
						for t_idx in range(len(target_span_elements)):
							dC_l = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].dC_l[target_span_element_index[rotor_idx][t_idx]]
							dC_L = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].dC_L[target_span_element_index[rotor_idx][t_idx]]
							aoa_eff = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].aoa_eff[target_span_element_index[rotor_idx][t_idx]]
							aoa = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].aoa[target_span_element_index[rotor_idx][t_idx]]
							u_p = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].u_p[target_span_element_index[rotor_idx][t_idx]]
							inflow_angle = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].inflow_angle[target_span_element_index[rotor_idx][t_idx]]
							theta = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].theta[target_span_element_index[rotor_idx][t_idx]]
							gamma = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks[target_span_chunk_index[rotor_idx][t_idx]].gamma[target_span_element_index[rotor_idx][t_idx]]

							span_element_af_loading[rotor_idx, t_idx, spanwise_element_iteration] = dC_l
							span_element_loading[rotor_idx, t_idx, spanwise_element_iteration] = dC_L*atmo.density*math.pi*radii[rotor_idx]**3.0*abs(omegas[rotor_idx])**2.0/(0.5*atmo.density*flight_condition["sos"]**2.0*vehicle.aircraft.rotors[rotor_idx].blades[blade_idx].average_chord)
							span_element_aoa_eff[rotor_idx, t_idx, spanwise_element_iteration] = aoa_eff*(180.0/math.pi)
							span_element_aoa[rotor_idx, t_idx, spanwise_element_iteration] = aoa*(180.0/math.pi)
							span_element_up[rotor_idx, t_idx, spanwise_element_iteration] = u_p
							span_element_inflow_angle[rotor_idx, t_idx, spanwise_element_iteration] = inflow_angle*(180.0/math.pi)
							span_element_theta[rotor_idx, t_idx, spanwise_element_iteration] = theta*(180.0/math.pi)
							span_element_gamma[rotor_idx, t_idx, spanwise_element_iteration] = gamma
							span_element_azimuth[rotor_idx, spanwise_element_iteration] = spanwise_element_iteration*d_psi[rotor_idx]
							span_element_blade_azimuth[rotor_idx, spanwise_element_iteration] = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx].azimuth*(180.0/math.pi)
						#spanwise_element_iteration[rotor_idx] = spanwise_element_iteration[rotor_idx] + 1

					# One for each tip vortex of each rotor: vortex blade_idx2 of rotor_idx_2
					# is number first_vortex[rotor_idx_2] + blade_idx2.
					first_vortex = [sum(num_blades[:r]) for r in range(num_rotors)]
					num_vortices = sum(num_blades)
					interaction = [Interaction() for _ in range(num_vortices)]
					perpInteraction = [Interaction() for _ in range(num_vortices)]
					perpInteraction_perBlade = [Interaction() for _ in range(max(num_blades))]

					for blade_idx, blade in enumerate(rotor.blade_states):

						#blade_azimuth = vehicle.input_state.rotor_inputs[rotor_idx].azimuth + vehicle.aircraft.rotors[rotor_idx].blades[blade_idx].azimuth_offset
						blade_azimuth = get_blade_azimuth(vehicle.aircraft, vehicle.input_state, rotor_idx, blade_idx)
						
						cos_azimuth = math.cos(blade_azimuth)
						sin_azimuth = math.sin(blade_azimuth)

						sin3_azimuth = math.cos(3.0*(blade_azimuth) - (psi_3 - math.pi))

						#collective_pitch_array[rotor_idx, acoustic_iteration] = thetas[rotor_idx, 1]#get_blade_pitch(vehicle.input_state, rotor_idx, blade_idx)
						#collective_pitch_array[rotor_idx, acoustic_iteration] = vehicle.input_state.rotor_inputs[rotor_idx].blade_pitches[blade_idx] # thetas[rotor_idx, 1]
						sin_pitch_array[rotor_idx, blade_idx, acoustic_iteration] = applied_theta_1s[rotor_idx]
						cos_pitch_array[rotor_idx, blade_idx, acoustic_iteration] = applied_theta_1c[rotor_idx]
						hhc_pitch_array[rotor_idx, blade_idx, acoustic_iteration] = theta_3*sin3_azimuth

						blade_twist_azimuth[rotor_idx, blade_idx, acoustic_iteration] = acoustic_iteration*d_psi[rotor_idx]
						if rotor_idx == 0 and elastic_twist:
							elastic_twist_array[rotor_idx, blade_idx, acoustic_iteration] = elastic_twist(blade_azimuth - math.pi)[0]
						# The distributed twist, at the tip.
						for twist_cos, twist_sin, _ in distributed_twist.get((rotor_idx, blade_idx), []):
							elastic_twist_array[rotor_idx, blade_idx, acoustic_iteration] += elastic_twist_at_azimuth(twist_cos, twist_sin, blade_azimuth - math.pi)[0]

						blade_twist_array[rotor_idx, blade_idx, acoustic_iteration] = get_blade_pitch(vehicle.input_state, rotor_idx, blade_idx)

						if track_blade_loads:
							bs = vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx]
							blade_load_azimuth[rotor_idx, blade_idx, acoustic_iteration] = blade_azimuth
							for fill, history in ((fill_dC_Td, blade_load_dC_T), (fill_dC_Db, blade_load_dC_Db), (fill_dC_R, blade_load_dC_R),
												  (fill_u_td, blade_load_u_t), (fill_u_pd, blade_load_u_p), (fill_u_rd, blade_load_u_r), (fill_aoa_effd, blade_load_aoa_eff)):
								fill(bs, temp_buffer)
								history[rotor_idx, blade_idx, acoustic_iteration, :] = temp_buffer
							blade_load_totals[rotor_idx, blade_idx, acoustic_iteration, :] = (bs.C_T, bs.C_Db, bs.C_R, bs.C_My, bs.C_Mz)
						#blade_twist_array[rotor_idx, blade_idx, acoustic_iteration] = vehicle.input_state.rotor_inputs[rotor_idx].blade_pitches[blade_idx]

						#if (blade_azimuth < (0.5*math.pi + 0.75*(math.pi/180.0))) and (blade_azimuth > (0.5*math.pi - 0.75*(math.pi/180.0))):
						if (blade_azimuth < (1.5*math.pi + 0.75*(math.pi/180.0))) and (blade_azimuth > (1.5*math.pi - 0.75*(math.pi/180.0))):
							fill_dynamic_u_pd(vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx], temp_buffer)
							blade_inflow_distribution[rotor_idx, blade_idx, :] = temp_buffer

							fill_dC_Td(vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx], temp_buffer)
							blade_loading_distribution[rotor_idx, blade_idx, :] = temp_buffer

							fill_dynamic_dC_Db_profile(vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx], temp_buffer)
							blade_profile_drag_distribution[rotor_idx, blade_idx, :] = temp_buffer

							fill_dynamic_dC_Db_induced(vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx], temp_buffer)
							blade_induced_drag_distribution[rotor_idx, blade_idx, :] = temp_buffer

							fill_aoa_effd(vehicle.ac_state.rotor_states[rotor_idx].blade_states[blade_idx], temp_buffer)
							blade_dynamic_aoa_distribution[rotor_idx, blade_idx, :] = temp_buffer

						if (flapping := own_blade_flapping.get((rotor_idx, blade_idx), blade_flapping)) is not None:
							(h, h_star) = flapping(blade_azimuth)
							blade_flapping_array[rotor_idx, blade_idx, acoustic_iteration] = h
							blade_flapping_der_array[rotor_idx, blade_idx, acoustic_iteration] = h_star

						if track_wake_element:
							for t_idx, target_y_slice in enumerate(target_y_slices):
								fill_wake_y_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx], temp_wake_array_y)

								if (abs(temp_wake_array_y[0] - (radii[rotor_idx]*target_y_slice)) < 0.05) and (not wake_element_found[rotor_idx][t_idx]) and (((blade.azimuth <= 1.02*0.5*math.pi) and (blade.azimuth >= -1.02*0.5*math.pi)) or ((blade.azimuth <= 1.02*5.0/2.0*math.pi) and (blade.azimuth >= 1.02*3.0/2.0*math.pi))):
									num_chunks = blade.chunks.len()
									log_file.write(f"Found wake element to track for slice {target_y_slice} at position: {blade.chunks[num_chunks - 1].x[7]}, {temp_wake_array_y[0]}, {blade.chunks[num_chunks - 1].z[7]}\n")
									wake_element_found[rotor_idx][t_idx] = True
									wake_element_blade[rotor_idx, t_idx] = blade_idx

						# WOPWOP takes the force on the blade (not on the fluid), in the
						# patch frame: x along the span, y the direction of rotation
						# for positive omega, z normal to the rotor plane. The patch
						# frame carries no blade pitch, so the loads are thrust, the
						# in-plane force resisting rotation and the outward force
						# along the span.
						fill_dC_Tf(blade, z_loading)
						fill_dC_Dbf(blade, y_loading)
						fill_dC_R(blade, radial_loading)

						# WOPWOP's loads are per unit length of the lifting line.
						blade_geometry = vehicle.aircraft.rotors[rotor_idx].blades[blade_idx]
						line_ratio = wopwop_input_files_generator.loading_line_ratio(get_r(blade_geometry), get_xi(blade_geometry))
						load_scale = atmo.density*math.pi*radii[rotor_idx]**3.0*abs(omegas[rotor_idx])**2.0*line_ratio
						loading_data.set_z_loading_array((z_loading*load_scale).astype(np.float32))
						loading_data.set_y_loading_array((-math.copysign(1.0, omegas[rotor_idx])*load_scale*y_loading).astype(np.float32))
						loading_data.set_x_loading_array((radial_loading*load_scale).astype(np.float32))
						append_loading_data(loading_files[rotor_idx][blade_idx], loading_data)

						real_c = radii[rotor_idx]*np.asarray(get_chord(vehicle.aircraft.rotors[rotor_idx].blades[blade_idx]), dtype=np.single)
						# Nitya, 09.16
						
						if(trackBWIevents):
							for rotor_idx_2 in range(num_rotors):
								for blade_idx2 in range(0,vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length()):
									
									tvi = vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]
									temp_out = []
									tmep_out2 = []
									fill_interactionPt_wake_idx(tvi, wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2])

									tmep_out2 = get_interactionPt_wake_idx(tvi)

									wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interactionPt_wake_idx(tvi))
									bladeSec_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interactionPt_bladeSec_idx(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									blade_directionVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_r_blade(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									directionVec_bv[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_r_blade_v(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									vortex_directionVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_r_vortex(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									normalVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_blade_normal(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									missDist[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_miss_dist(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									gammaSec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_gamma_sec(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									gammaVortex[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_gamma_w(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									r_c[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_r_c(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									C_d[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_C_d(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									l[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_l(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									secLen[rotor_idx][rotor_idx_2][blade_idx][blade_idx2].append(get_interaction_point_secLen(vehicle.wake_history.history[0].rotor_wakes[rotor_idx_2].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[blade_idx2]))
									
														 
						fill_aoaf(blade, aoa_array)
						fill_u_tf(blade, u_t)
						fill_u_pf(blade, u_p_array)

						u = abs(omegas[rotor_idx])*radii[rotor_idx]*np.sqrt(u_t**2.0 + u_p_array**2.0)
						u = u.astype(dtype=np.single)

						append_bpm_data(bpm_files[rotor_idx][blade_idx], loading_data.time, aoa_array, 2.0*math.pi, u)

					if (trackBWIevents):

						K1 = 0.09
						K2 = 0.11

						# The sections' whole speed through the air, m/s.
						section_speeds = []
						for bs in rotor.blade_states:
							squared = np.zeros(elements)
							for fill in (fill_u_td, fill_u_pd, fill_u_rd):
								fill(bs, temp_buffer)
								squared += np.asarray(temp_buffer)**2
							section_speeds.append(abs(omegas[rotor_idx])*radii[rotor_idx]*np.sqrt(squared))

						for rotor_idx_2 in range(num_rotors):
							for blade_idx2 in range(numBladesArray[rotor_idx_2]):
								vortex = interaction[first_vortex[rotor_idx_2] + blade_idx2]
								# The circulation the vortex leaves its blade with: the blade's peak.
								released = np.asarray(get_gamma(vehicle.ac_state.rotor_states[rotor_idx_2].blade_states[blade_idx2]))
								vortex.gamma0 = released[np.argmax(np.abs(released))]
								for blade_idx in range(numBladesArray[rotor_idx]):

									# Of the blade that meets the vortex.
									blade_azimuth = get_blade_azimuth(vehicle.aircraft, vehicle.input_state, rotor_idx, blade_idx)

									if len(wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2])>1:
										print('change the logic')
									size = len(wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0])

									for i in range (0,size):
										if wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i] > 2:
											vortex.blade_idx.extend([blade_idx])
											vortex.wake_idx.append(wake_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.directionVec_bv.append(directionVec_bv[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.secIdx.append(bladeSec_idx[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.vortex_directionVec.append(vortex_directionVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.blade_directionVec.append(blade_directionVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.normalVec.append(normalVec[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.missDist.append(missDist[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.gamma.append(gammaVortex[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.Cd.append(C_d[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.r_c.append(r_c[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.l.append(l[rotor_idx][rotor_idx_2][blade_idx][blade_idx2][0][i])
											vortex.rotorIdx.append(rotor_idx_2)
											vortex.psi.append(blade_azimuth)

							
							#flat_wake_idx = [w[0] if isinstance(w, list) else w for w in interaction[blade_idx].wake_idx]
						for blade_idx in range(num_vortices):
							sorted_indices = [int(idx) for idx in np.argsort(interaction[blade_idx].wake_idx)]
							interaction[blade_idx].wake_idx = [interaction[blade_idx].wake_idx[i] for i in sorted_indices]
							interaction[blade_idx].blade_idx = [interaction[blade_idx].blade_idx[i] for i in sorted_indices]
							interaction[blade_idx].directionVec_bv = [interaction[blade_idx].directionVec_bv[i] for i in sorted_indices]
							interaction[blade_idx].secIdx = [interaction[blade_idx].secIdx[i] for i in sorted_indices]
							interaction[blade_idx].vortex_directionVec = [interaction[blade_idx].vortex_directionVec[i] for i in sorted_indices]
							interaction[blade_idx].blade_directionVec = [interaction[blade_idx].blade_directionVec[i] for i in sorted_indices]
							interaction[blade_idx].normalVec = [interaction[blade_idx].normalVec[i] for i in sorted_indices]
							interaction[blade_idx].missDist = [interaction[blade_idx].missDist[i] for i in sorted_indices]
							interaction[blade_idx].gamma = [interaction[blade_idx].gamma[i] for i in sorted_indices]
							interaction[blade_idx].Cd = [interaction[blade_idx].Cd[i] for i in sorted_indices]
							interaction[blade_idx].r_c = [interaction[blade_idx].r_c[i] for i in sorted_indices]
							interaction[blade_idx].l = [interaction[blade_idx].l[i] for i in sorted_indices]
							interaction[blade_idx].rotorIdx = [interaction[blade_idx].rotorIdx[i] for i in sorted_indices]
							interaction[blade_idx].psi = [interaction[blade_idx].psi[i] for i in sorted_indices]
							#interaction[blade_idx].secLen = [interaction[blade_idx].secLen[i] for i in sorted_indices]

							for i in range(0,len(interaction[blade_idx].wake_idx)):
								a = interaction[blade_idx].blade_directionVec[i]
								b = interaction[blade_idx].vortex_directionVec[i]
								c = interaction[blade_idx].normalVec[i]
								d = interaction[blade_idx].directionVec_bv[i]
								wake_idx_values = interaction[blade_idx].wake_idx[i]
								
								blade_idx_values = np.array(interaction[blade_idx].blade_idx[i])
								secIdx_values = np.array(interaction[blade_idx].secIdx[i])
								missDist_values = np.array(interaction[blade_idx].missDist[i])
								gamma_values = np.array(interaction[blade_idx].gamma[i])
								gamma0 = interaction[blade_idx].gamma0
								Cd_values = np.array(interaction[blade_idx].Cd[i])
								r_c_values = np.array(interaction[blade_idx].r_c[i])
								l_values = np.array(interaction[blade_idx].l[i])
								rotorIdx_values = np.array(interaction[blade_idx].rotorIdx[i])
								psi_values = np.array(interaction[blade_idx].psi[i])
								#secLen = np.array(interaction[tipV_idx].secLen)
								
								angle1 = np.dot(np.ravel(a), np.ravel(b)) / (np.linalg.norm(a) * np.linalg.norm(b))
								angle2 = np.dot(np.ravel(c), np.ravel(b)) / (np.linalg.norm(c) * np.linalg.norm(b))
								
								value = np.dot(np.ravel(d), np.ravel(c)) / np.linalg.norm(c)
								if abs(angle1) < 0.35 and abs(angle2) < 0.35:
									perpInteraction[blade_idx].psi.append(psi_values)	
									perpInteraction[blade_idx].wake_idx.append(wake_idx_values)
									perpInteraction[blade_idx].blade_idx.append(blade_idx_values)
									perpInteraction[blade_idx].blade_directionVec.append(a)
									perpInteraction[blade_idx].secIdx.append(secIdx_values)
									perpInteraction[blade_idx].vortex_directionVec.append(b)
									perpInteraction[blade_idx].normalVec.append(c)
									perpInteraction[blade_idx].missDist.append(missDist_values)
									perpInteraction[blade_idx].missDist2.append(abs(value))
									perpInteraction[blade_idx].gamma.append(gamma_values)
									perpInteraction[blade_idx].gamma0 = gamma0
									perpInteraction[blade_idx].Cd.append(Cd_values)
									perpInteraction[blade_idx].r_c.append(r_c_values)
									perpInteraction[blade_idx].l.append(l_values)
									perpInteraction[blade_idx].rotorIdx.append(rotorIdx_values)
									#perpInteraction[tipV_idx].secLength.append(np.sqrt(secLen[i]))
							
						for tipV_idx in range(num_vortices):
							#print('tipV_idx:', tipV_idx)
							if perpInteraction[tipV_idx].wake_idx:
								a = perpInteraction[tipV_idx].blade_directionVec
								b = perpInteraction[tipV_idx].vortex_directionVec
								c = perpInteraction[tipV_idx].normalVec
								wake_idx_values = np.array(perpInteraction[tipV_idx].wake_idx)
								psi_values = np.array(perpInteraction[tipV_idx].psi)
								secIdx_values = np.array(perpInteraction[tipV_idx].secIdx)
								missDist_values = np.array(perpInteraction[tipV_idx].missDist)
								missDist2 = np.array(perpInteraction[tipV_idx].missDist2)
								gamma_values = np.array(perpInteraction[tipV_idx].gamma)
								gamma0 = perpInteraction[tipV_idx].gamma0
								Cd_values = np.array(perpInteraction[tipV_idx].Cd)
								r_c_values = np.array(perpInteraction[tipV_idx].r_c)
								l_values = np.array(perpInteraction[tipV_idx].l)
								blade_idx_values = np.array(perpInteraction[tipV_idx].blade_idx)
								rotorIdx_values = np.array(perpInteraction[tipV_idx].rotorIdx)
								#secLen_values = np.array(perpInteraction[tipV_idx].secLength)
								theta = np.zeros(len(wake_idx_values))
								chords = radii[rotor_idx]*np.asarray(get_chord(vehicle.aircraft.rotors[rotor_idx].blades[0]))
								for i in range(len(wake_idx_values)):
									blade_idxx = blade_idx_values[i]
									
									#perpInteraction_perBlade[blade_idxx].secLength.append(secLen_values[i])

									# The whole speed of the section that meets the vortex.
									Uref = section_speeds[blade_idxx][int(secIdx_values[i])]

									# Momentum thickness of the section's wake.
									chord = chords[int(secIdx_values[i])]
									theta[i] = Cd_values[i]*chord/2
									theta0 = 0.029*chord/2
									L0 = 0.32 * theta0 * np.sqrt(l_values[i] / theta0 + 380)
									perpInteraction_perBlade[blade_idxx].psi.append(psi_values[i])
									perpInteraction_perBlade[blade_idxx].ID.append(i+1)
									perpInteraction_perBlade[blade_idxx].wake_idx.append(wake_idx_values[i])
									perpInteraction_perBlade[blade_idxx].tipV_idx.append(tipV_idx)
									perpInteraction_perBlade[blade_idxx].blade_directionVec.append(np.array(a[i]))
									perpInteraction_perBlade[blade_idxx].secIdx.append(secIdx_values[i])
									perpInteraction_perBlade[blade_idxx].vortex_directionVec.append(np.array(b[i]))
									perpInteraction_perBlade[blade_idxx].normalVec.append(np.array(c[i]))
									perpInteraction_perBlade[blade_idxx].missDist.append(missDist_values[i])
									perpInteraction_perBlade[blade_idxx].missDist2.append(missDist2[i])
									perpInteraction_perBlade[blade_idxx].gamma.append(gamma_values[i])
									perpInteraction_perBlade[blade_idxx].gamma00.append(gamma0)
									perpInteraction_perBlade[blade_idxx].Cd.append(Cd_values[i])
									perpInteraction_perBlade[blade_idxx].r_c.append(r_c_values[i])
									perpInteraction_perBlade[blade_idxx].l.append(l_values[i])
									perpInteraction_perBlade[blade_idxx].Uref.append(Uref)
									perpInteraction_perBlade[blade_idxx].L0.append(L0) 
									perpInteraction_perBlade[blade_idxx].rotorIdx.append(rotorIdx_values[i]) 
										
									if i > 0:
										L0_1 = 0.32 * theta[0] * np.sqrt(l_values[0] / theta[0] + 380)
										L0_2 = 0.32 * theta[1] * np.sqrt(l_values[1] / theta[1] + 380)
										# The core's radius in m: the correlation gives it in chords.
										value = chord*(K1 * np.sqrt(l_values[0]/chord) + abs(K2*gamma0)/(Uref*chord)*((l_values[0] * L0_1)/chord**2 + (l_values[1]*L0_2)/chord**2))
										perpInteraction_perBlade[blade_idxx].a0.append(value)
										if (value < r_c_values[i]):
											print('value is leass than a0')
										if (value**2 - missDist2[i]**2) > 0.0:
											perpInteraction_perBlade[blade_idxx].b_e.append(np.sqrt(value**2 - missDist2[i]**2))
										else:
											perpInteraction_perBlade[blade_idxx].b_e.append(0.0)
									else:
										perpInteraction_perBlade[blade_idxx].a0.append(r_c_values[i]) 
										perpInteraction_perBlade[blade_idxx].b_e.append(r_c_values[i])						
						
						for blade_idxx in range(0,rotor.blade_states.length()): 
							
							ID = []
							psi = []
							sec_idx = []
							wake_angle = []
							missDist2 = []
							vortex_len = []
							L0 = []
							b_e = []
							Uref = []							
							
							BWI_plot[acoustic_iteration][rotor_idx][blade_idxx].ID.append(perpInteraction_perBlade[blade_idxx].ID)
							BWI_plot[acoustic_iteration][rotor_idx][blade_idxx].psi.append(perpInteraction_perBlade[blade_idxx].psi)
							BWI_plot[acoustic_iteration][rotor_idx][blade_idxx].secIdx.append(perpInteraction_perBlade[blade_idxx].secIdx)
							BWI_plot[acoustic_iteration][rotor_idx][blade_idxx].rotorIdx.append(perpInteraction_perBlade[blade_idxx].rotorIdx)
							BWI_plot[acoustic_iteration][rotor_idx][blade_idxx].tipV_idx.append(perpInteraction_perBlade[blade_idxx].tipV_idx)

							ID_full = perpInteraction_perBlade[blade_idxx].ID
							psi_full = perpInteraction_perBlade[blade_idxx].psi
							sec_idx_full = perpInteraction_perBlade[blade_idxx].secIdx
							wake_angle_full = perpInteraction_perBlade[blade_idxx].wake_idx
							missDist2_full = perpInteraction_perBlade[blade_idxx].missDist2
							vortex_len_full = perpInteraction_perBlade[blade_idxx].l
							L0_full = perpInteraction_perBlade[blade_idxx].L0
							b_e_full = perpInteraction_perBlade[blade_idxx].b_e
							Uref_full = perpInteraction_perBlade[blade_idxx].Uref
							
							filtered_indices = [i for i, id_val in enumerate(ID_full) if id_val != 1]
							nInteractions = len(filtered_indices)

							if nInteractions > 0:
								ID = [ID_full[i] for i in filtered_indices]
								# Whole degrees, and sections counted from 1, as PSU-WOPWOP does.
								psi = [int(round(math.degrees(psi_full[i])))%360 for i in filtered_indices]
								sec_idx = [int(sec_idx_full[i]) + 1 for i in filtered_indices]
								wake_angle = [wake_angle_full[i] for i in filtered_indices]
								missDist2 = [missDist2_full[i] for i in filtered_indices]
								vortex_len = [vortex_len_full[i] for i in filtered_indices]
								L0 = [L0_full[i] for i in filtered_indices]
								b_e = [b_e_full[i] for i in filtered_indices]
								Uref = [Uref_full[i] for i in filtered_indices]
							append_bwi_data(bwi_files[rotor_idx][blade_idxx], loading_data.time, nInteractions, ID, psi, sec_idx, wake_angle, missDist2, vortex_len, L0, b_e, Uref)		
							

				spanwise_element_iteration = spanwise_element_iteration + 1
				
				if track_wake_element:
					for t_idx in range(len(target_y_slices)):
						for rotor_idx in range(num_rotors):
							if wake_element_found[rotor_idx][t_idx]:
								fill_wake_x_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[wake_element_blade[rotor_idx, t_idx]], temp_wake_array_x)
								fill_wake_z_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[wake_element_blade[rotor_idx, t_idx]], temp_wake_array_z)
								fill_wake_r_c_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[wake_element_blade[rotor_idx, t_idx]], temp_wake_array_r_c)

								if wake_element_index[rotor_idx, t_idx] < min(int(post_conv_revolutions*iter_per_rev), wake_lengths[rotor_idx]):
									wake_element_trajectory[rotor_idx, t_idx, 0, wake_element_index[rotor_idx, t_idx]] = temp_wake_array_x[wake_element_index[rotor_idx, t_idx]]/radii[rotor_idx]
									wake_element_trajectory[rotor_idx, t_idx, 1, wake_element_index[rotor_idx, t_idx]] = temp_wake_array_z[wake_element_index[rotor_idx, t_idx]]/radii[rotor_idx]
									wake_element_core_size[rotor_idx, t_idx, wake_element_index[rotor_idx, t_idx]] = temp_wake_array_r_c[wake_element_index[rotor_idx, t_idx]]

									wake_element_index[rotor_idx, t_idx] = wake_element_index[rotor_idx, t_idx] + 1

				if track_piv_window:
					for rotor_idx in range(num_rotors):
						for blade_idx in range(num_blades[rotor_idx]):
							fill_wake_x_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx], temp_wake_array_x)
							fill_wake_y_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx], temp_wake_array_y)
							fill_wake_z_component(vehicle.wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx], temp_wake_array_z)

							for t_idx in range(len(piv_slices)):

								in_y_plane = []
								in_x_left = []
								in_x_right = []
								in_x_bounds = []
								in_z_bottom = []
								in_z_top = []
								in_z_bounds = []
								in_piv_window = []

								in_y_plane = np.abs(temp_wake_array_y - piv_slices[t_idx]) < 0.05

								in_x_left = temp_wake_array_x > piv_window_x[0]
								in_x_right = temp_wake_array_x < piv_window_x[1]
								in_x_bounds = np.logical_and(in_x_left, in_x_right)

								in_z_bottom = temp_wake_array_z > piv_window_z[0]
								in_z_top = temp_wake_array_z < piv_window_z[1]
								in_z_bounds = np.logical_and(in_z_bottom, in_z_top)

								in_piv_window = np.logical_and(in_x_bounds, in_y_plane, in_z_bounds)

								if np.any(in_piv_window):
									global_pos = Vec3([temp_wake_array_x[in_piv_window][0], temp_wake_array_y[in_piv_window][0], temp_wake_array_z[in_piv_window][0]])
									rotor_local_pos = vehicle.aircraft.rotors[results["piv_window"]["rotor"]].frame.parent.global_to_local(global_pos)

									wake_element_piv[rotor_idx, blade_idx, t_idx, 0, piv_window_index[rotor_idx, blade_idx, t_idx]] = rotor_local_pos[0]
									wake_element_piv[rotor_idx, blade_idx, t_idx, 1, piv_window_index[rotor_idx, blade_idx, t_idx]] = rotor_local_pos[1]

									piv_window_index[rotor_idx, blade_idx, t_idx] = piv_window_index[rotor_idx, blade_idx, t_idx] + 1

				acoustic_iteration = acoustic_iteration + 1

			iteration = iteration + 1
			# print('iteration:', iteration, 'acoustic_iteration:', acoustic_iteration)
		for rotor_idx in range(num_rotors):
			for blade_idx in range(num_blades[rotor_idx]):
				close_loading_file(loading_files[rotor_idx][blade_idx])
				close_bpm_file(bpm_files[rotor_idx][blade_idx])
				if(trackBWIevents):
					close_bwi_file(bwi_files[rotor_idx][blade_idx])

	log_file.write("Sim done\n")

	result_dictionary = {}

	if not do_compute:
		try:
			result_dictionary = scipy.io.loadmat(f"{output_base}/results.mat")
			omegas = result_dictionary["omegas"][0]
			dt = result_dictionary["dt"][0][0]
			rotor_phases = result_dictionary["rotor_phases"][0]
			collective_pitch_array = result_dictionary["collective_pitch_array"]
			cos_pitch_array = result_dictionary["cos_pitch_array"]
			sin_pitch_array = result_dictionary["sin_pitch_array"]
			print(f'{rotor_phases}')
			print(f'{omegas}')
			print(f'{dt}')
			for rotor_idx in range(vehicle.aircraft.rotors.length()):
				vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity = omegas[rotor_idx]

		except:
			raise FileExistsError("Failed to find results.mat from previous run")

	# Nitya, 09.16
	if trackBWIevents:
		result_dictionary['BWI_plot'] = np.asarray(BWI_plot, dtype=object)

	if elastic_twist is not None or distributed_twist:
		result_dictionary['elastic_twist_array'] = elastic_twist_array
		result_dictionary['blade_twist_array'] = blade_twist_array
		result_dictionary['blade_twist_azimuth'] = blade_twist_azimuth

	result_dictionary['collective_pitch_array'] = collective_pitch_array
	result_dictionary['sin_pitch_array'] = sin_pitch_array
	result_dictionary['cos_pitch_array'] = cos_pitch_array
	result_dictionary['hhc_pitch_array'] = hhc_pitch_array

	if num_wings != 0:
		result_dictionary["wing_Up"] = wing_up
		result_dictionary["wing_Ut"] = wing_ut
		result_dictionary["wing_Gamma"] = wing_gamma
		result_dictionary["wing_A_kl"] = wing_A_kl
		result_dictionary["wing_part_dC_l"]= wing_part_dC_L
		result_dictionary["wing_part_CL"] = wing_part_CL
		result_dictionary["wing_span_dist"] = wing_part_span_dist
		result_dictionary["wing_part_CL_dim"] = wing_part_dC_L_dim

	if elastic_twist is not None or distributed_twist:
		result_dictionary['elastic_twist_array'] = elastic_twist_array

	if blade_flapping is not None or own_blade_flapping:
		result_dictionary['blade_flapping_array'] = blade_flapping_array
		result_dictionary['blade_flapping_der_array'] = blade_flapping_der_array

	if track_wake_element:
		result_dictionary['wake_element_index'] = wake_element_index
		result_dictionary['target_y_slices'] = target_y_slices
		result_dictionary["wake_element_trajectory"] = wake_element_trajectory
		result_dictionary["wake_element_core_size"] = wake_element_core_size

	if track_span_element:
		result_dictionary['span_element_af_loading'] = span_element_af_loading
		result_dictionary['span_element_loading'] = span_element_loading
		result_dictionary['span_element_aoa_eff'] = span_element_aoa_eff
		result_dictionary['span_element_aoa'] = span_element_aoa
		result_dictionary['span_element_up'] = span_element_up
		result_dictionary['span_element_inflow_angle'] = span_element_inflow_angle
		result_dictionary['span_element_theta'] = span_element_theta
		result_dictionary['span_element_gamma'] = span_element_gamma
		result_dictionary['span_element_azimuth'] = span_element_azimuth
		result_dictionary['span_element_blade_azimuth'] = span_element_blade_azimuth

	if track_piv_window:
		result_dictionary['wake_element_piv'] = wake_element_piv

	result_dictionary["omegas"] = omegas
	result_dictionary["dt"] = dt
	result_dictionary["average_powers"] = average_Qs
	result_dictionary["average_torques"] = [average_Qs[rotor_idx]/abs(omegas[rotor_idx]) for rotor_idx in range(num_rotors)]
	result_dictionary["rotor_phases"] = rotor_phases

	result_dictionary["blade_inflow_distribution"] = blade_inflow_distribution
	result_dictionary["blade_loading_distribution"] = blade_loading_distribution

	result_dictionary["blade_induced_drag_distribution"] = blade_induced_drag_distribution
	result_dictionary["blade_profile_drag_distribution"] = blade_profile_drag_distribution
	result_dictionary["blade_dynamic_aoa_distribution"] = blade_dynamic_aoa_distribution

	if track_fuselage and fuselage.pressure:
		fuselage.write_vtp(f"{vtu_output_path}/fuselage", vehicle.aircraft.root_frame)
		force = fuselage.forces(atmo.density)
		# Steps x panels, steps x 3 (N, in the aircraft's frame), and the panels.
		result_dictionary["fuselage_c_p"] = fuselage.pressure_coefficients()
		result_dictionary["fuselage_force"] = force
		result_dictionary["fuselage_panel_center"] = fuselage.center
		result_dictionary["fuselage_panel_normal"] = fuselage.normal
		result_dictionary["fuselage_panel_area"] = fuselage.area
		# Steps x rotors: the standard azimuth of each rotor's first blade, rad.
		result_dictionary["fuselage_rotor_azimuth"] = np.asarray(fuselage.rotor_azimuth)
		log_file.write(f"Fuselage force from its pressures, mean over the saved steps: {', '.join(f'{f:.1f}' for f in force.mean(axis=0))} N\n")

	if track_blade_loads:
		# The normal (dC_T) and in-plane (dC_Db, positive against the rotation)
		# forces per unit r/R, normalised by rho pi R^2 (Omega R)^2.
		result_dictionary["blade_load_dC_T"] = blade_load_dC_T
		result_dictionary["blade_load_dC_Db"] = blade_load_dC_Db
		result_dictionary["blade_load_azimuth"] = blade_load_azimuth
		# The spanwise force, outward, normalised as dC_T: the force of the
		# flow along the span (yawed flow) and, on a swept blade, the spanwise
		# part of the sections' lift and drag.
		result_dictionary["blade_load_dC_R"] = blade_load_dC_R
		# Each blade's totals, root end included (rotor x blade x step x 5):
		# C_T, C_Db, C_R, and the moments about the hub C_My (of the normal
		# force) and C_Mz (of the in-plane force), each with that of the spanwise
		# force at a swept quarter chord's offset.
		result_dictionary["blade_load_totals"] = blade_load_totals
		# The section velocities, on Omega R (u_p positive down through the
		# disk), and the effective angle of attack the polar is read at, rad.
		result_dictionary["blade_load_u_t"] = blade_load_u_t
		result_dictionary["blade_load_u_r"] = blade_load_u_r
		result_dictionary["blade_load_u_p"] = blade_load_u_p
		result_dictionary["blade_load_aoa_eff"] = blade_load_aoa_eff
		result_dictionary["blade_load_r"] = np.asarray([np.asarray(get_r(vehicle.aircraft.rotors[rotor_idx].blades[0]), dtype=float)[:elements] for rotor_idx in range(num_rotors)])

	namelists = []

	if (acoustics is not None) and (observer is not None):

		min_omega = np.min(np.abs(omegas))

		#tau_min = 0.5*(1.0*math.pi/min_omega)
		#tau_max = tau_min + (post_conv_revolutions - 0.5)*(2.0*math.pi/min_omega)

		min_obs_dist = math.inf
		max_obs_dist = -math.inf

		dist_multiplier = vehicle.aircraft.rotors[observer["reference_rotor"]].radius if observer.get("radii_relative", False) else 1.0

		if observer["type"] == "plane":
			obs_x = np.linspace(observer['min'][0], observer['max'][0], observer['nb'][0])
			obs_y = np.linspace(observer['min'][1], observer['max'][1], observer['nb'][1])
			obs_z = np.linspace(observer['min'][2], observer['max'][2], observer['nb'][2])

			for x, y, z in zip(obs_x, obs_y, obs_z):
				dist = dist_multiplier*math.sqrt(x*x + y*y + z*z)
				min_obs_dist = min(min_obs_dist, dist)
				max_obs_dist = max(max_obs_dist, dist)

		elif observer["type"] == "sphere":
			min_obs_dist = observer["radius"]*dist_multiplier
			max_obs_dist = observer["radius"]*dist_multiplier

		elif observer["type"] == "external_file":
			min_obs_dist = observer["radius"]*dist_multiplier
			max_obs_dist = observer["radius"]*dist_multiplier

		elif observer["type"] == "points":
			for x, y, z in zip(observer['x'], observer['y'], observer['z']):
				x = x*dist_multiplier
				y = y*dist_multiplier
				z = z*dist_multiplier

				for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
					for corner_coords in [(rotor.radius, rotor.radius), (rotor.radius, -rotor.radius), (-rotor.radius, rotor.radius), (-rotor.radius, -rotor.radius)]:
						corner = FVec3([
							x - (rotor.frame.global_position()[0] + corner_coords[0]),
							y - (rotor.frame.global_position()[1] + corner_coords[1]),
							z - rotor.frame.global_position()[2]
						])

						dist = math.sqrt(corner[0]*corner[0] + corner[1]*corner[1] + corner[2]*corner[2])

						min_obs_dist = min(min_obs_dist, dist)
						max_obs_dist = max(max_obs_dist, dist)
		elif observer["type"] == "single_point":
			x = observer["x"]*dist_multiplier
			y = observer["y"]*dist_multiplier
			z = observer["z"]*dist_multiplier
			
			for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
				for corner_coords in [(rotor.radius, rotor.radius), (rotor.radius, -rotor.radius), (-rotor.radius, rotor.radius), (-rotor.radius, -rotor.radius)]:
					corner = FVec3([
						x - (rotor.frame.global_position()[0] + corner_coords[0]),
						y - (rotor.frame.global_position()[1] + corner_coords[1]),
						z - rotor.frame.global_position()[2]
					])

					dist = math.sqrt(corner[0]*corner[0] + corner[1]*corner[1] + corner[2]*corner[2])

					min_obs_dist = min(min_obs_dist, dist)
					max_obs_dist = max(max_obs_dist, dist)

		min_propagation_time_to_observer = min_obs_dist/flight_condition["sos"]
		max_propagation_time_to_observer = max_obs_dist/flight_condition["sos"]
		ref_revolution_time = 2.0*math.pi/min_omega
		revolution_offset = np.ceil(ref_revolution_time / min_propagation_time_to_observer)
		t_min = min_propagation_time_to_observer
		if(revolution_offset >= post_conv_revolutions):
			t_max = t_min + post_conv_revolutions*ref_revolution_time
		else:
			t_max = t_min + (post_conv_revolutions - revolution_offset)*ref_revolution_time

		nt = int(round((t_max - t_min)/dt))

		for rotor_idx, rotor in enumerate(vehicle.aircraft.rotors):
			wopwop_motion[rotor.frame.name]["omega"] = vehicle.input_state.rotor_inputs[rotor_idx].angular_velocity

		def pitch_harmonics(rotor_idx):
			"""The pitch controls flown, as harmonics of a blade's azimuth: of cos, from the mean, and of sin."""
			group = rotor_trim_group[rotor_idx]
			if trim_mode == TRIM_MODE_RPM or group is None:
				collective = fixed_blade_pitches[rotor_idx][0]
			else:
				collective = np.mean(collective_pitch_array[group])
			if trim_mode != TRIM_MODE_COLLECTIVE:
				return [collective], []
			phase_3 = psi_3 - math.pi
			return ([collective, np.mean(cos_pitch_array[rotor_idx, 0]), 0.0, theta_3*math.cos(phase_3)],
				[np.mean(sin_pitch_array[rotor_idx, 0]), 0.0, theta_3*math.sin(phase_3)])

		pitches = [pitch_harmonics(rotor_idx) for rotor_idx in range(num_rotors)]

		for rotor_idx in range(num_rotors):
			wopwop_case_path = f'{wopwop_output_path}/rotor_{rotor_idx}/'

			if not path.isdir(wopwop_case_path):
				makedirs(wopwop_case_path, exist_ok=True)

			#def generate_wopwop_namelist(atmo, dt, V_inf, iterations, aoa, t_min, t_max, nt, observer_config, acoustics_config, wopwop_data_path, sos, aircraft, rotors, wopwop_motion, ac_input, wopwop_case_path, rotor_phases):			
			namelist = wopwop_input_files_generator.generate_wopwop_namelist(
				atmo,
				dt,
				flight_condition["V_inf"],
				recorded_samples,
				flight_condition["aoa"]*(math.pi/180.0),
				t_min,
				t_max,
				nt,
				observer,
				acoustics,
				wopwop_data_path,
				flight_condition["sos"],
				vehicle.aircraft,
				[vehicle.aircraft.rotors[rotor_idx]],
				wopwop_motion,
				vehicle.input_state,
				wopwop_case_path,
				[rotor_phases[rotor_idx]],
				rotor_idx,
				bwi_params,
				geom_directory,
				[pitches[rotor_idx]]
			)

			namelists.append(namelist)

		wopwop_case_path = f'{wopwop_output_path}/full_system/'

		if not path.isdir(wopwop_case_path):
			makedirs(wopwop_case_path, exist_ok=True)

		namelist = wopwop_input_files_generator.generate_wopwop_namelist(
			atmo,
			dt,
			flight_condition["V_inf"],
			recorded_samples,
			flight_condition["aoa"]*(math.pi/180.0),
			t_min,
			t_max,
			nt,
			observer,
			acoustics,
			wopwop_data_path,
			flight_condition["sos"],
			vehicle.aircraft,
			vehicle.aircraft.rotors,
			wopwop_motion,
			vehicle.input_state,
			wopwop_case_path,
			rotor_phases,
			rotor_idx,
			bwi_params,
			geom_directory,
			pitches
		)

		namelists.append(namelist)

	return average_C_Ts, namelists, result_dictionary
