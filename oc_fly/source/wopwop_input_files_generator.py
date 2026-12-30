import sys
import os

sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}/dependencies/OpenCOPTER')
sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}/dependencies/wopwopd')

from libopencopter import *
from libwopwopd import *
import numpy as np
import math

from os import path, makedirs

RAD_TO_HZ = 0.1591549

# lol
def flatten_children(frame, termination_type):
	def _flatten_children(frame, termination_type):

		if (frame.get_frame_type() != termination_type):

			components = _flatten_children(frame.parent, termination_type)

			#if (frame.parent.get_frame_type() == FrameType_rotor()):
			components.append(frame)
			#else:
			#	components.append(frame.parent)
				
			return components

		if (frame.get_frame_type() == FrameType_rotor()) or (frame.get_frame_type() == FrameType_aircraft()):
			return []
		else:
			return frame
		
	flat_children = _flatten_children(frame, termination_type)
	#flat_children = flat_children[1:len(flat_children)]
	return flat_children

def set_harmonics(cb, A, B):
	"""Turn cb by A[0] and the harmonics, from the first, of cos (A[1:]) and sin (B) of the blade's azimuth."""
	cb.AngleType = AngleType_periodic()
	cb.A0 = A[0]
	# PSU-WOPWOP subtracts them, and needs at least one, even for a constant angle.
	cb.A = [-a for a in A[1:]] or [0.0]
	cb.B = [-b for b in B] or [0.0]

def make_cb(frame, wopwop_motion, rotor_phase):
	new_cb = CB()
	new_cb.Title = frame.name
	new_cb.TranslationType = TranslationType_time_independant()

	frame_pos = frame.local_position()
	new_cb.TranslationValue = FVec3([frame_pos[0], frame_pos[1], frame_pos[2]])

	angle = frame.local_rotation_angle()
	axis = frame.local_rotation_axis()

	new_cb.AxisType = AxisType_time_independant()

	if not math.isnan(angle):
		new_cb.AxisValue = FVec3([axis[0], axis[1], axis[2]])

	if frame.name in wopwop_motion:
		motion = wopwop_motion[frame.name]
		motion_type = motion["type"]

		motion_axis = wopwop_motion[frame.name]['vector']
		new_cb.AxisValue = FVec3([motion_axis[0], motion_axis[1], motion_axis[2]])

		if motion_type == "constant":
			new_cb.AngleType = AngleType_known_function()
			new_cb.Omega = motion["omega"]
			new_cb.Rotation = True
		if motion_type == "fourier":
			set_harmonics(new_cb, motion["A"], motion["B"])

		if rotor_phase is not None:
			new_cb.Psi0 = rotor_phase

	else:
		new_cb.AngleType = AngleType_time_independant()
		if not math.isnan(angle):
			new_cb.AngleValue = angle
			if frame.parent and frame.parent.get_frame_type() == FrameType_rotor():
				new_cb.Psi0 = (angle - math.pi)
	
	return new_cb

def build_surface_cntr(rotor, blade, cobs, pitch, omega):
	"""The blade's surface, for thickness noise. It has the blade's motion and pitches
	besides: the pitch controls are not in the frames, whose axes the loads are in. pitch
	is their harmonics of the blade's azimuth, of cos from the mean and of sin, in rad. The
	elastic twist is left out."""
	cntr = ContainerIn()
	cntr.Title = blade.frame.name + " surface container"
	rotor_name = rotor.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	blade_name = blade.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	cntr.patchGeometryFile = f"../data/{rotor_name}_{blade_name}_surface.dat"

	cb = CB()
	cb.Title = blade.frame.name + " pitch"
	cb.TranslationType = TranslationType_time_independant()
	cb.TranslationValue = FVec3([0, 0, 0])
	cb.AxisType = AxisType_time_independant()
	# Nose up, whichever way the rotor turns.
	cb.AxisValue = FVec3([math.copysign(1.0, omega), 0, 0])
	set_harmonics(cb, *pitch)
	cntr.cobs = cobs + [cb]
	return cntr

def build_blade_cntr(rotor, rotor_idx, blade, blade_idx, environment_in, wopwop_motion, include_broadband, include_bwi, bwi_params):
	blade_cntr = ContainerIn()

	blade_cntr.BPMNoiseFlag = include_broadband
	if include_bwi:
		blade_cntr.BWINoiseFlag = include_bwi

	blade_cntr.Title = blade.frame.name + " container"

	rotor_name = rotor.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	blade_name = blade.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')

	blade_cntr.patchGeometryFile = f"../data/{rotor_name}_{blade_name}_geometry.dat"
	
	if environment_in.loadingNoiseFlag:
		blade_cntr.patchLoadingFile = f"../data/{rotor_name}_{blade_name}_loading.dat"

	flat_frame_list = flatten_children(blade.frame, FrameType_rotor())

	cob_list = [make_cb(frame, wopwop_motion, None) for frame in flat_frame_list[:-1]]
	cob_list.append(make_cb(blade.frame, wopwop_motion, None))
	blade_cntr.cobs = cob_list

	if include_broadband:
		c = get_chord(blade)
		blade_bpm = BPMIn()
		blade_bpm.BPMNoiseFile = f"../data/blade_{rotor_idx}_{blade_idx}_bpm.dat"
		blade_bpm.nSect = len(c)
		blade_bpm.uniformBlade = UniformType_uniform()
		blade_bpm.sectChordFlag = BPMFlagType_file_value()
		blade_bpm.sectLengthFlag = BPMFlagType_file_value()
		#blade_bpm.TEThicknessFlag = BPMFlagType_file_value()
		blade_bpm.TEThickness = 0.005
		blade_bpm.TEThicknessFlag = BPMFlagType_user_value()
		blade_bpm.TEflowAngleFlag = BPMFlagType_file_value()
		blade_bpm.TipLCS = 2.0*math.pi
		blade_bpm.SectAOAFlag = BPMFlagType_file_value()
		blade_bpm.UFlag = BPMFlagType_file_value()
		blade_bpm.BLtrip = TripType_hard_trip()
		blade_bpm.LBLVSnoise = False
		blade_bpm.TBLTEnoise = True
		blade_bpm.bluntNoise = False
		blade_bpm.bladeTipNoise = False
		blade_bpm.DirectivityFlag = True

		blade_cntr.bpm_in = blade_bpm

	if include_bwi:
		c = get_chord(blade)
		blade_bwi = BWIIn()
		blade_bwi.BWINoiseFile = f"../data/blade_{rotor_idx}_{blade_idx}_bwi.dat"
		blade_bwi.nSect = len(c)
		blade_bwi.uniformBlade = UniformType_uniform()
		blade_bwi.sectChordFlag = BPMFlagType_file_value()
		blade_bwi.sectLengthFlag = BPMFlagType_compute()
		blade_bwi.UFlag = BPMFlagType_compute()
		
		if bwi_params is not None:
			blade_bwi.startFrequency = bwi_params["start_frequency"]
			blade_bwi.cutOffFrequency = bwi_params["cutOff_frequency"]
			blade_bwi.nFreq = bwi_params["nFreq"]
		
		blade_cntr.bwi_in = blade_bwi
	
	return blade_cntr

def build_rotor_cntr(rotor, rotor_idx, environment_in, wopwop_motion, rotor_phase, include_broadband, include_bwi, bwi_params, pitch, omega):
	# rotor_cntr = ContainerIn()
	# rotor_cntr.Title = rotor.frame.name + " container"

	# flat_frame_list = flatten_children(rotor.frame, FrameType_aircraft())

	# rotor_cntr.cobs = [make_cb(frame, wopwop_motion, None) for frame in flat_frame_list[:-1]] + [make_cb(flat_frame_list[-1], wopwop_motion, rotor_phase)]

	# rotor_cntr.children = 
	flat_frame_list = flatten_children(rotor.frame, FrameType_aircraft())
	rotor_cobs = [make_cb(frame, wopwop_motion, None) for frame in flat_frame_list[:-1]] + [make_cb(flat_frame_list[-1], wopwop_motion, rotor_phase)]
	blade_containers = [build_blade_cntr(rotor, rotor_idx, blade, blade_idx, environment_in, wopwop_motion, include_broadband, include_bwi, bwi_params) for blade_idx, blade in enumerate(rotor.blades)]

	for blade_container in blade_containers:
		new_blade_cobs = rotor_cobs + blade_container.cobs
		blade_container.cobs = new_blade_cobs

	if environment_in.thicknessNoiseFlag:
		blade_containers += [build_surface_cntr(rotor, blade, blade_containers[blade_idx].cobs, pitch, omega) for blade_idx, blade in enumerate(rotor.blades)]

	return blade_containers

def flatten(xss):
	return [x for xs in xss for x in xs]

def generate_wopwop_namelist(atmo, dt, V_inf, samples, aoa, t_min, t_max, nt, observer_config, acoustics_config, wopwop_data_path, sos, aircraft, rotors, wopwop_motion, ac_input, wopwop_case_path, rotor_phases, rotor_idx2, bwi_params, geom_directory, pitches):
	# rotor_phases and pitches are of the rotors given; rotor_idx2 is the aircraft's
	# index of the rotor when there is only one of them.

	aircraft_cob = CB()
	aircraft_cob.Title = "Forward Velocity"
	aircraft_cob.TranslationType = TranslationType_known_function()
	aircraft_cob.AH = FVec3([0, 0, 0])
	# OpenCOPTER's freestream is +x (the wake convects in +x), so the aircraft
	# flies in -x through the still medium. Flying in +x would carry the loads
	# tail-first: WOPWOP would see the advancing blade as retreating.
	aircraft_cob.VH = FVec3([-V_inf, 0, 0])
	aircraft_cob.Y0 = FVec3([0, 0, 0])

	aircraft_frame_change = CB()
	aircraft_frame_change.Title = "Frame Change"
	aircraft_frame_change.AxisType = AxisType_time_independant()
	aircraft_frame_change.AxisValue = FVec3([0, 0, 1])
	aircraft_frame_change.AngleType = AngleType_time_independant()
	aircraft_frame_change.AngleValue = 0.0 # math.pi

	aircraft_aoa_cb = CB()
	aircraft_aoa_cb.Title = "Aircraft aoa"
	aircraft_aoa_cb.AxisType = AxisType_time_independant()
	aircraft_aoa_cb.AxisValue = FVec3([0, 1, 0])
	aircraft_aoa_cb.AngleType = AngleType_time_independant()
	aircraft_aoa_cb.AngleValue = aoa

	wopwop_aircraft = ContainerIn()
	wopwop_aircraft.Title = aircraft.root_frame.name + " container"
	wopwop_aircraft.dTau = dt
	wopwop_aircraft.tauMax = dt*(samples - 1)
	wopwop_aircraft.cobs = [aircraft_cob, aircraft_frame_change, aircraft_aoa_cb]

	environment_constants = EnvironmentConstants()
	environment_constants.rho = atmo.density
	environment_constants.c = sos
	environment_constants.nu = atmo.dynamic_viscosity

	environment_in = EnvironmentIn()

	environment_in.pressureFolderName = acoustics_config["pressure_folder_name"] if "pressure_folder_name" in acoustics_config else "pressure"
	environment_in.SPLFolderName = acoustics_config["spl_folder_name"] if "spl_folder_name" in acoustics_config else "spl"
	environment_in.sigmaFolderName = acoustics_config["sigma_folder_name"] if "sigma_folder_name" in acoustics_config else "sigma"
	environment_in.debugLevel = acoustics_config["debug_level"] if "debug_level" in acoustics_config else 12
	environment_in.ASCIIOutputFlag = acoustics_config["ascii_output_flag"] if "ascii_output_flag" in acoustics_config else False
	environment_in.OASPLdBFlag = acoustics_config["oaspl_db_flag"] if "oaspl_db_flag" in acoustics_config else True
	environment_in.OASPLdBAFlag = acoustics_config["oaspl_dba_flag"] if "oaspl_dba_flag" in acoustics_config else False
	environment_in.spectrumFlag = acoustics_config["spectrum_flag"] if "spectrum_flag" in acoustics_config else False
	environment_in.SPLdBFlag = acoustics_config["spl_db_flag"] if "spl_db_flag" in acoustics_config else True
	environment_in.SPLdBAFlag = acoustics_config["spl_dba_flag"] if "spl_dba_flag" in acoustics_config else False
	environment_in.pressureGradient1AFlag = acoustics_config["pressure_gradient_1a_flag"] if "pressure_gradient_1a_flag" in acoustics_config else False
	environment_in.acousticPressureFlag = acoustics_config["acoustic_pressure_flag"] if "acoustic_pressure_flag" in acoustics_config else True
	environment_in.thicknessNoiseFlag = acoustics_config["thickness_noise_flag"] if "thickness_noise_flag" in acoustics_config else True
	environment_in.loadingNoiseFlag = acoustics_config["loading_noise_flag"] if "loading_noise_flag" in acoustics_config else True
	environment_in.totalNoiseFlag = acoustics_config["total_noise_flag"] if "total_noise_flag" in acoustics_config else True
	environment_in.sigmaFlag = acoustics_config["sigma_flag"] if "sigma_flag" in acoustics_config else False
	environment_in.loadingNoiseSigmaFlag = acoustics_config["loading_noise_sigma_flag"] if "loading_noise_sigma_flag" in acoustics_config else False
	environment_in.thicknessNoiseSigmaFlag = acoustics_config["thickness_noise_sigma_flag"] if "thickness_noise_sigma_flag" in acoustics_config else False
	environment_in.totalNoiseSigmaFlag = acoustics_config["total_noise_sigma_flag"] if "total_noise_sigma_flag" in acoustics_config else False
	environment_in.normalSigmaFlag = acoustics_config["normal_sigma_flag"] if "normal_sigma_flag" in acoustics_config else False
	environment_in.machSigmaFlag = acoustics_config["mach_sigma_flag"] if "mach_sigma_flag" in acoustics_config else False
	environment_in.observerSigmaFlag = acoustics_config["observer_sigma_flag"] if "observer_sigma_flag" in acoustics_config else False
	environment_in.velocitySigmaFlag = acoustics_config["velocity_sigma_flag"] if "velocity_sigma_flag" in acoustics_config else False
	environment_in.accelerationSigmaFlag = acoustics_config["acceleration_sigma_flag"] if "acceleration_sigma_flag" in acoustics_config else False
	environment_in.densitySigmaFlag = acoustics_config["density_sigma_flag"] if "density_sigma_flag" in acoustics_config else False
	environment_in.momentumSigmaFlag = acoustics_config["momentum_sigma_flag"] if "momentum_sigma_flag" in acoustics_config else False
	environment_in.pressureSigmaFlag = acoustics_config["pressure_sigma_flag"] if "pressure_sigma_flag" in acoustics_config else False
	environment_in.loadingSigmaFlag = acoustics_config["loading_sigma_flag"] if "loading_sigma_flag" in acoustics_config else False
	environment_in.areaSigmaFlag = acoustics_config["area_sigma_flag"] if "area_sigma_flag" in acoustics_config else False
	environment_in.MdotrSigmaFlag = acoustics_config["mdotr_sigma_flag"] if "mdotr_sigma_flag" in acoustics_config else False
	environment_in.iblankSigmaFlag = acoustics_config["iblank_sigma_flag"] if "iblank_sigma_flag" in acoustics_config else False
	environment_in.broadbandFlag = acoustics_config["broadband_flag"] if "broadband_flag" in acoustics_config else False

	want_bwi = ("BWI_flag" in acoustics_config) and acoustics_config["BWI_flag"]

	if want_bwi:
		environment_in.BWINoiseFlag = True

	indices = range(len(rotor_phases)) if len(rotor_phases) > 1 else [rotor_idx2]
	wopwop_aircraft.children = flatten([
		build_rotor_cntr(rotor, idx, environment_in, wopwop_motion, phase, environment_in.broadbandFlag, want_bwi, bwi_params, pitch, ac_input.rotor_inputs[idx].angular_velocity)
		for idx, rotor, phase, pitch in zip(indices, rotors, rotor_phases, pitches)
	])
	
	R = 1
	num_blades = 1
	ref_omega = 1
	if ("reference_rotor" not in observer_config):
		raise Exception("Required key 'reference_rotor' not found in observer config file")
	elif ("radii_relative" in observer_config) and observer_config["radii_relative"]:
		R = aircraft.rotors[observer_config['reference_rotor']].radius
	
	num_blades = aircraft.rotors[observer_config['reference_rotor']].blades.length()
	ref_omega = ac_input.rotor_inputs[observer_config['reference_rotor']].angular_velocity

	blade_passing_freq = num_blades*abs(ref_omega)*RAD_TO_HZ
	
	observer = ObserverIn()

	observer.Title = "Mic array"
	observer.nt = nt
	observer.tMin = t_min
	observer.tMax = t_max

	if observer_config["type"] == "plane":
		observer.nbx = observer_config["nb"][0]
		observer.nby = observer_config["nb"][1]
		observer.nbz = observer_config["nb"][2]
		if observer_config["radii_relative"]:
			observer.xMin = observer_config["min"][0]*R
			observer.xMax = observer_config["max"][0]*R
			observer.yMin = observer_config["min"][1]*R
			observer.yMax = observer_config["max"][1]*R
			observer.zMin = observer_config["min"][2]*R
			observer.zMax = observer_config["max"][2]*R
		else:
			observer.xMin = observer_config["min"][0]
			observer.xMax = observer_config["max"][0]
			observer.yMin = observer_config["min"][1]
			observer.yMax = observer_config["max"][1]
			observer.zMin = observer_config["min"][2]
			observer.zMax = observer_config["max"][2]

	elif observer_config["type"] == "sphere":
		observer.nbTheta = observer_config["nb_theta"]
		observer.nbPsi = observer_config["nb_psi"]
		observer.thetaMin = observer_config["theta_min"]*(math.pi/180.0)
		observer.thetaMax = observer_config["theta_max"]*(math.pi/180.0)
		observer.psiMin = observer_config["psi_min"]*(math.pi/180.0)
		observer.psiMax = observer_config["psi_max"]*(math.pi/180.0)
		if observer_config["radii_relative"]:
			observer.radius = observer_config["radius"]*R
		else:
			observer.radius = observer_config["radius"]

	elif observer_config["type"] == "points":
		with open(f"{wopwop_data_path}/observers.dat", 'w') as observer_file:
			# Like the other observer types, radii_relative gives the
			# coordinates in rotor radii.
			scale = R if observer_config.get("radii_relative", False) else 1.0
			observer_file.write(f"{''.join([f'{l} ' for l in observer_config['layout']])}\n")
			observer_file.write(f"{''.join([f'{l*scale} ' for l in observer_config['x']])}\n")
			observer_file.write(f"{''.join([f'{l*scale} ' for l in observer_config['y']])}\n")
			observer_file.write(f"{''.join([f'{l*scale} ' for l in observer_config['z']])}\n")

			observer.fileName = f"../data/observers.dat"

	elif observer_config["type"] == "single_point":
		if observer_config["radii_relative"]:
			observer.xLoc = observer_config["x"]*R
			observer.yLoc = observer_config["y"]*R
			observer.zLoc = observer_config["z"]*R
		else:
			observer.xLoc = observer_config["x"]
			observer.yLoc = observer_config["y"]
			observer.zLoc = observer_config["z"]

	elif observer_config["type"] == "external_file":
		observer.fileName = observer_config["fileName"]
		external_observer_file = f'{geom_directory}/{observer.fileName}'
		os.system(f'cp {external_observer_file} {wopwop_case_path}')  


	if "ntMultiplier" in observer_config:
		observer.nt = observer_config["ntMultiplier"]*nt


	if "low_pass_cutoff" in observer_config:
		if observer_config["cutoff_units"] == "bpf":
			observer.lowPassFrequency = observer_config["low_pass_cutoff"]*blade_passing_freq
		else:
			observer.lowPassFrequency = observer_config["low_pass_cutoff"]

	if "high_pass_cutoff" in observer_config:
		if observer_config["cutoff_units"] == "bpf":
			observer.highPassFrequency = observer_config["high_pass_cutoff"]*blade_passing_freq
		else:
			observer.highPassFrequency = observer_config["high_pass_cutoff"]

	# "body" (the default): the observers move and rotate with the aircraft,
	# angle of attack included. "wind": they move with the aircraft but stay
	# level in the wind axes, like a wind-tunnel microphone traverse.
	observer_frame = observer_config.get("frame", "body")
	if observer_frame == "body":
		observer.cobs = wopwop_aircraft.cobs
	elif observer_frame == "wind":
		observer.cobs = [aircraft_cob, aircraft_frame_change]
	else:
		raise ValueError(f'Unrecognized observer frame: {observer_frame!r}; expected "body" or "wind"')

	if ("attached_to_aircraft" in observer_config) and observer_config["attached_to_aircraft"]:
		observer.cobs = []
		observer.attachedTo = wopwop_aircraft.Title

	if "frequency_ranges" in observer_config:

		if not path.isdir(f'{wopwop_case_path}/segmentProcess'):
			makedirs(f'{wopwop_case_path}/segmentProcess', exist_ok=True)

		range_list = []
		for frequency_range in observer_config["frequency_ranges"]:
			range_in = RangeIn()
			range_in.Title = frequency_range["name"]
			
			if "high_pass_cutoff" in frequency_range:
				if frequency_range["cutoff_units"] == "bpf":
					range_in.minFrequency = frequency_range["high_pass_cutoff"]*blade_passing_freq
				else:
					range_in.minFrequency = frequency_range["high_pass_cutoff"]

			if "low_pass_cutoff" in frequency_range:
				if frequency_range["cutoff_units"] == "bpf":
					range_in.maxFrequency = frequency_range["low_pass_cutoff"]*blade_passing_freq
				else:
					range_in.maxFrequency = frequency_range["low_pass_cutoff"]

			range_list.append(range_in)
		
		observer.ranges = range_list

	namelist = Namelist()
	namelist.environment_in = environment_in
	namelist.environment_constants = environment_constants
	namelist.observers = [observer]
	namelist.containers = [wopwop_aircraft]

	return namelist

def loading_line_ratio(r, xi):
	"""Radial spacing of a blade's stations over their spacing along the quarter chord.

	WOPWOP takes the loads of the lifting line per unit length of the line, and
	weights each station by half the distance to its neighbours; the loads of the
	aerodynamics are per unit radius. One where the blade is not swept. r and xi are
	over the same length.
	"""
	dr = np.abs(np.diff(r))
	ds = np.hypot(dr, np.diff(xi))
	def at_stations(d):
		return np.concatenate(([d[0]], d[:-1] + d[1:], [d[-1]]))
	return at_stations(dr)/at_stations(ds)

# Radial stations blade_surface adds to those of the blade, for the ends.
END_STATIONS = 4

def closed_section(xsection):
	"""An airfoil's points, from the trailing edge around the leading edge and back, with
	the gap at the trailing edge closed in proportion to the distance from the leading edge."""
	points = np.asarray(xsection, dtype=float)
	nose = points[:, 0].argmin()
	first, last = points[0, 1], points[-1, 1]
	middle = 0.5*(first + last)
	points[:nose + 1, 1] -= (first - middle)*points[:nose + 1, 0]
	points[nose + 1:, 1] -= (last - middle)*points[nose + 1:, 0]
	return points

def blade_surface(xsection, r, twist, R, chord, thickness, y, omega):
	"""The blade's surface for thickness noise, in the patch's axes: x along the span, y the
	way the blade turns for positive omega, z up. Nodes and outward normals, each
	section point x station x 3.

	The surface has to be closed: a hole in it adds noise of its own, 1 to 2 dB in the rotor's
	plane from the gap at the trailing edge and the open ends. So the trailing edge has no gap, and at the
	root and the tip two more stations each cap the end: one of the end's own points, with
	the cap's normals, and one of the points moved to the chord line.

	xsection is of a NACA 0012, scaled to each station's thickness. r is over R; chord and y,
	the quarter chord's offset, are in m.
	"""
	ends = np.concatenate(([0, 0], np.arange(len(r)), [len(r) - 1]*2))
	r, twist, chord, thickness, y = (np.asarray(a, dtype=float)[ends] for a in (r, twist, chord, thickness, y))
	section = closed_section(xsection)
	forward = math.copysign(1.0, omega)*(0.25 - section[:, 0, None])*chord
	up = section[:, 1, None]*chord*thickness/0.12
	up[:, [0, -1]] = 0.0
	tilt = math.copysign(1.0, omega)*twist
	nodes = np.stack([
		np.broadcast_to(R*r, forward.shape),
		forward*np.cos(tilt) - up*np.sin(tilt) + y,
		forward*np.sin(tilt) + up*np.cos(tilt)
	], axis=-1)

	# Vector area of each cell, half the product of its diagonals, shared among its corners.
	area = 0.5*np.cross(nodes[1:, 1:] - nodes[:-1, :-1], nodes[:-1, 1:] - nodes[1:, :-1])
	normals = np.zeros(nodes.shape)
	normals[1:, 1:] += area
	normals[1:, :-1] += area
	normals[:-1, 1:] += area
	normals[:-1, :-1] += area
	# Outward: the volume the surface encloses is then positive.
	if (area*(nodes[1:, 1:] + nodes[:-1, :-1])).sum() < 0:
		normals = -normals
	length = np.linalg.norm(normals, axis=-1, keepdims=True)
	return nodes, normals/np.where(length > 0, length, 1.0)

def write_wopwop_geometry(airfoil_xsection, output_path, rotor, blade, include_thickness, omega):
	print("Building wopwop geometry")

	R = rotor.radius
	r = get_r(blade)
	# The quarter chord's offset is over the rotor radius too, along the patch's y.
	x = [R*_x for _x in get_xi(blade)]

	r = [_r - blade.r_c for _r in r]

	# The blade chord is stored over the rotor radius, as in the aerodynamics.
	real_chord = [c*R for c in get_chord(blade)]
	thickness = get_thickness(blade)

	nodes, normals = blade_surface(airfoil_xsection, r, get_twist(blade), R, real_chord, thickness, x, omega)
	blade_geom = GeometryData(num_nodes = nodes[..., 0].size)
	for axis, set_nodes, set_normals in (
		(0, blade_geom.set_x_nodes, blade_geom.set_x_normals),
		(1, blade_geom.set_y_nodes, blade_geom.set_y_normals),
		(2, blade_geom.set_z_nodes, blade_geom.set_z_normals)
	):
		# The stations run fastest.
		set_nodes(nodes[..., axis].ravel().astype(np.float32))
		set_normals(normals[..., axis].ravel().astype(np.float32))
	lifting_line_geom = GeometryData(num_nodes = len(r))

	lifting_line_geom.set_x_nodes([R*_r for _r in r])
	lifting_line_geom.set_y_nodes(x)
	#lifting_line_geom.set_y_nodes(np.zeros(len(r), dtype=np.single))
	lifting_line_geom.set_z_nodes(np.zeros(len(r), dtype=np.single))

	lifting_line_geom.set_x_normals(np.zeros(len(r), dtype=np.single))
	lifting_line_geom.set_y_normals(np.zeros(len(r), dtype=np.single))
	lifting_line_geom.set_z_normals(np.ones(len(r), dtype=np.single))

	rotor_name = rotor.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	blade_name = blade.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')

	def write(file_name, patch_name, i_max, j_max, patch):
		geometry = GeometryFile(
			comment = "Blade geometry",
			units = "Pa",
			data_alignment = DataAlignment_node_centered(),
			zone_headers = [ConstantStructuredGeometryHeader(name = patch_name, i_max = i_max, j_max = j_max)]
		)
		geom_file = create_geometry_file(geometry, f"{output_path}/{rotor_name}_{blade_name}_{file_name}.dat")
		append_geometry_data(geom_file, patch, 0)
		close_geometry_file(geom_file)

	write("geometry", "lifting line", len(r), 1, lifting_line_geom)
	# On its own, as it pitches and the loads' axes do not.
	if include_thickness:
		write("surface", "blade", len(r) + END_STATIONS, len(airfoil_xsection), blade_geom)

def build_wopwop_loading(rotor, blade, iterations, output_path):
	zone_headers = [
		AperiodicStructuredHeader(
			name = "Lift line loading",
			timesteps = iterations,
			i_max = len(get_r(blade)),
			j_max = 1,
			zone = 1,
			compute_thickness = False,
			has_data = True
		)
	]

	loading = AperiodicStructuredVectorLoadingFile(
		comment = "Blade loading",
		reference_frame = ReferenceFrame_patch_fixed(),
		data_alignment = DataAlignment_node_centered(),
		zone_headers = zone_headers
	)
	
	rotor_name = rotor.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	blade_name = blade.frame.name.replace(' ', '_').replace('\t', '_').replace('\n', '_')
	loading_file = create_loading_file(loading, f"{output_path}/{rotor_name}_{blade_name}_loading.dat")
	return loading_file

def build_wopwop_bpm(rotor_idx, blade_idx, iterations, bpm_file_header, chord, section_length, output_path):
	bpm_file = AperiodicBPMFile(bpm_file_header, iterations)

	te_thickness = 0.05*np.ones(chord.shape, dtype=np.single)
	te_flow_angle = 0.0*np.ones(chord.shape, dtype=np.single)

	bpm_file_handle = create_aperiodic_bpm_file(bpm_file, f"{output_path}/blade_{rotor_idx}_{blade_idx}_bpm.dat", chord, section_length, te_thickness, te_flow_angle)
	return bpm_file_handle

def build_wopwop_bwi(rotor_idx, blade_idx, iterations, bwi_file_header, chord, section_length, output_path):
	bwi_file = AperiodicBWIFile(bwi_file_header, iterations)

	bwi_file_handle = create_aperiodic_bwi_file(bwi_file, f"{output_path}/blade_{rotor_idx}_{blade_idx}_bwi.dat", chord, section_length)
	return bwi_file_handle