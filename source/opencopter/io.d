module opencopter.io;

import opencopter.aircraft;
import opencopter.airfoilmodels;
import opencopter.math;
import opencopter.memory;
import opencopter.wake;

import numd.linearalgebra.matrix : Vector;

import std.algorithm;
import std.array;
import std.conv;
import std.exception : enforce;
import std.file : readText;
import std.math;
import std.range;
import std.stdio;
import std.typecons	: Tuple, tuple;

import kxml.xml;

immutable ulong WAKE_MAGIC = 0xb4aca933bc40db78;
immutable ulong WAKE_VERSION = 1;

struct WakeFile {
	File file;
	double[] tip_buffer;
	double[] shed_buffer;

	this(string filename, size_t wake_history_length, size_t elements) {
		file = File(filename, "wb");
		tip_buffer = new double[wake_history_length];
		shed_buffer = new double[elements];
	}
}

auto start_wake_timehistory_file(AG, AIS)(string filename, double dt, auto ref AG aircraft_geometry, auto ref AIS aircraft_input_state, size_t wake_history_length, size_t shed_filaments, double aoa, size_t elements) {
	auto wake_file = WakeFile(filename, wake_history_length, elements);

	ulong[] meta_1_buff = [
		WAKE_MAGIC,
		WAKE_VERSION,
		aircraft_geometry.rotors.length.to!ulong,
		wake_history_length.to!ulong,
		shed_filaments.to!ulong
	];
	double[] meta_2_buff = [dt];
	wake_file.file.rawWrite(meta_1_buff);
	wake_file.file.rawWrite(meta_2_buff);

	foreach(r_idx; 0..aircraft_geometry.rotors.length) {
		meta_1_buff = [aircraft_geometry.rotors[r_idx].blades.length.to!ulong];
		wake_file.file.rawWrite(meta_1_buff);
		meta_2_buff = [
			aoa,
			aircraft_geometry.rotors[r_idx].origin[0],
			aircraft_geometry.rotors[r_idx].origin[1],
			aircraft_geometry.rotors[r_idx].origin[2],
			aircraft_input_state.rotor_inputs[r_idx].angular_velocity
		];
		wake_file.file.rawWrite(meta_2_buff);
	}

	return wake_file;
}

void write_wake_timestep(W)(ref WakeFile wake_file, auto ref W wake, size_t timestep) {
	
	ulong[] timestep_buff = [timestep.to!ulong];
	wake_file.file.rawWrite(timestep_buff);

	foreach(r_idx, ref rotor_wake; wake.rotor_wakes) {
		foreach(b_idx, ref shed_vortices; rotor_wake.shed_vortices) {
			foreach(ref shed_vortex; shed_vortices.shed_filaments) {
				shed_vortex.get_wake_component!"x"(wake_file.shed_buffer);
				wake_file.file.rawWrite(wake_file.shed_buffer);
				shed_vortex.get_wake_component!"y"(wake_file.shed_buffer);
				wake_file.file.rawWrite(wake_file.shed_buffer);
				shed_vortex.get_wake_component!"z"(wake_file.shed_buffer);
				wake_file.file.rawWrite(wake_file.shed_buffer);
				shed_vortex.get_wake_component!"v_z"(wake_file.shed_buffer);
				wake_file.file.rawWrite(wake_file.shed_buffer);
				shed_vortex.get_wake_component!"gamma"(wake_file.shed_buffer);
				wake_file.file.rawWrite(wake_file.shed_buffer);
			}
		}

		foreach(b_idx, ref tip_vortex; rotor_wake.tip_vortices) {
			tip_vortex.get_wake_component!"x"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"y"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"z"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"v_z"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"gamma"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"r_c"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
			tip_vortex.get_wake_component!"d_volume"(wake_file.tip_buffer);
			wake_file.file.rawWrite(wake_file.tip_buffer);
		}
	}
}

enum PlanarSymetry {
	none = 0,
	xy = 1,
	xz = 2,
	xy_xz = 3,
	yz = 4,
	xy_yz = 5,
	xz_yz = 6,
	xy_xz_yz = 7
}

immutable Mat4[PlanarSymetry] symmetry_mats;
immutable InterpMap interp_map;
shared static this() {
	symmetry_mats = [
		PlanarSymetry.xy: Mat4(
			1, 0, 0, 0,
			0, 1, 0, 0,
			0, 0, -1, 0,
			0, 0, 0, 1),
		PlanarSymetry.xz: Mat4(
			1, 0, 0, 0,
			0, -1, 0, 0,
			0, 0, 1, 0,
			0, 0, 0, 1),
		PlanarSymetry.yz: Mat4(
			-1, 0, 0, 0,
			0, 1, 0, 0,
			0, 0, 1, 0,
			0, 0, 0, 1)
	];

	interp_map[CurveType.linear] = &linear;
	interp_map[CurveType.spline_pchip] = &spline_pchip;
	interp_map[CurveType.cubic_bezier] = &cubic_bezier;
	interp_map[CurveType.cubic_bezier_approx] = &cubic_bezier_approx;
}

alias VspFrameData = Tuple!(Frame*, "frame", string, "parent_id", string[], "child_ids", PlanarSymetry, "symmetry", int, "symmetry_parent", XmlNode, "xml_node");
alias InterpFunc = double[] function(double[], double[], double[]);
alias InterpMap = InterpFunc[CurveType];


enum CurveType {
	linear = 0,
	spline_pchip = 1,
	cubic_bezier = 2,
	cubic_bezier_approx = 3
}

double[] cubic_bezier(double[] control_points, double[] control_values, double[] radial_points) {
	double[] values = new double[radial_points.length];

	foreach(idx, ref r; radial_points) {

		size_t max_idx = size_t.max;
		for(size_t c_idx = 3; c_idx < control_points.length; c_idx += 3) {
			if(r < control_points[c_idx]) {
				max_idx = c_idx;
				break;
			}
		}

		immutable double min_control_point = control_points[max_idx - 3];
		immutable double max_control_point = control_points[max_idx];
		immutable double interval = max_control_point - min_control_point;

		immutable double t = (r - min_control_point)/interval;

		immutable double p0 = control_values[max_idx - 3];
		immutable double p1 = control_values[max_idx - 2];
		immutable double p2 = control_values[max_idx - 1];
		immutable double p3 = control_values[max_idx];

		values[idx] = (1.0 - t)^^3.0*p0 + 3.0*(1.0 - t)^^2.0*t*p1 + 3.0*(1.0 - t)*t^^2.0*p2 + t^^3.0*p3;
	}

	return values;
}

double[] spline_pchip(double[] control_points, double[] control_values, double[] radial_points) {
	double[] values = new double[radial_points.length];

	// double[] m = new double[control_points.length];

	// foreach(m_idx, ref _m; m) {
	// 	// if(m_idx == 0) {
	// 	// 	_m = (control_values[m_idx + 1] - control_values[m_idx])/(control_points[m_idx + 1] - control_points[m_idx]);
	// 	// } else/+ if(m_idx == m.length - 1)+/ {
	// 	// 	_m = (control_values[m_idx] - control_values[m_idx - 1])/(control_points[m_idx] - control_points[m_idx - 1]);
	// 	// }/+ else {
	// 	// 	_m = 0.5*(
	// 	// 		(control_values[m_idx] - control_values[m_idx - 1])/(control_points[m_idx] - control_points[m_idx - 1]) + 
	// 	// 		(control_values[m_idx] - control_values[m_idx + 1])/(control_points[m_idx] - control_points[m_idx + 1])
	// 	// 	);
	// 	// }+/

	// 	if(m_idx == m.length - 1) {
	// 		_m = (control_values[m_idx] - control_values[m_idx - 1])/(control_points[m_idx] - control_points[m_idx - 1]);
	// 	} else {
	// 		_m = (control_values[m_idx + 1] - control_values[m_idx])/(control_points[m_idx + 1] - control_points[m_idx]);
	// 	}
	// }

	// writeln("m = ", m, ";");
	// writeln("control_points = ", control_points, ";");
	// writeln("control_values = ", control_values, ";");

	// foreach(idx, ref r; radial_points) {

	// 	size_t max_idx = size_t.max;
	// 	for(size_t c_idx = 0; c_idx < control_points.length; c_idx++) {
	// 		if(r < control_points[c_idx]) {
	// 			max_idx = c_idx;
	// 			break;
	// 		}
	// 	}

	// 	immutable double min_control_point = control_points[max_idx - 1];
	// 	immutable double max_control_point = control_points[max_idx];
	// 	immutable double interval = max_control_point - min_control_point;

	// 	immutable double p0 = control_values[max_idx - 1];
	// 	immutable double p1 = control_values[max_idx];

	// 	immutable double m0 = m[max_idx - 1];
	// 	immutable double m1 = m[max_idx];

	// 	immutable double t = (r - min_control_point)/interval;

	// 	values[idx] = 
	// 		(2.0*t^^3 - 3.0*t^^2.0 + 1.0)*p0 + 
	// 		(t^^3 - 2.0*t^^2.0 + t)*m0 + 
	// 		(-2.0*t^^3 + 3.0*t^^2.0)*p1 + 
	// 		(t^^3 - t^^2.0)*m1;
	// }
	enforce(false, "Spline (PCHIP) not supported by OpenCOPTER");
	return values;
}

double[] linear(double[] control_points, double[] control_values, double[] radial_points) {
	double[] values = new double[radial_points.length];

	foreach(idx, ref r; radial_points) {

		size_t max_idx = size_t.max;
		for(size_t c_idx = 1; c_idx < control_points.length; c_idx++) {
			if(r < control_points[c_idx]) {
				max_idx = c_idx;
				break;
			}
		}

		immutable double min_control_point = control_points[max_idx - 1];
		immutable double max_control_point = control_points[max_idx];
		immutable double interval = max_control_point - min_control_point;

		immutable double p1 = control_values[max_idx];
		immutable double p0 = control_values[max_idx - 1];

		immutable double m = (p1 - p0)/interval;
		immutable double b = p1 - m*max_control_point;

		values[idx] = m*r + b;
	}

	return values;
}

double[] cubic_bezier_approx(double[], double[], double[]) {
	enforce(false, "Approximate cubic bezier not supported by OpenCOPTER");
	return new double[0];
}

AircraftT!AC create_aircraft_from_vsp(ArrayContainer AC)(string filename, size_t elements = 48, size_t span_elements = 32, size_t chord_elements = 4) {
	import opencopter.config : chunk_size;

	// Pad to whole chunks, as generate_radius_points does for the blades.
	elements = elements%chunk_size == 0 ? elements : elements + (chunk_size - elements%chunk_size);

	AircraftT!AC ac;

	auto vsp_lines = readText(filename);

	auto root_node = vsp_lines.readDocument;

	auto file_version_nodes = root_node.parseXPath("/Vsp_Geometry/Version");
	enforce(file_version_nodes.length == 1, "Incorrect number of Vsp_Geometry/Version nodes. Expected 1 got "~file_version_nodes.length.to!string);
	auto file_version = file_version_nodes[0].getCData.to!int;

	enforce(file_version == 5, "Unsupported vsp3 file version. Version 5 supported, file is version "~file_version.to!string);

	auto search_list = root_node.parseXPath("/Vsp_Geometry/Vehicle/Geom");

	VspFrameData[string] geom_dict;

	foreach(geom; search_list) {

		auto parm_nodes = geom.parseXPath("ParmContainer");
		auto geom_base_nodes = geom.parseXPath("GeomBase");
		enforce(parm_nodes.length == 1, "Incorrect number of ParmContainer nodes. Expected 1 got "~parm_nodes.length.to!string);
		auto parm_node = parm_nodes[0];

		enforce(geom_base_nodes.length == 1, "Incorrect number of GeomBase nodes. Expected 1 got "~geom_base_nodes.length.to!string);
		auto geom_base_node = geom_base_nodes[0];

		auto geom_id_nodes = parm_node.parseXPath("ID");
		enforce(geom_id_nodes.length == 1, "Incorrect number of Geom ID nodes. Expected 1 got "~geom_id_nodes.length.to!string);
		string geom_id = geom_id_nodes[0].getCData;

		auto name_nodes = parm_node.parseXPath("Name");
		enforce(name_nodes.length == 1, "Incorrect number of Geom ID nodes. Expected 1 got "~name_nodes.length.to!string);
		string name = name_nodes[0].getCData;

		auto sym_nodes = parm_node.parseXPath("Sym");
		enforce(sym_nodes.length == 1, "Incorrect number of Sym nodes. Expected 1 got "~sym_nodes.length.to!string);
		auto sym_node = sym_nodes[0];

		auto axial_sym_nodes = sym_node.parseXPath("Sym_Axial_Flag");
		enforce(axial_sym_nodes.length == 1, "Incorrect number of Sym_Axial_Flag nodes. Expected 1 got "~axial_sym_nodes.length.to!string);
		auto axial_sym = axial_sym_nodes[0].getAttribute("Value").to!double.to!int;
		enforce(axial_sym == 0, "OpenCOPTER currently does not support axial symmetry");

		auto sym_ancestor_nodes = sym_node.parseXPath("Sym_Ancestor");
		enforce(sym_ancestor_nodes.length == 1, "Incorrect number of Sym_Ancestor nodes. Expected 1 got "~sym_ancestor_nodes.length.to!string);
		auto sym_ancestor = sym_ancestor_nodes[0].getAttribute("Value").to!double.to!int;

		auto planar_sym_nodes = sym_node.parseXPath("Sym_Planar_Flag");
		enforce(planar_sym_nodes.length == 1, "Incorrect number of Sym_Planar_Flag nodes. Expected 1 got "~planar_sym_nodes.length.to!string);
		auto planar_sym = planar_sym_nodes[0].getAttribute("Value").to!double.to!int.to!PlanarSymetry;
		enforce(
			(planar_sym == PlanarSymetry.xy) || (planar_sym == PlanarSymetry.xz) || (planar_sym == PlanarSymetry.yz) || (planar_sym == PlanarSymetry.none),
			"OpenCOPTER currently supports only a single plane of symmetry. Component: "~name
		);

		auto origin_flag_nodes = sym_node.parseXPath("Sym_Ancestor_Origin_Flag");
		enforce(origin_flag_nodes.length == 1, "Incorrect number of Sym_Ancestor_Origin_Flag nodes. Expected 1 got "~origin_flag_nodes.length.to!string);
		auto origin_flag = origin_flag_nodes[0].getAttribute("Value").to!double.to!bool;

		// "Attach" mirrors about the frame the ancestor is attached to instead of the
		// ancestor's own. That is its parent's frame, or the global one if it has none.
		if(origin_flag && sym_ancestor > 0) {
			sym_ancestor++;
		}

		auto translation_attach_nodes = parm_node.parseXPath("Attach/Trans_Attach_Flag");
		enforce(translation_attach_nodes.length == 1, "Incorrect number of Attach/Trans_Attach_Flag nodes. Expected 1 got "~translation_attach_nodes.length.to!string);
		auto translation_attach_flag = translation_attach_nodes[0].getAttribute("Value").to!double.to!int;

		auto rotation_attach_nodes = parm_node.parseXPath("Attach/Rots_Attach_Flag");
		enforce(rotation_attach_nodes.length == 1, "Incorrect number of Attach/Rots_Attach_Flag nodes. Expected 1 got "~rotation_attach_nodes.length.to!string);
		auto rotation_attach_flag = rotation_attach_nodes[0].getAttribute("Value").to!double.to!int;

		auto xform_nodes = parm_node.parseXPath("XForm");
		enforce(xform_nodes.length == 1, "Incorrect number of XForm nodes. Expected 1 got "~xform_nodes.length.to!string);
		auto xform_node = xform_nodes[0];

		auto x_rel_loc_nodes = xform_node.parseXPath("X_Rel_Location");
		enforce(x_rel_loc_nodes.length == 1, "Incorrect number of X_Rel_Location nodes. Expected 1 got "~x_rel_loc_nodes.length.to!string);

		auto y_rel_loc_nodes = xform_node.parseXPath("Y_Rel_Location");
		enforce(y_rel_loc_nodes.length == 1, "Incorrect number of Y_Rel_Location nodes. Expected 1 got "~y_rel_loc_nodes.length.to!string);

		auto z_rel_loc_nodes = xform_node.parseXPath("Z_Rel_Location");
		enforce(z_rel_loc_nodes.length == 1, "Incorrect number of Z_Rel_Location nodes. Expected 1 got "~z_rel_loc_nodes.length.to!string);

		auto x_rel_rot_nodes = xform_node.parseXPath("X_Rel_Rotation");
		enforce(x_rel_rot_nodes.length == 1, "Incorrect number of X_Rel_Rotation nodes. Expected 1 got "~x_rel_rot_nodes.length.to!string);
		
		auto y_rel_rot_nodes = xform_node.parseXPath("Y_Rel_Rotation");
		enforce(y_rel_rot_nodes.length == 1, "Incorrect number of Y_Rel_Rotation nodes. Expected 1 got "~y_rel_rot_nodes.length.to!string);
		
		auto z_rel_rot_nodes = xform_node.parseXPath("Z_Rel_Rotation");
		enforce(z_rel_rot_nodes.length == 1, "Incorrect number of Z_Rel_Rotation nodes. Expected 1 got "~z_rel_rot_nodes.length.to!string);

		auto position = Vec3(
			x_rel_loc_nodes[0].getAttribute("Value").to!double,
			y_rel_loc_nodes[0].getAttribute("Value").to!double,
			z_rel_loc_nodes[0].getAttribute("Value").to!double
		);

		auto children_id_nodes = geom_base_node.parseXPath("Child_List/Child/ID");

		string[] children_ids = children_id_nodes.map!(n => n.getCData).array;

		auto type_name_nodes = geom_base_node.parseXPath("TypeName");
		enforce(type_name_nodes.length == 1, "Incorrect number of TypeName nodes. Expected 1 got "~type_name_nodes.length.to!string);
		string type_name = type_name_nodes[0].getCData;

		auto parent_id_nodes = geom_base_node.parseXPath("ParentID");
		enforce(parent_id_nodes.length == 1, "Incorrect number of ParentID nodes. Expected 1 got "~parent_id_nodes.length.to!string);
		string parent_id = parent_id_nodes[0].getCData;

		if(parent_id != "NONE") {
			enforce(
				(translation_attach_flag == 1),
				"Settings XForm:Attach to Parent:Translate must be set to \"Comp\" when component is a child of another component. Component: "~name
			);
			enforce(
				(rotation_attach_flag == 1),
				"Settings XForm:Attach to Parent:Rotate must be set to \"Comp\" when component is a child of another component. Component: "~name
			);
		}
		
		FrameType frame_type;

		auto initial_axis = Vec3(1, 0, 0);

		if(type_name == "Hinge") {
			frame_type = FrameType.connection;

			auto hinge_nodes = parm_node.parseXPath("Hinge");
			enforce(hinge_nodes.length == 1, "Incorrect number of Hinge nodes. Expected 1 got "~hinge_nodes.length.to!string);
			auto hinge_node = hinge_nodes[0];

			auto x_hinge_rot_nodes = hinge_node.parseXPath("PrimXVecRel");
			enforce(x_hinge_rot_nodes.length == 1, "Incorrect number of PrimXVecRel nodes. Expected 1 got "~x_hinge_rot_nodes.length.to!string);
		
			auto y_hinge_rot_nodes = hinge_node.parseXPath("PrimYVecRel");
			enforce(y_hinge_rot_nodes.length == 1, "Incorrect number of PrimYVecRel nodes. Expected 1 got "~y_hinge_rot_nodes.length.to!string);
		
			auto z_hinge_rot_nodes = hinge_node.parseXPath("PrimZVecRel");
			enforce(z_hinge_rot_nodes.length == 1, "Incorrect number of PrimZVecRel nodes. Expected 1 got "~z_hinge_rot_nodes.length.to!string);

			/*initial_axis = Vec3(
				x_hinge_rot_nodes[0].getAttribute("Value").to!double,
				y_hinge_rot_nodes[0].getAttribute("Value").to!double,
				z_hinge_rot_nodes[0].getAttribute("Value").to!double
			);*/

			initial_axis = Vec3(0, 1, 0);
		
		} else if(type_name == "Wing") {
			frame_type = FrameType.wing;
			initial_axis = Vec3(0, 1, 0);
			writeln("wing position: ", position);
		} else if(type_name != "Propeller" && type_name != "Wing") {
			frame_type = FrameType.connection;
		} else {
			frame_type = FrameType.rotor;
			writeln("rotor position: ", position);
		}

		auto frame = new Frame(initial_axis, 0, position, null, name, frame_type);

		debug writeln(name, ": z rot = ", x_rel_rot_nodes[0].getAttribute("Value").to!double, " y rot = ", y_rel_rot_nodes[0].getAttribute("Value").to!double, " z rot = ", z_rel_rot_nodes[0].getAttribute("Value").to!double);

		if(frame_type == FrameType.rotor) {
			frame.rotate(Vec3(0, 0, 1), (z_rel_rot_nodes[0].getAttribute("Value").to!double + 180.0)*(PI/180.0));
			frame.rotate(Vec3(0, 1, 0), -(y_rel_rot_nodes[0].getAttribute("Value").to!double - 90.0)*(PI/180.0));
			frame.rotate(Vec3(1, 0, 0), x_rel_rot_nodes[0].getAttribute("Value").to!double*(PI/180.0));
		} else {
			frame.rotate(Vec3(0, 0, 1), z_rel_rot_nodes[0].getAttribute("Value").to!double*(PI/180.0));
			frame.rotate(Vec3(0, 1, 0), y_rel_rot_nodes[0].getAttribute("Value").to!double*(PI/180.0));
			frame.rotate(Vec3(1, 0, 0), x_rel_rot_nodes[0].getAttribute("Value").to!double*(PI/180.0));
		}

		//auto position_in_local_frame = -frame.local_matrix*Vec4(position[0], position[1], position[2], 1);

		//frame.translate(Vec3(position_in_local_frame[0], position_in_local_frame[1], position_in_local_frame[2]));

		geom_dict[geom_id] = VspFrameData(frame, parent_id, children_ids, planar_sym, sym_ancestor, geom);
	}

	auto root_components = geom_dict.byPair.filter!(a => a.value.parent_id == "NONE").assocArray;

	ac.root_frame = new Frame(Vec3(0, 0, 1), 0, Vec3(0, 0, 0), null, "aircraft", "aircraft");

	// Components without a parent hang off the aircraft's root frame.
	Frame* frame_of(string id) {
		return id in geom_dict ? geom_dict[id].frame : ac.root_frame;
	}

	void attach_children(string id) {
		foreach(child_id; geom_dict[id].child_ids) {
			auto child_frame = geom_dict[child_id].frame;
			child_frame.parent = geom_dict[id].frame;
			geom_dict[id].frame.children ~= child_frame;
			attach_children(child_id);
		}
	}

	foreach(comp_id, ref root_component; root_components) {
		root_component.frame.parent = ac.root_frame;
		ac.root_frame.children ~= root_component.frame;
		attach_children(comp_id);
	}
	ac.root_frame.update(Mat4.identity);

	// A mirror plane in global coordinates: its unit normal and its offset along it.
	Vec4 mirror_plane(string origin_id, PlanarSymetry symmetry) {
		immutable size_t axis = symmetry == PlanarSymetry.xy ? 2 : (symmetry == PlanarSymetry.xz ? 1 : 0);
		auto m = frame_of(origin_id).global_matrix;
		return Vec4(
			m[0, axis], m[1, axis], m[2, axis],
			m[0, axis]*m[0, 3] + m[1, axis]*m[1, 3] + m[2, axis]*m[2, 3]
		);
	}

	bool same_plane(Vec4 a, Vec4 b) {
		immutable double side = a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
		return abs(abs(side) - 1.0) < 1.0e-9 && abs(a[3] - sgn(side)*b[3]) < 1.0e-6;
	}

	bool on_plane(string id, Vec4 plane) {
		auto position = geom_dict[id].frame.global_position;
		return abs(plane[0]*position[0] + plane[1]*position[1] + plane[2]*position[2] - plane[3]) < 1.0e-6;
	}

	// OpenVSP numbers the origin of the mirror plane 0 for the global origin, 1 for
	// the component itself, 2 for its parent and so on.
	string symmetry_origin(string id) {
		string origin_id = geom_dict[id].symmetry_parent == 0 ? "NONE" : id;
		foreach(_; 1..geom_dict[id].symmetry_parent) {
			origin_id = origin_id in geom_dict ? geom_dict[origin_id].parent_id : "NONE";
		}
		return origin_id;
	}

	Frame*[string] mirrored_frames;

	// Builds the mirror image of a component's frame, along with those of the
	// components between it and origin_id, whose frame the mirror plane is fixed to.
	// Moving a mirrored parent then moves the mirrored child, like the originals.
	Frame* mirror_frame(string id, string origin_id, PlanarSymetry symmetry) {
		if(id == origin_id) {
			return frame_of(id);
		}

		auto key = id~"/"~origin_id~"/"~symmetry.to!string;
		if(key in mirrored_frames) {
			return mirrored_frames[key];
		}

		// Mirroring alone would leave the frame left handed. Also mirroring the
		// frame's own coordinates makes it right handed again. Rotors always use
		// their local xz plane for that, which keeps the thrust axis mirrored.
		PlanarSymetry local_mirror(string _id) {
			return _id != origin_id && geom_dict[_id].frame.frame_type == FrameType.rotor ? PlanarSymetry.xz : symmetry;
		}

		auto frame = geom_dict[id].frame;
		auto parent_id = geom_dict[id].parent_id in geom_dict ? geom_dict[id].parent_id : "NONE";
		auto parent = mirror_frame(parent_id, origin_id, symmetry);

		// The mirror image of a rotation turns by the same angle about this axis.
		auto axis = symmetry_mats[symmetry]*Vec4(-frame.axis[0], -frame.axis[1], -frame.axis[2], 0);

		auto mirrored = new Frame(Vec3(axis[0], axis[1], axis[2]), 0, Vec3(0), parent, frame.name~"_symmetry", FrameType.connection);
		mirrored.local_matrix = symmetry_mats[local_mirror(parent_id)]*frame.local_matrix*symmetry_mats[local_mirror(id)];
		parent.children ~= mirrored;
		mirrored.update(parent.global_matrix);
		mirrored_frames[key] = mirrored;
		return mirrored;
	}

	// The frame of a rotor's copy, or null if it has none. As in OpenVSP, only a
	// component's own symmetry setting copies it, not that of its parent.
	Frame* mirrored_rotor_frame(string id) {
		immutable symmetry = geom_dict[id].symmetry;
		if(symmetry == PlanarSymetry.none) {
			return null;
		}

		auto origin_id = symmetry_origin(id);
		if(origin_id == id) {
			writeln("Ignoring the symmetry of ", geom_dict[id].frame.name, ": it is mirrored onto itself");
			return null;
		}
		enforce(
			!(origin_id in geom_dict) || geom_dict[origin_id].frame.frame_type != FrameType.rotor,
			"OpenCOPTER does not support symmetry about a propeller. Component: "~geom_dict[id].frame.name
		);

		auto plane = mirror_plane(origin_id, symmetry);
		if(on_plane(id, plane)) {
			writeln("Ignoring the symmetry of ", geom_dict[id].frame.name, ": it is mirrored onto itself");
			return null;
		}

		// Components often name different ancestors for what is the same plane. Fix the
		// copy to the closest one, so that they all share the frames in between.
		auto closest_id = geom_dict[id].parent_id;
		while(closest_id in geom_dict && (geom_dict[closest_id].frame.frame_type == FrameType.rotor || !same_plane(mirror_plane(closest_id, symmetry), plane))) {
			closest_id = geom_dict[closest_id].parent_id;
		}
		if(!(closest_id in geom_dict)) {
			closest_id = "NONE";
			enforce(same_plane(mirror_plane(closest_id, symmetry), plane), "Could not find the symmetry plane. Component: "~geom_dict[id].frame.name);
		}
		return mirror_frame(id, closest_id, symmetry);
	}

	RotorGeometryT!AC* build_oc_rotor(VspFrameData* frame_data, Frame* fixed_frame) {
		// add blades
		auto num_blades = frame_data.xml_node.parseXPath("ParmContainer/Design/NumBlade")[0].getAttribute("Value").to!double.to!size_t;
		auto R = 0.5*frame_data.xml_node.parseXPath("ParmContainer/Design/Diameter")[0].getAttribute("Value").to!double;
		auto c_ave = frame_data.xml_node.parseXPath("ParmContainer/Design/Chord")[0].getAttribute("Value").to!double*R;
		auto solidity = frame_data.xml_node.parseXPath("ParmContainer/Design/Solidity")[0].getAttribute("Value").to!double;

		auto r_c = frame_data.xml_node.parseXPath("PropellerGeom/Chord/ParmContainer/Chord/r_0")[0].getAttribute("Value").to!double;
		auto r = generate_radius_points(elements, r_c);

		auto chord_curve_points = frame_data.xml_node.parseXPath("PropellerGeom/Chord/PCurve/NumPts")[0].getCData().to!double.to!size_t;
		auto chord_curve_type = frame_data.xml_node.parseXPath("PropellerGeom/Chord/ParmContainer/Chord/CrvType")[0].getAttribute("Value").to!double.to!int.to!CurveType;

		double[] chord_values = 
			iota(0, chord_curve_points).
			map!(a => frame_data.xml_node.parseXPath("PropellerGeom/Chord/ParmContainer/Chord/crd_"~a.to!string)[0].getAttribute("Value").to!double).
			array;

		double[] chord_points = 
			iota(0, chord_curve_points).
			map!(a => frame_data.xml_node.parseXPath("PropellerGeom/Chord/ParmContainer/Chord/r_"~a.to!string)[0].getAttribute("Value").to!double).
			array;

		double[] chord = interp_map[chord_curve_type](chord_points, chord_values, r);

		auto twist_curve_points = frame_data.xml_node.parseXPath("PropellerGeom/Twist/PCurve/NumPts")[0].getCData().to!double.to!size_t;
		auto twist_curve_type = frame_data.xml_node.parseXPath("PropellerGeom/Twist/ParmContainer/Twist/CrvType")[0].getAttribute("Value").to!double.to!int.to!CurveType;

		double[] twist_values = 
			iota(0, twist_curve_points).
			map!(a => frame_data.xml_node.parseXPath("PropellerGeom/Twist/ParmContainer/Twist/tw_"~a.to!string)[0].getAttribute("Value").to!double*(PI/180.0).to!double).
			array;

		double[] twist_points = 
			iota(0, twist_curve_points).
			map!(a => frame_data.xml_node.parseXPath("PropellerGeom/Twist/ParmContainer/Twist/r_"~a.to!string)[0].getAttribute("Value").to!double).
			array;

		double[] twist = interp_map[twist_curve_type](twist_points, twist_values, r);

		auto sweep_curve_points = frame_data.xml_node.parseXPath("PropellerGeom/Sweep/PCurve/NumPts")[0].getCData().to!double.to!size_t;
		auto sweep_curve_type = frame_data.xml_node.parseXPath("PropellerGeom/Sweep/ParmContainer/Sweep/CrvType")[0].getAttribute("Value").to!double.to!int.to!CurveType;

		double[] sweep_values = 
			iota(0, sweep_curve_points).
			map!(a => -frame_data.xml_node.parseXPath("PropellerGeom/Sweep/ParmContainer/Sweep/sw_"~a.to!string)[0].getAttribute("Value").to!double*(PI/180.0).to!double).
			array;

		double[] sweep_points = 
			iota(0, sweep_curve_points).
			map!(a => frame_data.xml_node.parseXPath("PropellerGeom/Sweep/ParmContainer/Sweep/r_"~a.to!string)[0].getAttribute("Value").to!double).
			array;

		double[] sweep = interp_map[sweep_curve_type](sweep_points, sweep_values, r);
		double[] xi_p = sweep.map!(s => tan(s)).array;
		debug writeln("r = ", r, ";");
		debug writeln("xi_p = ", xi_p, ";");
		debug writeln("sweep = ", sweep, ";");
		debug writeln("twist = ", twist, ";");
		debug writeln("chord = ", chord, ";");

		double[] r_edges = new double[elements + 1];

		r_edges[0] = r_c;

		foreach(r_idx; 0..elements) {
			immutable d = r[r_idx] - r_edges[r_idx];
			r_edges[r_idx + 1] = r[r_idx] + d;
		}

		double[] r_delta = iota(0, elements).map!(i => r_edges[i + 1] - r_edges[i]).array;

		double[] xi = new double[elements];

		xi[] = r_delta[]*xi_p[];
		foreach(x_idx, ref x; xi) {
			if(x_idx == 0) {
				x = 0;//xi_p[x_idx]*r_delta[x_idx];
			} else {
				x = xi_p[x_idx]*(r[x_idx] - r[x_idx - 1]) + xi[x_idx - 1];
			}
			// auto tmp = new double[x_idx];
			// tmp[] = r_delta[0..x_idx]*xi_p[0..x_idx];
			// x = sum(tmp);
		}

		debug writeln("xi = ", xi, ";");

		auto rotor = new RotorGeometryT!AC(
			num_blades,
			Vec3(0),
			R,
			solidity
		);

		auto rotor_name = fixed_frame.name;
		fixed_frame.name = fixed_frame.name~"_fixed";
		fixed_frame.frame_type = FrameType.connection;
		rotor.frame = new Frame(Vec3(1, 0, 0), 0, Vec3(0), fixed_frame, rotor_name, FrameType.rotor);

		writeln("rotor frame name: ", rotor.frame.name, "\tparent name: ", rotor.frame.parent.name, "\t global position: ",fixed_frame.global_position());

		fixed_frame.children ~= rotor.frame;

		foreach(b_idx; 0..num_blades) {
			double azimuth = (b_idx.to!double/num_blades.to!double)*2.0*PI;

			auto blade_frame = new Frame(Vec3(0, 0, 1), azimuth, Vec3(0), rotor.frame, rotor.frame.name~"_blade_"~b_idx.to!string, FrameType.blade);

			auto af_model = new ThinAirfoil(0.0);
			size_t[2] extent = [0, elements - 1];

			auto blade_airfoil = new BladeAirfoil([af_model], [extent]);

			rotor.blades[b_idx] = BladeGeometryT!AC(
				elements,
				azimuth,
				c_ave,
				blade_airfoil,
				0
			);

			rotor.blades[b_idx].frame = blade_frame;

			rotor.blades[b_idx].set_geometry_array!"r"(r);
			rotor.blades[b_idx].set_geometry_array!"twist"(twist);
			rotor.blades[b_idx].set_geometry_array!"chord"(chord);
			rotor.blades[b_idx].set_geometry_array!"sweep"(sweep);
			rotor.blades[b_idx].set_geometry_array!"xi"(xi);
			rotor.blades[b_idx].set_geometry_array!"xi_p"(xi_p);
			rotor.blades[b_idx].blade_length = R*(1.0 - r_c);
			compute_blade_vectors(rotor.blades[b_idx]);
			
			writeln("blade_geom.chunks.length: ", rotor.blades[b_idx].chunks.length);

			writeln("rotor.blades[b_idx].chunks.length: ", rotor.blades[b_idx].chunks.length);

			rotor.frame.children.length++;
			rotor.frame.children[$-1] = blade_frame;
		}

		return rotor;
	}

	WingGeometryT!AC* build_oc_wing(VspFrameData* frame_data) {
		// read full wing properties

		double camber = 0.0;
		//writeln("xml_node: ", frame_data.xml_node.parseXPath("WingGeom/ParmContainer/WingGeom/TotalSpan"));
		auto total_wing_span = frame_data.xml_node.parseXPath("ParmContainer/WingGeom/TotalSpan")[0].getAttribute("Value").to!double;
		auto total_projected_span = frame_data.xml_node.parseXPath("ParmContainer/WingGeom/TotalProjectedSpan")[0].getAttribute("Value").to!double;
		auto total_AR = frame_data.xml_node.parseXPath("ParmContainer/WingGeom/TotalAR")[0].getAttribute("Value").to!double;
		auto total_area = frame_data.xml_node.parseXPath("ParmContainer/WingGeom/TotalArea")[0].getAttribute("Value").to!double;

		writeln("total_wing_span = ", total_wing_span, "\t total_AR = ", total_AR, "\t total_area = ", total_area);

		// add wingparts

		auto x_sec_array = frame_data.xml_node.parseXPath("WingGeom/XSecSurf/XSec");
		size_t num_wing_parts = 2*(x_sec_array.length - 1);

		if(frame_data.symmetry != PlanarSymetry.none){
			num_wing_parts = 2*(x_sec_array.length - 1);
		}else{
			num_wing_parts = x_sec_array.length - 1;
		}
		writeln("\nnum_wing_parts = ", num_wing_parts);

		auto wing = new WingGeometryT!AC(
			num_wing_parts,
			Vec3(0.0,0.0,0.0),
			total_wing_span
		);

		wing.frame = frame_data.frame;
		auto wing_part_y_disct = generate_spanwise_control_points(span_elements);
		
		
		writeln("pass : if(frame_data.frame.frame_type == FrameType.wing), entering for loop");
		foreach(sec_idx, section; x_sec_array) {
			//right now reading only one section of the wing. later will be extedned to multisection wing
			if(sec_idx > 0 && sec_idx<2){
				writeln("reading all the values");


				writeln("span_elements: ", span_elements, "chord_nodes: ", chord_elements);
				
				// problem here!! its not passing this part
				auto avg_chord = section.parseXPath("ParmContainer/XSec/Avg_Chord")[0].getAttribute("Value").to!double;
				writeln("avg_chord: ", avg_chord);
				auto root_chord = section.parseXPath("ParmContainer/XSec/Root_Chord")[0].getAttribute("Value").to!double;
				writeln("root_chord: ", root_chord);
				auto tip_chord = section.parseXPath("ParmContainer/XSec/Tip_Chord")[0].getAttribute("Value").to!double;
				writeln("tip_chord: ", tip_chord);
				auto sweep = section.parseXPath("ParmContainer/XSec/Sweep")[0].getAttribute("Value").to!double;
				writeln("sweep: ", sweep);
				auto sweep_location = section.parseXPath("ParmContainer/XSec/Sweep_Location")[0].getAttribute("Value").to!double;
				writeln("sweep_location: ", sweep_location);
				auto wing_part_span = section.parseXPath("ParmContainer/XSec/Span")[0].getAttribute("Value").to!double;					
				writeln("wing_part_span: ", wing_part_span);
				//wing_part_y_disct = 2*wing_part_span*wing_part_y_disct; 

				auto LE_sweep = x_sec_array[sec_idx-1].parseXPath("ParmContainer/XSec/OutLESweep")[0].getAttribute("Value").to!double;
				auto TE_sweep = x_sec_array[sec_idx-1].parseXPath("ParmContainer/XSec/OutTESweep")[0].getAttribute("Value").to!double;

				writeln("LE_sweep: ", LE_sweep);
				writeln("TE_sweep: ", TE_sweep);

				camber = section.parseXPath("XSec/XSecCurve/ParmContainer/XSecCurve/Camber")[0].getAttribute("Value").to!double;
				writeln("camber: ", camber);

				Vec3 wing_root_origin = Vec3(0.0,0.0,0.0);

				auto lambda = tip_chord/root_chord;

				double[] chord_dist = wing_part_y_disct.map!(y => root_chord * (1 - (1- lambda)*2.0* y)).array;
				double[] sweep_dist = wing_part_y_disct.map!(y => sweep).array;
				double[] twist_dist = wing_part_y_disct.map!(y => 0.0).array;
				double[] y_dist = wing_part_y_disct.map!(y => 2*wing_part_span*y).array;

				writeln("chord = ", chord_dist);
				writeln("sweep = ", sweep_dist);
				writeln("twist = ", twist_dist);
				writeln("y_dist = ", y_dist);
				auto loc = Location.right;

				if(num_wing_parts == 1){
					wing.wing_parts[0] = WingPartGeometryT!AC(
						span_elements,
						chord_elements,
						wing_root_origin,
						avg_chord,
						root_chord,
						tip_chord,
						LE_sweep,
						TE_sweep,
						wing_part_span,
						loc
					);
				}else{
					loc = Location.left;

					wing.wing_parts[0] = WingPartGeometryT!AC(
						span_elements,
						chord_elements,
						wing_root_origin,
						avg_chord,
						root_chord,
						tip_chord,
						LE_sweep,
						TE_sweep,
						wing_part_span,
						loc
					);

					loc = Location.right;
					wing.wing_parts[1] = WingPartGeometryT!AC(
						span_elements,
						chord_elements,
						wing_root_origin,
						avg_chord,
						root_chord,
						tip_chord,
						LE_sweep,
						TE_sweep,
						wing_part_span,
						loc
					);
				}

				foreach(wp_idx; 0..num_wing_parts){
					wing.wing_parts[wp_idx].set_geometry_array!"y_span"(y_dist);
					wing.wing_parts[wp_idx].set_geometry_array!"chord"(chord_dist);
					wing.wing_parts[wp_idx].set_geometry_array!"sweep"(sweep_dist);
					wing.wing_parts[wp_idx].set_geometry_array!"twist"(twist_dist);
				}

				writeln("done reading the value of one wing");
			}
			writeln("Pass: Searched all wing parts");
			
		}
		
		writeln("Wing section lenght = ", wing.wing_parts.length);
		set_wing_ctrl_pt_geometry(wing, span_elements, chord_elements, camber);

		return wing;
	}

	RotorGeometryT!AC*[] rotors;
	WingGeometryT!AC*[] wings;

	void build_component(string id) {
		foreach(child_id; geom_dict[id].child_ids) {
			build_component(child_id);
		}

		auto component = id in geom_dict;
		if(component.frame.frame_type == FrameType.rotor) {
			// Find the copy first: building a rotor changes the type of its frame.
			auto mirrored = mirrored_rotor_frame(id);
			rotors ~= build_oc_rotor(component, component.frame);
			if(mirrored !is null) {
				rotors ~= build_oc_rotor(component, mirrored);
			}
		} else if(component.frame.frame_type == FrameType.wing) {
			if(component.symmetry != PlanarSymetry.none && !on_plane(id, mirror_plane(symmetry_origin(id), component.symmetry))) {
				writeln("Warning: the root of ", component.frame.name, " is not on its symmetry plane. OpenCOPTER joins both halves at the root, so the mirrored half is in the wrong place");
			}
			wings ~= build_oc_wing(component);
		}
	}

	foreach(comp_id, ref root_component; root_components) {
		build_component(comp_id);
	}

	ac.rotors = new RotorGeometryT!AC[rotors.length];
	ac.wings = new WingGeometryT!AC[wings.length];

	foreach(r_idx; 0..rotors.length) {
		ac.rotors[r_idx] = *rotors[r_idx];
	}

	foreach(w_idx; 0..wings.length) {
		ac.wings[w_idx] = *wings[w_idx];
	}

	ac.root_frame.update(Mat4.identity);

	ac.root_frame.print_frame();

	return ac;
}


void print_frame(F)(F frame, int depth = 0) {
	import std.stdio : writeln;
	import std.range : repeat;

	writeln("\t".repeat(depth).join, " ", frame.name, ": ", frame.local_matrix, "\t global matrix: ", frame.global_matrix);

	foreach(ref child; frame.children) {
		print_frame(child, depth + 1);
	}
}


unittest {
	// Mirror create_aircraft_from_vsp's defaults so the state we build below
	// matches the geometry it produced.
	immutable size_t elements = 48;
	immutable size_t span_elements = 32;
	immutable size_t chord_elements = 4;

	auto ac = create_aircraft_from_vsp!(ArrayContainer.none)("./oc_fly/example/test_evtol.vsp3", elements, span_elements, chord_elements);

	print_frame(ac.root_frame);

	import opencopter.vtk;
	import opencopter.aircraft.state;
	import opencopter.inflow;

	writeln("ac.rotors[0].blades[0].chunks.length: ", ac.rotors[0].blades[0].chunks.length);

	// This only exercises blade positioning and VTU output, so no inflow model is
	// ever evaluated. The base InflowT is enough to fill the slots.
	auto ac_state = AircraftState(
		ac.rotors.length,
		ac.rotors.map!(r => r.blades.length).array,
		elements,
		ac.wings.length,
		ac.wings.map!(w => w.wing_parts.length).array,
		span_elements,
		chord_elements,
		ac,
		ac.rotors.map!(_ => new Inflow).array,
		ac.wings.map!(_ => new Inflow).array,
		ac.rotors.map!(_ => 1.0).array
	);

	foreach(rotor_idx; 0..ac.rotors.length) {
	
	
		foreach(blade_idx, ref blade; ac.rotors[rotor_idx].blades) {

			auto local_blade_pos = Vector!(4, Chunk)(0);
			
			foreach(chunk_idx, ref state_chunk; ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks) {

				immutable Chunk adjusted_r = blade.chunks[chunk_idx].r[] - blade.r_c;
				local_blade_pos[0][] = adjusted_r[]*ac.rotors[rotor_idx].radius;
				local_blade_pos[1][] = blade.chunks[chunk_idx].xi[]*ac.rotors[rotor_idx].radius;
				local_blade_pos[2][] = 0;
				local_blade_pos[3][] = 1;

				auto global_blade_pos = blade.frame.global_matrix * local_blade_pos;

				state_chunk.x[] = global_blade_pos[0][];
				state_chunk.y[] = global_blade_pos[1][];
				state_chunk.z[] = global_blade_pos[2][];
			}
		}
	}

	foreach(r_idx, ref rotor; ac.rotors) {
		auto vtk_rotor = build_base_vtu_rotor(rotor);
		write_rotor_vtu("vsp_rotor_"~r_idx.to!string, 0, r_idx, vtk_rotor, ac_state.rotor_states[r_idx], rotor);
	}
}

unittest {
	// The VSP loader accepts element counts that are not whole chunks.
	create_aircraft_from_vsp!(ArrayContainer.none)("./oc_fly/example/prop_wing_geom_2.vsp3", 45);
}

unittest {
	// Rotors are mirrored about their symmetry plane, not about their parent, and
	// the wing they hang off keeps both halves and its place in the frame tree.
	import std.file : remove, tempDir, write;
	import std.path : buildPath;
	import std.process : thisProcessID;

	immutable evtol = "./oc_fly/example/test_evtol.vsp3";

	// The same aircraft, but with each symmetry origin given as what the ancestor one
	// generation down is attached to.
	auto attach_evtol = readText(evtol).replace(`<Sym_Ancestor_Origin_Flag Value="0.0`, `<Sym_Ancestor_Origin_Flag Value="1.0`);
	foreach(ancestor; 2..5) {
		attach_evtol = attach_evtol.replace(`<Sym_Ancestor Value="`~ancestor.to!string~`.0`, `<Sym_Ancestor Value="`~(ancestor - 1).to!string~`.0`);
	}
	immutable attach_file = buildPath(tempDir, "opencopter_attach_"~thisProcessID.to!string~".vsp3");
	write(attach_file, attach_evtol);
	scope(exit) remove(attach_file);

	foreach(filename; [evtol, attach_file]) {
		auto ac = create_aircraft_from_vsp!(ArrayContainer.none)(filename);
		assert(ac.rotors.length == 4);

		void check_mirrored() {
			foreach(i; [0, 2]) {
				auto a = ac.rotors[i].frame;
				auto b = ac.rotors[i + 1].frame;
				assert(b.name == a.name~"_symmetry");
				// Position and thrust axis are mirrored in y, and the frames are right handed.
				foreach(col; [3, 2]) {
					foreach(row; 0..3) {
						immutable double side = row == 1 ? -1 : 1;
						assert(abs(b.global_matrix[row, col] - side*a.global_matrix[row, col]) < 1.0e-12);
					}
				}
				auto m = b.global_matrix;
				immutable double det =
					m[0, 0]*(m[1, 1]*m[2, 2] - m[1, 2]*m[2, 1])
					- m[0, 1]*(m[1, 0]*m[2, 2] - m[1, 2]*m[2, 0])
					+ m[0, 2]*(m[1, 0]*m[2, 1] - m[1, 1]*m[2, 0]);
				assert(abs(det - 1.0) < 1.0e-12);
			}
		}
		check_mirrored();
		assert(abs(ac.rotors[0].frame.global_position[1] - 1.603) < 1.0e-9);

		// The copies stay mirrored when hinges, or the wing, are moved the same way.
		Frame* find(Frame* frame, string name) {
			if(frame.name == name) {
				return frame;
			}
			foreach(child; frame.children) {
				if(auto found = find(child, name)) {
					return found;
				}
			}
			return null;
		}
		foreach(name; ["HingeGeom", "HingeGeom_symmetry", "WingGeom"]) {
			auto frame = find(ac.root_frame, name);
			assert(frame !is null);
			frame.set_rotation(frame.axis, -PI/3.0);
		}
		ac.root_frame.update(Mat4.identity);
		check_mirrored();

		assert(ac.wings.length == 1);
		assert(ac.wings[0].wing_parts.length == 2);
		assert(ac.wings[0].frame == find(ac.root_frame, "WingGeom"));
		assert(abs(ac.wings[0].frame.global_position[0] - 1.516) < 1.0e-3);
	}
}

unittest {
	// Rotors without a parent and with OpenVSP's default symmetry origin are mirrored
	// about the global plane.
	import std.file : remove, tempDir, write;
	import std.path : buildPath;
	import std.process : thisProcessID;

	auto vsp = readText("./oc_fly/example/Tandem_system_2_rotor_only.vsp3")
		.replace(`<Sym_Ancestor Value="2.0`, `<Sym_Ancestor Value="1.0`)
		.replace(`<Sym_Ancestor_Origin_Flag Value="0.0`, `<Sym_Ancestor_Origin_Flag Value="1.0`)
		.replace(`<Sym_Planar_Flag Value="0.0`, `<Sym_Planar_Flag Value="2.0`);
	immutable filename = buildPath(tempDir, "opencopter_root_"~thisProcessID.to!string~".vsp3");
	write(filename, vsp);
	scope(exit) remove(filename);

	auto ac = create_aircraft_from_vsp!(ArrayContainer.none)(filename);
	assert(ac.rotors.length == 4);
	foreach(i; [0, 2]) {
		auto original = ac.rotors[i].frame.global_position;
		auto copy = ac.rotors[i + 1].frame.global_position;
		assert(ac.rotors[i + 1].frame.name == ac.rotors[i].frame.name~"_symmetry");
		assert(abs(original[1] - 2.0) < 1.0e-12);
		assert(abs(copy[0] - original[0]) < 1.0e-12);
		assert(abs(copy[1] + original[1]) < 1.0e-12);
		assert(abs(copy[2] - original[2]) < 1.0e-12);
	}
}
