module opencopter.aircraft.geometry;

import opencopter.aircraft;
import opencopter.config;
import opencopter.math;
import opencopter.memory;
import opencopter.airfoilmodels;

import numd.linearalgebra.matrix;

import std.conv : to;
import std.exception : enforce;
import std.math;
import std.range;
import std.traits;
import std.typecons;
import std.stdio;


double[] generate_radius_points(size_t n_sections, double root_cutout = 0.0) {
	import std.algorithm : map;
	import std.array : array;
	import std.math : cos, PI;
	import std.range : iota, retro;

	immutable num_points = n_sections%chunk_size == 0 ? n_sections : n_sections + (chunk_size - n_sections%chunk_size);
    return iota(1.0, num_points + 1.0).map!((n) {
    	immutable psi = n*PI/(num_points.to!double + 1.0);
    	auto r = (1.0 - root_cutout)*0.5*(cos(psi) + 1.0).to!double + root_cutout;
    	return r;
    }).retro.array;
}

// double[] generate_radius_points_half_cos(size_t n_sections, double root_cutout = 0.0) {
// 	import std.algorithm : map;
// 	import std.array : array;
// 	import std.math : cos, PI;
// 	import std.range : iota, retro;

// 	immutable num_points = n_sections%chunk_size == 0 ? n_sections : n_sections + (chunk_size - n_sections%chunk_size);
//     //return iota(1.0, num_points + 1.0).map!((n) {
// 	return iota(0, 0.5*PI, 0.5*PI/num_points.to!double).map!((psi) {
//     	//immutable psi = n*PI/(num_points.to!double + 1.0);
//     	auto r = (1.0 - root_cutout)*(cos(psi) + 1.0).to!double + root_cutout;
//     	return r;
//     }).retro.array;
// }

double[] generate_spanwise_control_points(size_t span_n_sections) {
	import std.algorithm : map;
	import std.array : array;
	import std.math : cos, PI;
	import std.range : iota, retro;
	// Spanwise Votex nodes
	immutable num_points = span_n_sections%chunk_size == 0 ? span_n_sections : span_n_sections + (chunk_size - span_n_sections%chunk_size);
	return iota(0.0,num_points).map!((j){
		immutable phi = j*PI/(num_points.to!double);
		auto span_ctrl_pt = 0.25*(1-cos(phi)).to!double;
		return span_ctrl_pt;
	}).array;
}

/// y sign of wing part wp_idx. A lone part lies on the side its location
/// names (0 if it names neither); with several parts the even ones are on the
/// left (negative y) and the odd ones on the right.
double wing_part_side(WG)(auto ref WG wing_geometry, size_t wp_idx) {
	if(wing_geometry.wing_parts.length != 1) {
		return wp_idx%2 == 0 ? -1.0 : 1.0;
	}
	immutable loc = wing_geometry.wing_parts[0].loc;
	return loc == Location.left ? -1.0 : (loc == Location.right ? 1.0 : 0.0);
}

void set_wing_ctrl_pt_geometry(WG)(auto ref WG wing_geometry, size_t _spanwise_nodes, size_t _chordwise_nodes, double _camber){
    
    import std.math : cos,tan, PI;
	size_t acutal_span_nodes = _spanwise_nodes%chunk_size == 0 ? _spanwise_nodes : _spanwise_nodes + (chunk_size - _spanwise_nodes%chunk_size);
	size_t _spanwise_chunks = acutal_span_nodes/chunk_size;
    auto span_ctrl_pt = generate_spanwise_control_points(acutal_span_nodes);
	auto chord_ctrl_pt = generate_chordwise_control_points(_chordwise_nodes);
    //auto span_ctrl_pt_left = generate_spanwise_control_points(_spanwise_chunks*chunk_size);
    //span_vr_nodes_left = span_vr_nodes_left.retro;
    //auto chord_vr_nodes = generate_chordwise_votex_nodes(_chordwise_nodes);

	foreach(wp_idx, wing_part; wing_geometry.wing_parts){
		immutable side = wing_part_side(wing_geometry, wp_idx);
		if(side == 0) {
			continue;
		}

		// Each part uses its own half span. Positive LE sweep is aft on both
		// sides.
		immutable double span = 2*wing_part.wing_span;
		immutable tan_le_sweep = tan(wing_part.le_sweep_angle*PI/180);

		foreach(crd_idx;0.._chordwise_nodes){
			foreach(sp_idx; 0.._spanwise_chunks){
				immutable Chunk abs_y = span_ctrl_pt[sp_idx*chunk_size..sp_idx*chunk_size + chunk_size]*span;
				wing_part.ctrl_chunks[crd_idx*_spanwise_chunks + sp_idx].ctrl_pt_y[] = side*abs_y[];
				wing_part.ctrl_chunks[crd_idx*_spanwise_chunks + sp_idx].ctrl_pt_x[] = chord_ctrl_pt[crd_idx]*wing_part.chunks[sp_idx].chord[] + abs_y[]*tan_le_sweep;
				wing_part.ctrl_chunks[crd_idx*_spanwise_chunks + sp_idx].camber[] = _camber;
				wing_part.ctrl_chunks[crd_idx*_spanwise_chunks + sp_idx].ctrl_pt_z[] = 0.0;
			}
		}
	}
}

double[] generate_chordwise_control_points(size_t chord_n_sections) {
	import std.algorithm : map;
	import std.array : array;
	import std.math : cos, PI;
	import std.range : iota;
	// Chordwise control points of Lan's quasi vortex lattice at
	// x/c = (1 - cos(theta_i))/2, theta_i = i*PI/N for i = 1 .. N, the
	// stations VortexLatticeT's influence matrix is built for. The last one
	// is on the trailing edge. Chordwise control points are not stored in
	// chunks, so N is not rounded up to a multiple of chunk_size.
	return iota(1, chord_n_sections + 1).map!((i){
		immutable theta = i*PI/(chord_n_sections.to!double);
		auto chord_ctrl_pt = 0.5*(1 - cos(theta)).to!double;
		return chord_ctrl_pt;
	}).array;
}

Mat3 extract_rotation_matrix(ref Mat4 mat) {
	Mat3 rot_mat;

	rot_mat[0, 0] = mat[0, 0];
	rot_mat[0, 1] = mat[0, 1];
	rot_mat[0, 2] = mat[0, 2];

	rot_mat[1, 0] = mat[1, 0];
	rot_mat[1, 1] = mat[1, 1];
	rot_mat[1, 2] = mat[1, 2];

	rot_mat[2, 0] = mat[2, 0];
	rot_mat[2, 1] = mat[2, 1];
	rot_mat[2, 2] = mat[2, 2];

	return rot_mat;
}

void set_rotation_matrix(ref Mat4 mat4, ref Mat3 rot_mat) {
	mat4[0, 0] = rot_mat[0, 0];
	mat4[0, 1] = rot_mat[0, 1];
	mat4[0, 2] = rot_mat[0, 2];

	mat4[1, 0] = rot_mat[1, 0];
	mat4[1, 1] = rot_mat[1, 1];
	mat4[1, 2] = rot_mat[1, 2];

	mat4[2, 0] = rot_mat[2, 0];
	mat4[2, 1] = rot_mat[2, 1];
	mat4[2, 2] = rot_mat[2, 2];
}

Mat3 build_rotation_matrix(Vec3 axis, double angle) {
	Mat3 temp_mat;
	double cs = cos(angle);
	double sn = sin(angle);

	double x = axis[0];
	double y = axis[1];
	double z = axis[2];

	double mag = sqrt((x*x)+(y*y)+(z*z));
	x = x/mag;
	y = y/mag;
	z = z/mag;
	
	double xx = x*x;
	double xy = x*y;
	double xz = x*z;
	double yy = y*y;
	double yz = y*z;
	double zz = z*z;
	double one_cs = 1 - cs;
	
	alias M = temp_mat;
	M[0, 0] = cs + xx*one_cs; M[0, 1] = xy*one_cs-z*sn; M[0, 2]  = xz*one_cs+y*sn;
	M[1, 0] = xy*one_cs+z*sn; M[1, 1] = cs+yy*one_cs;   M[1, 2]  = yz*one_cs-x*sn;		 
	M[2, 0] = xz*one_cs-y*sn; M[2, 1] = yz*one_cs+x*sn; M[2, 2]  = cs+zz*one_cs;	 

	return temp_mat;
}

void print_frame(F)(F frame, int depth = 0) {
	import std.stdio : writeln;
	import std.range : repeat;

	writeln("\t".repeat(depth).join, " ", frame.name, ": ", frame.global_matrix);//, "\t", frame.local_matrix);

	foreach(ref child; frame.children) {
		print_frame(child, depth + 1);
	}
}

enum FrameType : int {
	aircraft,
	connection,
	rotor,
	blade,
	wing
}

struct Frame {

	Mat4 local_matrix;
	Mat4 global_matrix;
	Mat4 inverse_global_matrix;
	string name;
	FrameType frame_type;

	Frame* parent;
	Frame*[] children;

	Vec3 axis;
	double angle;

	this(Vec3 _axis, double _angle, Vec3 translation, Frame* _parent, string _name, string _frame_type) {
		parent = _parent;
		name = _name;
		axis = _axis;
		angle = _angle;

		frame_type = _frame_type.to!FrameType;
		
		local_matrix = Mat4.identity();
		global_matrix = Mat4.identity();
		inverse_global_matrix = Mat4.identity();

		translate(translation);
		rotate(axis, angle);
	}

	this(Frame* _frame, string _name) {
		this.local_matrix = _frame.local_matrix;
		this.global_matrix = _frame.global_matrix;
		this.name = _name;
		this.frame_type = _frame.frame_type;
		this.parent = _frame.parent;
		this.children = _frame.children.dup;
		this.axis = _frame.axis;
		this.angle = _frame.angle;
	}

	this(Vec3 _axis, double _angle, Vec3 translation, Frame* _parent, string _name, FrameType _frame_type) {
		parent = _parent;
		name = _name;
		axis = _axis;
		angle = _angle;

		frame_type = _frame_type;
		
		local_matrix = Mat4.identity();
		global_matrix = Mat4.identity();
		inverse_global_matrix = Mat4.identity();

		translate(translation);
		rotate(axis, angle);
	}

	Vec3 global_position() {
		nop;
		// The translation of the global matrix is this frame's origin in global
		// coordinates (the inverse holds the global origin in local coordinates).
		auto pos = Vec3(global_matrix[0, 3], global_matrix[1, 3], global_matrix[2, 3]);
		return pos;
	}

	Vec3 local_position() {
		nop;
		auto pos = Vec3(local_matrix[0, 3], local_matrix[1, 3], local_matrix[2, 3]);
		return pos;
	}

	void local_position(ref Vec3 pos) {
		nop;
		local_matrix[0, 3] = pos[0];
		local_matrix[1, 3] = pos[1];
		local_matrix[2, 3] = pos[2];
	}

	void local_position(double x, double y, double z) {
		nop;
		local_matrix[0, 3] = x;
		local_matrix[1, 3] = y;
		local_matrix[2, 3] = z;
	}

	string get_frame_type() {
		nop;
		return frame_type.to!string;
	}

	void set_frame_type(string _frame_type) {
		nop;
		frame_type = _frame_type.to!FrameType;
	}

	void rotate(Vec3 axis, double angle) {
		Mat3 temp_mat = local_matrix.extract_rotation_matrix() * build_rotation_matrix(axis, angle);
		local_matrix.set_rotation_matrix(temp_mat);
	}

	void set_rotation(Vec3 _axis, double _angle) {

		axis = _axis;
		angle = _angle;

		Mat3 temp_mat = build_rotation_matrix(axis, angle);
		local_matrix.set_rotation_matrix(temp_mat);
	}

	Vec3 local_rotation_axis() {
		nop;
		return axis;
	}

	double local_rotation_angle() {
		nop;
		return angle;
	}

	Mat4 get_local_mat(){
		nop;
		return local_matrix;
	}

	Mat4 get_global_mat(){
		nop;
		return global_matrix;
	}

	Vec4 get_origin_in_frame_coordinate(Vec4 origin){
		auto local_origin = -local_matrix*origin;
		return local_origin;
	}

	void translate(Vec3 translation) {
		nop;
		local_matrix[0, 3] += translation[0];
		local_matrix[1, 3] += translation[1];
		local_matrix[2, 3] += translation[2];
	}

	void update(ref Mat4 parent_global_mat) {
		global_matrix = parent_global_mat * local_matrix;
		auto rotation_matrix = extract_rotation_matrix(global_matrix);
		auto inverse_rotation_matrix = rotation_matrix.transpose;
		set_rotation_matrix(inverse_global_matrix, inverse_rotation_matrix);
		auto d_vec = Vec3(global_matrix[0, 3], global_matrix[1, 3], global_matrix[2, 3]);
		auto invese_d_vec = -inverse_rotation_matrix*d_vec;
		//writeln("inverse d vec: ", "\tx = ", invese_d_vec[0], "\ty = ", invese_d_vec[1], "\tz = ", invese_d_vec[2]);
		inverse_global_matrix[0, 3] = invese_d_vec[0];
		inverse_global_matrix[1, 3] = invese_d_vec[1];
		inverse_global_matrix[2, 3] = invese_d_vec[2];
		inverse_global_matrix[3, 3] = 1.0;
		
		foreach(ref child; children){
			child.update(global_matrix);
		}
	}

	void update(Mat4 parent_global_mat) {
		update(parent_global_mat);
	}

	void update(Mat4* parent_global_mat) {
		update(*parent_global_mat);
	}
	
	auto global_to_local(Vec3 global_pos) {
		nop;
		auto res = inverse_global_matrix*Vec4(global_pos[0], global_pos[1], global_pos[2], 1.0);
		return Vec3(res[0], res[1], res[2]);
	}
}

/++
 +	The pair of transforms between a blade's aerodynamic reference frame and
 +	global coordinates.
 +/
struct AerodynamicFrame {
	/// Aerodynamic frame to global coordinates (rotation only, or the blade frame's own matrix).
	Mat4 to_global;
	/// Global coordinates to the aerodynamic frame.
	Mat4 to_local;
}

/++
 +	The frame in which a blade section's inflow angle is measured and its
 +	lift and drag are resolved: the blade frame with any rotation about the
 +	blade's own span axis (feathering) taken out.
 +
 +	Section pitch reaches the aerodynamics only through theta (the blade
 +	pitch input plus the built-in and any elastic twist), and theta is
 +	measured from the hub plane. The inflow angle must be measured from the
 +	same reference, and the lift and drag resolved from it (dC_T normal to
 +	the span in the plane of span and shaft, dC_Db in the hub plane) are
 +	components along that frame's axes. A frame chain may still rotate the
 +	blade about its span, for instance to place it for the wake or the
 +	acoustics, but that rotation must not tilt the forces a second time.
 +
 +	Axes: x along the blade frame's span axis, which keeps coning, flapping
 +	and lag (the sweep of the sections is not in it; see SweptAxes); z normal to the span in the plane of the span and the
 +	rotor shaft; y = z cross x, which lies in the hub plane. Signs follow
 +	the blade frame's axes, so a mirrored (left-handed) blade frame gives a
 +	mirrored aerodynamic frame.
 +
 +	When the blade frame has no feathering, which is the case for frame
 +	chains of azimuth, coning, flap and lag rotations, the blade frame's
 +	own matrices are returned unchanged, so those configurations are
 +	unaffected.
 +
 +	Params:
 +		blade_to_global = The blade frame's global matrix.
 +		blade_to_local = The blade frame's inverse global matrix.
 +		rotor_to_global = The rotor frame's global matrix; its z axis is the shaft.
 +/
AerodynamicFrame aerodynamic_frame(Mat4 blade_to_global, Mat4 blade_to_local, Mat4 rotor_to_global) {
	import std.math : abs, sqrt;

	double[3] column(ref Mat4 m, size_t c) {
		return [m[0, c], m[1, c], m[2, c]];
	}
	double dot3(double[3] a, double[3] b) {
		return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
	}
	double[3] cross3(double[3] a, double[3] b) {
		return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]];
	}
	double[3] unit(double[3] a) {
		immutable n = sqrt(dot3(a, a));
		return [a[0]/n, a[1]/n, a[2]/n];
	}

	immutable double[3] span = unit(column(blade_to_global, 0));
	immutable double[3] blade_y = column(blade_to_global, 1);
	immutable double[3] blade_z = column(blade_to_global, 2);
	immutable double[3] shaft = unit(column(rotor_to_global, 2));

	// Without feathering the blade's chordwise axis stays in the hub plane.
	enum double feathering_tolerance = 1.0e-12;
	immutable double blade_y_norm = sqrt(dot3(blade_y, blade_y));
	immutable double shaft_along_span = dot3(shaft, span);
	double[3] normal = [
		shaft[0] - shaft_along_span*span[0],
		shaft[1] - shaft_along_span*span[1],
		shaft[2] - shaft_along_span*span[2]
	];
	immutable double normal_norm = sqrt(dot3(normal, normal));
	if(abs(dot3(blade_y, shaft)) <= feathering_tolerance*blade_y_norm || normal_norm <= feathering_tolerance) {
		// No feathering to remove, or a span along the shaft, where the hub
		// plane does not define one.
		return AerodynamicFrame(blade_to_global, blade_to_local);
	}

	normal = [normal[0]/normal_norm, normal[1]/normal_norm, normal[2]/normal_norm];
	if(dot3(normal, blade_z) < 0) {
		normal = [-normal[0], -normal[1], -normal[2]];
	}
	double[3] chordwise = cross3(normal, span);
	if(dot3(chordwise, blade_y) < 0) {
		chordwise = [-chordwise[0], -chordwise[1], -chordwise[2]];
	}

	AerodynamicFrame frame;
	frame.to_global = Mat4.identity;
	frame.to_local = Mat4.identity;
	foreach(row; 0..3) {
		frame.to_global[row, 0] = span[row];
		frame.to_global[row, 1] = chordwise[row];
		frame.to_global[row, 2] = normal[row];
		// The axes are orthonormal, so the inverse is the transpose.
		frame.to_local[0, row] = span[row];
		frame.to_local[1, row] = chordwise[row];
		frame.to_local[2, row] = normal[row];
	}
	return frame;
}

unittest {
	import std.math : cos, sin, PI, isClose;

	// A blade frame at 30 degrees azimuth, coned 3 degrees, then feathered
	// 5 degrees about its span, under a shaft tilted 4 degrees.
	auto rotor = Frame(Vec3(0, 1, 0), 4.0*PI/180.0, Vec3(0), null, "rotor", FrameType.rotor);
	auto azimuth = Frame(Vec3(0, 0, 1), 30.0*PI/180.0, Vec3(0), &rotor, "azimuth", FrameType.connection);
	auto coning = Frame(Vec3(0, -1, 0), 3.0*PI/180.0, Vec3(0.1, 0, 0), &azimuth, "coning", FrameType.connection);
	auto feathered = Frame(Vec3(1, 0, 0), 5.0*PI/180.0, Vec3(0), &coning, "feathering", FrameType.blade);
	rotor.update(Mat4.identity);
	azimuth.update(rotor.global_matrix);
	coning.update(azimuth.global_matrix);
	feathered.update(coning.global_matrix);

	// Removing the feathering recovers the coned frame's axes.
	auto aero = aerodynamic_frame(feathered.global_matrix, feathered.inverse_global_matrix, rotor.global_matrix);
	foreach(row; 0..3) foreach(col; 0..3) {
		assert(isClose(aero.to_global[row, col], coning.global_matrix[row, col], 0.0, 1e-12));
	}
	// The inverse is the transpose and drops the translation.
	foreach(row; 0..4) foreach(col; 0..4) {
		double sum = 0;
		foreach(k; 0..4) sum += aero.to_local[row, k]*aero.to_global[k, col];
		assert(isClose(sum, row == col ? 1.0 : 0.0, 0.0, 1e-12));
	}

	// An unfeathered blade frame is passed through unchanged.
	auto plain = aerodynamic_frame(coning.global_matrix, coning.inverse_global_matrix, rotor.global_matrix);
	assert(plain.to_global == coning.global_matrix);
	assert(plain.to_local == coning.inverse_global_matrix);
}


template is_aircraft(A) {
	enum bool is_aircraft = {
		static if(isPointer!(A)) {
			return isInstanceOf!(AircraftT, PointerTarget!A);
		} else {
			return isInstanceOf!(AircraftT, A);
		}
	}();
}

extern(C++) alias Aircraft = AircraftT!(ArrayContainer.none);

extern(C++) struct AircraftT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, RotorGeometryT!AC, "rotors");
	mixin ArrayDeclMixin!(AC, WingGeometryT!AC, "wings");

	Frame* root_frame;

	this(size_t num_rotors , size_t num_wings) {		
		mixin(array_ctor_mixin!(AC, "RotorGeometryT!AC", "rotors", "num_rotors"));

		root_frame = new Frame(Vec3(0, 0, 1), 0.0, Vec3(0, 0, 0), null, "aircraft", "connection");
		mixin(array_ctor_mixin!(AC, "WingGeometryT!AC", "wings", "num_wings"));
	}

	ref typeof(this) opAssign(typeof(this) ac) {
		import std.stdio : writeln;
		debug writeln("Aircraft opAssign");
		this.rotors = ac.rotors;
		this.root_frame = ac.root_frame;
		this.wings = ac.wings;
		return this;
	}

	ref typeof(this) opAssign(ref typeof(this) ac) {
		this.rotors = ac.rotors;
		this.root_frame = ac.root_frame;
		this.wings = ac.wings;
		return this;
	}

	ref typeof(this) opAssign(typeof(this)* ac) {
		this.rotors = ac.rotors;
		this.root_frame = ac.root_frame;
		this.wings = ac.wings;
		return this;
	}

}

template is_rotor_geometry(A) {
	enum bool is_rotor_geometry = {
		static if(isPointer!(A)) {
			return isInstanceOf!(RotorGeometryT, PointerTarget!A);
		} else {
			return isInstanceOf!(RotorGeometryT, A);
		}
	}();
}

alias RotorGeometry = RotorGeometryT!(ArrayContainer.none);

extern (C++) struct RotorGeometryT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, BladeGeometryT!(AC), "blades");

	Vec3 origin;
	double radius;
	double solidity;

	Frame* frame;

	this(size_t num_blades, Vec3 origin, double radius, double solidity) {
		mixin(array_ctor_mixin!(AC, "BladeGeometryT!(AC)", "blades", "num_blades"));
		this.origin = origin;
		this.radius = radius;
		this.solidity = solidity;
	}

	ref typeof(this) opAssign(typeof(this) rotor) {
		this.blades = rotor.blades;
		this.origin = rotor.origin;
		this.radius = rotor.radius;
		this.solidity = rotor.solidity;
		this.frame = rotor.frame;
		return this;
	}

	ref typeof(this) opAssign(ref typeof(this) rotor) {
		this.blades = rotor.blades;
		this.origin = rotor.origin;
		this.radius = rotor.radius;
		this.solidity = rotor.solidity;
		this.frame = rotor.frame;
		return this;
	}

	ref typeof(this) opAssign(typeof(this)* rotor) {
		this.blades = rotor.blades;
		this.origin = rotor.origin;
		this.radius = rotor.radius;
		this.solidity = rotor.solidity;
		this.frame = rotor.frame;
		return this;
	}

}

template is_blade_geometry_chunk(A) {
	enum bool is_blade_geometry_chunk = {
		static if(isPointer!(A)) {
			return is(PointerTarget!A == BladeGeometryChunk);
		} else {
			return is(A == BladeGeometryChunk);
		}
	}();
}

/++
 +	How a blade's bound circulation is found from its section angles of attack.
 +	Value 0 was the original (legacy) model, removed after the tag
 +	last-legacy-circulation; it is not reused.
 +/
enum BoundCirculationModel : int {
	/++
	 +	Weissinger-L for the near wake only: trailers truncated after
	 +	NearWakeSettings.angle of rotation, where the free-wake trailers of the
	 +	blade take over. The circulation is solved with the local onset speed and
	 +	the airfoil table inside the solve, so the section lift equals the
	 +	Kutta-Joukowski lift of the circulation shed into the wake.
	 +/
	near_wake = 1
}

/++
 +	A blade's non-lifting root end, from the attachment to the first section:
 +	a bluff body (a spar, cuff or shank) with drag only, no circulation or
 +	wake. Off while its drag coefficient is zero.
 +/
extern (C++) struct RootDrag {
	/// Inner end of the root end, over the rotor radius; it reaches out to the first section.
	double r_start = 0.0;
	/// Drag coefficient on the chord, on the velocity normal to the span.
	double c_d = 0.0;
	/// Reference chord over the rotor radius; zero for the first section's chord.
	double chord = 0.0;

	bool active() const { return c_d > 0.0; }

	/// True when every field is finite and non-negative.
	bool valid() const {
		return isFinite(r_start) && r_start >= 0.0 && isFinite(c_d) && c_d >= 0.0 && isFinite(chord) && chord >= 0.0;
	}
}

/++
 +	Settings of the bound-circulation and trailed-wake model of a blade.
 +/
extern (C++) struct NearWakeSettings {
	/// The bound-circulation model.
	BoundCirculationModel model = BoundCirculationModel.near_wake;
	/++
	 +	Age, as rotor rotation in radians, at which the near-wake trailers of
	 +	the Weissinger-L model end and the blade's own vortex-wake trailers
	 +	begin to act on it; must be finite. The vortex wake is released in
	 +	whole chunks of time steps, so the angle actually used is rounded to a
	 +	multiple of chunk_size steps.
	 +/
	double angle = 40.0*PI/180.0;
	/++
	 +	Trailed vortices released by each blade: the tip vortex plus
	 +	num_trailers - 1 trailers representing the inboard vortex sheet. 0 picks
	 +	the default, 2: the tip and root vortex, so the trailed circulation sums
	 +	to zero.
	 +/
	size_t num_trailers = 0;
	/// Initial core radius of the inboard trailers, in average chords.
	double inboard_core_radius = 1.5;
	/// Convergence tolerance of the section lift coefficient in the near_wake solve.
	double tolerance = 1.0e-8;
	/// Iteration limit of the near_wake solve.
	size_t max_iterations = 50;
	/++
	 +	Core radius of the shed vortices, in average chords; 0 is the
	 +	default, 0.25. The shed wake carries the lag and loss of lift in
	 +	unsteady flow, and a core much larger than the first filament's
	 +	distance from the blade removes them: at 0.87 R of HART-II and 1 deg
	 +	steps, 0.25 is within 0.04 of Theodorsen's |C(k)| to 40/rev, while
	 +	1.5 leaves 0.84-1.03 of the quasi-steady lift above 5/rev.
	 +/
	double shed_core_radius = 0;
	/++
	 +	Where the tip is loaded the other way from the circulation peak, trail a
	 +	pair of vortices of opposite sign: one with the whole drop from the peak
	 +	to the reversed extreme, and one at the tip with the extreme's
	 +	circulation. Off (the default), one vortex carries the peak's. Only
	 +	with a single tip vortex: an outboard sheet always has a filament
	 +	for the reversed tip (see sheet_filaments).
	 +/
	bool reversed_tip_vortex = false;
	/++
	 +	Filaments that carry the vortex sheet outboard of the circulation peak
	 +	while it rolls up (see sheetrollup.d): groups of equal circulation,
	 +	and one more for a reversed tip's, whatever reversed_tip_vortex is. 0 is
	 +	the default, 4; 1 is a single tip vortex, rolled up from the start.
	 +/
	size_t sheet_filaments = 0;
	/++
	 +	Points across the chord at which a section takes the trailed vortices'
	 +	velocity, up to 8. The lift follows the mean weighted as thin-airfoil
	 +	theory has it, and the rate of change of the rest gives the
	 +	noncirculatory lift of the gust. 0 is the default, 4; 1 is the
	 +	velocity at the quarter chord alone.
	 +/
	size_t chord_samples = 0;
	/++
	 +	Distance, in average chords, past which this blade's trailed vortices
	 +	act on the blades, wings and fuselage with the filaments of the sheet
	 +	lumped at their centre and one velocity for the whole chord. It saves
	 +	time only. 0 is the default, 6; infinity never lumps them.
	 +/
	double far_wake_distance = 0;

	/// The number of filaments of the outboard sheet after applying the default.
	size_t sheet() const {
		return sheet_filaments > 0 ? sheet_filaments : 4;
	}

	/// The number of chordwise points after applying the default.
	size_t samples() const {
		return chord_samples > 0 ? chord_samples : 4;
	}

	/// The far-wake distance in average chords after applying the default.
	double far_distance() const {
		return far_wake_distance > 0 ? far_wake_distance : 6.0;
	}

	/// The shed vortices' core radius in average chords, after applying the default.
	double shed_core() const {
		return shed_core_radius > 0 ? shed_core_radius : 0.25;
	}

	/// The number of trailers per blade after applying the default.
	size_t trailers() const {
		return num_trailers > 0 ? num_trailers : 2;
	}

	/// True when the settings are usable: a known model, a finite
	/// non-negative angle, and positive core radius, tolerance and iteration limit.
	bool valid() const {
		return model == BoundCirculationModel.near_wake
			&& isFinite(angle) && angle >= 0.0 && inboard_core_radius > 0.0 && tolerance > 0.0 && max_iterations > 0
			&& isFinite(shed_core_radius) && shed_core_radius >= 0.0
			&& sheet_filaments <= max_sheet_filaments && chord_samples <= max_chord_samples && far_wake_distance >= 0.0;
	}

	enum size_t max_sheet_filaments = 16;
	enum size_t max_chord_samples = 8;
}

extern (C++) struct BladeGeometryChunk {
	/++
	 +   Twist distribution
	 +/
	Chunk twist; 
	/++
	 +   Chord distribution
	 +/
	Chunk chord;
	/++
	 +   Radial distribution
	 +/
	Chunk r;
	/++
	 +  Radial sectional airfoil lift curve slope. Not used: the lift comes
	 +  from the blade's airfoil
	 +/
	Chunk C_l_alpha;
	/++
	 +  Radial sectional 0 lift angle of attack. Not used: it comes from the
	 +  blade's airfoil
	 +/
	Chunk alpha_0;
	/++
	 +	Blade quarter chord sweep angle, atan(dxi/dr)
	 +/
	Chunk sweep;

	/++
	 +	Quarter chord offset over the rotor radius along the blade frame's y;
	 +/
	Chunk xi;

	/++
	 +	Blade local normalized x offset derivative. Not used: the slope of the
	 +	quarter chord is taken from sweep;
	 +/
	Chunk xi_p;

	Chunk thickness;
	
	Vector!(4, Chunk) af_norm;
}

Matrix!(r, c, double) extract_single_mat(size_t r, size_t c)(auto ref Matrix!(r, c, Chunk) mat, size_t chunk_idx) {
	Matrix!(r, c, double) ret_mat;

	for(size_t i = 0; i < r; i++) {
		for(size_t j = 0; j < c; j++) {
			ret_mat[i, j] = mat[i, j][chunk_idx];
		}
	}

	return ret_mat;
}

template is_blade_geometry(A) {
	enum bool is_blade_geometry = {
		static if(isPointer!(A)) {
			return isInstanceOf!(BladeGeometryT, PointerTarget!A);
		} else {
			return isInstanceOf!(BladeGeometryT, A);
		}
	}();
}

alias BladeGeometry = BladeGeometryT!(ArrayContainer.none);
extern (C++) struct BladeGeometryT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, BladeGeometryChunk, "chunks");

	double azimuth_offset;
	double average_chord;

	/++
	 +	True length of the blade accounting for root cutout.
	 +/
	double blade_length;

	BladeAirfoil airfoil;

	Frame* frame;

	double r_c;

	/// How the bound circulation, its near wake and the trailed wake are modelled.
	NearWakeSettings near_wake;

	/// Drag of the blade's non-lifting root end; off by default.
	RootDrag root_drag;

	/++
	 +	Set root_drag, checking the settings: the RootDrag fields, c_d 0 to
	 +	disable it.
	 +/
	extern(D) void set_root_drag(double r_start, double c_d, double chord = 0.0) {
		immutable settings = RootDrag(r_start, c_d, chord);
		enforce(settings.valid(), "set_root_drag: invalid settings");
		root_drag = settings;
	}

	/++
	 +	Set near_wake, checking the settings. model is "near_wake"; the
	 +	other parameters are the NearWakeSettings fields.
	 +/
	extern(D) void set_near_wake(string model = "near_wake", double angle = 40.0*PI/180.0, size_t num_trailers = 0, double inboard_core_radius = 1.5, double tolerance = 1.0e-8, size_t max_iterations = 50, double shed_core_radius = 0.0, bool reversed_tip_vortex = false, size_t sheet_filaments = 0, size_t chord_samples = 0, double far_wake_distance = 0.0) {
		enforce(model == "near_wake", "set_near_wake: model must be \"near_wake\" (the legacy model was removed), not \""~model~"\"");
		immutable settings = NearWakeSettings(model.to!BoundCirculationModel, angle, num_trailers, inboard_core_radius, tolerance, max_iterations, shed_core_radius, reversed_tip_vortex, sheet_filaments, chord_samples, far_wake_distance);
		enforce(settings.valid(), "set_near_wake: invalid settings");
		near_wake = settings;
	}

	this(size_t num_elements, double azimuth_offset, double average_chord, BladeAirfoil airfoil, double r_c) {
		immutable actual_num_elements = num_elements%chunk_size == 0 ? num_elements : num_elements + (chunk_size - num_elements%chunk_size);

		immutable num_chunks = actual_num_elements/chunk_size;
		mixin(array_ctor_mixin!(AC, "BladeGeometryChunk", "chunks", "num_chunks"));

		this.airfoil = airfoil;

		this.azimuth_offset = azimuth_offset;
		this.average_chord = average_chord;
		this.r_c = r_c;

		// Unswept unless set_sweep says otherwise.
		foreach(ref chunk; chunks) chunk.sweep[] = 0;
	}

	// Every way of copying a blade copies the same fields.
	private void copy_from(B)(auto ref B blade) {
		this.airfoil = blade.airfoil;
		this.chunks = blade.chunks;
		this.azimuth_offset = blade.azimuth_offset;
		this.average_chord = blade.average_chord;
		this.blade_length = blade.blade_length;
		this.frame = blade.frame;
		this.r_c = blade.r_c;
		this.near_wake = blade.near_wake;
		this.root_drag = blade.root_drag;
	}

	this(ref typeof(this) blade) { copy_from(blade); }

	this(typeof(this)* blade) { copy_from(blade); }

	ref typeof(this) opAssign(typeof(this) blade) { copy_from(blade); return this; }

	ref typeof(this) opAssign(ref typeof(this) blade) { copy_from(blade); return this; }

	ref typeof(this) opAssign(typeof(this)* blade) { copy_from(blade); return this; }
}


//Adding wing geometry

template is_wing_geometry(A) {
	enum bool is_wing_geometry = {
		static if(isPointer!(A)) {
			return isInstanceOf!(WingGeometryT, PointerTarget!A);
		} else {
			return isInstanceOf!(WingGeometryT, A);
		}
	}();
}

alias WingGeometry = WingGeometryT!(ArrayContainer.none);

extern (C++) struct WingGeometryT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, WingPartGeometryT!(AC), "wing_parts");

	Vec3 origin;
	double wing_span;

	Frame* frame;

	this(size_t num_parts, Vec3 origin, double wing_span) {
		mixin(array_ctor_mixin!(AC, "WingPartGeometryT!(AC)", "wing_parts", "num_parts"));
		this.origin = origin;
		this.wing_span = wing_span;
	}

	ref typeof(this) opAssign(typeof(this) wing) {
		this.wing_parts = wing.wing_parts;
		this.origin = wing.origin;
		this.wing_span = wing.wing_span;
		this.frame = wing.frame;
		return this;
	}

	ref typeof(this) opAssign(ref typeof(this) wing) {
		this.wing_parts = wing.wing_parts;
		this.origin = wing.origin;
		this.wing_span = wing.wing_span;
		this.frame = wing.frame;
		return this;
	}

	ref typeof(this) opAssign(typeof(this)* wing) {
		this.wing_parts = wing.wing_parts;
		this.origin = wing.origin;
		this.wing_span = wing.wing_span;
		this.frame = wing.frame;
		return this;
	}
}

template is_wing_part_geometry_chunk(A) {
	enum bool is_wing_part_geometry_chunk = {
		static if(isPointer!(A)) {
			return is(PointerTarget!A == WingPartGeometryChunk);
		} else {
			return is(A == WingPartGeometryChunk);
		}
	}();
}

extern (C++) struct WingPartGeometryChunk {
	/++
	 +   Twist distribution
	 +/
	Chunk twist; 
	/++
	 +   Chord distribution
	 +/
	Chunk chord;
	/++
	 +   span_locations
	 +/
	Chunk y_span;
	/++
	 +  Radial sectional airfoil lift curve slope
	 +/
	//Chunk C_l_alpha;
	/++
	 +  Radial sectional 0 lift angle of attack
	 +/
	//Chunk alpha_0;
	/++
	 +	Blade quarter chord sweep angle
	 +/
	Chunk sweep;
}

extern (C++) struct WingPartCtrlPointChunk {
	
	Chunk ctrl_pt_x;

	Chunk ctrl_pt_y;

	Chunk ctrl_pt_z;

	Chunk camber;
}

template is_wing_part_geometry(A) {
	enum bool is_wing_geometry = {
		static if(isPointer!(A)) {
			return isInstanceOf!(WingPartGeometryT, PointerTarget!A);
		} else {
			return isInstanceOf!(WingPartGeometryT, A);
		}
	}();
}

enum Location : string{
		right = "right",
		left = "left",
		mid = "mid"
	}

alias WingPartGeometry = WingPartGeometryT!(ArrayContainer.none);
struct WingPartGeometryT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, WingPartGeometryChunk, "chunks");
	mixin ArrayDeclMixin!(AC, WingPartCtrlPointChunk, "ctrl_chunks");

	Vec3 wing_root_origin;
	double average_chord;
	double wing_root_chord;
	double wing_tip_chord;
	double le_sweep_angle;
	double te_sweep_angle;
	double wing_span;
	Location loc;

	Frame* frame;
	//BladeAirfoil airfoil;

	this(size_t span_elements, size_t chordwise_nodes, Vec3 wing_root_origin, double average_chord, double wing_root_chord, double wing_tip_chord, double le_sweep_angle, double te_sweep_angle, double wing_span, Location loc) {
		immutable actual_num_span_elements = span_elements%chunk_size == 0 ? span_elements : span_elements + (chunk_size - span_elements%chunk_size);
		//enforce(num_elements % chunk_size == 0, "Number of spanwise elements must be a multiple of the chunk size ("~chunk_size.to!string~")");
		immutable num_span_chunks = actual_num_span_elements/chunk_size;
		//immutable actual_ctrl_pt = ((actual_num_span_elements)*(chord_elements))%chunk_size == 0 ? (span_elements-1)*(chord_elements) : (span_elements-1)*(chord_elements) + (chunk_size - (span_elements-1)*(chord_elements)%chunk_size);
		immutable ctrl_pt_chunks = num_span_chunks*chordwise_nodes;
		mixin(array_ctor_mixin!(AC, "WingPartGeometryChunk", "chunks", "num_span_chunks"));
		mixin(array_ctor_mixin!(AC, "WingPartCtrlPointChunk", "ctrl_chunks", "ctrl_pt_chunks"));

		//this.airfoil = airfoil;

		this.wing_root_origin = wing_root_origin;
		this.average_chord = average_chord;
		this.wing_root_chord = wing_root_chord;
		this.wing_tip_chord = wing_tip_chord;
		this.le_sweep_angle = le_sweep_angle;
		this.te_sweep_angle = te_sweep_angle;
		this.wing_span = wing_span;
		this.loc = loc;
	}

	ref typeof(this) opAssign(typeof(this) wing_part) {
		//this.airfoil = wing_part.airfoil;
		this.chunks = wing_part.chunks;
		this.ctrl_chunks = wing_part.ctrl_chunks;
		this.wing_root_origin = wing_part.wing_root_origin;
		this.average_chord = wing_part.average_chord;
		this.wing_root_chord = wing_part.wing_root_chord;
		this.wing_tip_chord = wing_part.wing_tip_chord;
		this.le_sweep_angle = wing_part.le_sweep_angle;
		this.te_sweep_angle = wing_part.te_sweep_angle;
		this.wing_span = wing_part.wing_span;
		this.loc = wing_part.loc;
		//this.frame = wing_part.frame;
		return this;
	}

	ref typeof(this) opAssign(ref typeof(this) wing_part) {
		//this.airfoil = wing_part.airfoil;
		this.chunks = wing_part.chunks;
		this.ctrl_chunks = wing_part.ctrl_chunks;
		this.wing_root_origin = wing_part.wing_root_origin;
		this.average_chord = wing_part.average_chord;
		this.wing_root_chord = wing_part.wing_root_chord;
		this.wing_tip_chord = wing_part.wing_tip_chord;
		this.le_sweep_angle = wing_part.le_sweep_angle;
		this.te_sweep_angle = wing_part.te_sweep_angle;
		this.wing_span = wing_part.wing_span;
		this.loc = wing_part.loc;
		//this.frame = wing_part.frame;
		return this;
	}

	ref typeof(this) opAssign(typeof(this)* wing_part) {
		//this.airfoil = wing_part.airfoil;
		this.chunks = wing_part.chunks;
		this.ctrl_chunks = wing_part.ctrl_chunks;
		this.wing_root_origin = wing_part.wing_root_origin;
		this.average_chord = wing_part.average_chord;
		this.wing_root_chord = wing_part.wing_root_chord;
		this.wing_tip_chord = wing_part.wing_tip_chord;
		this.le_sweep_angle = wing_part.le_sweep_angle;
		this.te_sweep_angle = wing_part.te_sweep_angle;
		this.wing_span = wing_part.wing_span;
		this.loc = wing_part.loc;
		//this.frame = wing_part.frame;
		return this;
	}
}

void compute_blade_vectors(BG)(auto ref BG blade) {

	auto twist_array = blade.get_geometry_array!"twist";
	auto sweep_array = blade.get_geometry_array!"sweep";
	auto r_array = blade.get_geometry_array!"r";
	auto xi_array = blade.get_geometry_array!"xi";

	Frame af_frame;

	Vec4[] af_norms = new Vec4[twist_array.length];

	auto af_vec = Vec4(0);
	af_vec[1] = 1;

	auto twist_axis = Vec3(1, 0, 0);
	auto sweep_axis = Vec3(0, 0, 1);

	foreach(ref element; zip(sweep_array, twist_array, r_array, xi_array).enumerate()) {
		auto idx = element[0];
		auto sweep = element[1][0];
		auto twist = element[1][1];
		auto r = element[1][2];
		auto xi = element[1][3];

		af_frame.local_matrix = Mat4.identity();
		af_frame.global_matrix = Mat4.identity();
		af_frame.children ~= new Frame();
		af_frame.children[0].local_matrix = Mat4.identity();
		af_frame.children[0].global_matrix = Mat4.identity();

		immutable af_pos = Vec3(r, xi, 0);
		af_frame.translate(af_pos);
		af_frame.rotate(sweep_axis, sweep);
		af_frame.children[0].rotate(twist_axis, twist);
		af_frame.update(Mat4.identity);

		af_frame.rotate(sweep_axis, -0.5*PI);
		af_frame.update(Mat4.identity);

		af_norms[idx] = (af_frame.global_matrix*af_vec).normalize();
	}

	blade.set_geometry_array!"af_norm"(af_norms);
}


/++
 +	Sweep angle of the quarter-chord line, atan(dxi/dr): positive where it turns
 +	toward +y of the blade frame going outboard. For counter-clockwise rotation
 +	that is toward the leading edge, so a swept-back tip's is negative; for
 +	clockwise rotation it is aft.
 +/
double[] sweep_from_quarter_chord(double[] r, double[] xi) {
	double[] sweep = new double[xi.length];

	double rise = 0;
	double run = 0;
	foreach(idx; 0..xi.length) {
		if(idx == 0) {
			rise = xi[idx + 1] - xi[idx];
			run = r[idx + 1] - r[idx];
		} else if(idx == xi.length - 1) {
			rise = xi[idx] - xi[idx - 1];
			run = r[idx] - r[idx - 1];
		} else {
			rise = xi[idx + 1] - xi[idx - 1];
			run = r[idx + 1] - r[idx - 1];
		}

		static import std.math;
		sweep[idx] = std.math.atan(rise/run);
	}

	return sweep;
}

void set_geometry_array(string value, ArrayContainer AC)(ref BladeGeometryT!AC blade, double[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("chunk."~value~"[0..in_end_idx] = data[out_start_idx..out_end_idx];");
	}
}

void set_geometry_array(string value, ArrayContainer AC)(ref BladeGeometryT!AC blade, Vec4[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;

		mixin("chunk."~value~" = data[out_start_idx..out_end_idx];");
	}
}

void set_geometry_array(string value, ArrayContainer AC)(ref BladeGeometryT!AC blade, Mat4[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;

		mixin("chunk."~value~" = data[out_start_idx..out_end_idx];");
	}
}

void set_geometry_array(string value, ArrayContainer AC)(BladeGeometryT!AC* blade, double[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("chunk."~value~"[0..in_end_idx] = data[out_start_idx..out_end_idx];");
	}
}

void set_geometry_array(string value, ArrayContainer AC)(BladeGeometryT!AC* blade, Vec4[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;

		mixin("chunk."~value~" = data[out_start_idx..out_end_idx];");
	}
}

void set_geometry_array(string value, ArrayContainer AC)(BladeGeometryT!AC* blade, Mat4[] data) {

	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;

		mixin("chunk."~value~" = data[out_start_idx..out_end_idx];");
	}
}

double[] get_geometry_array(string value, ArrayContainer AC)(ref BladeGeometryT!AC blade) {
	immutable elements = blade.chunks.length*chunk_size;
	double[] geom_array = new double[elements];
	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		immutable remaining = elements - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("geom_array[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
	return geom_array;
}

double[] get_geometry_array(string value, ArrayContainer AC)(BladeGeometryT!AC* blade) {
	immutable elements = blade.chunks.length*chunk_size;
	double[] geom_array = new double[elements];
	foreach(c_idx, ref chunk; blade.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		immutable remaining = elements - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("geom_array[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
	return geom_array;
}

void set_geometry_array(string value, ArrayContainer AC)(ref WingPartGeometryT!AC wing_part, double[] data) {

	foreach(c_idx, ref chunk; wing_part.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("chunk."~value~"[0..in_end_idx] = data[out_start_idx..out_end_idx];");
	}
}


void set_geometry_array(string value, ArrayContainer AC)(WingPartGeometryT!AC* wing_part, double[] data) {

	foreach(c_idx, ref chunk; wing_part.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= data.length) break; // shorter than the blade
		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("chunk."~value~"[0..in_end_idx] = data[out_start_idx..out_end_idx];");
	}
}

unittest {
	// Rotations about an oblique axis stay orthogonal.
	import std.math : abs;

	foreach(axis; [Vec3(0, 1, 1), Vec3(1, 2, 3)]) {
		auto frame = Frame(Vec3(1, 0, 0), 0.0, Vec3(0, 0, 0), null, "frame", FrameType.connection);
		frame.rotate(axis, 0.7);
		auto m = extract_rotation_matrix(frame.local_matrix);
		auto mtm = m.transpose*m;
		foreach(i; 0..3) {
			foreach(j; 0..3) {
				assert(abs(mtm[i, j] - (i == j ? 1.0 : 0.0)) < 1.0e-14);
			}
		}
	}
}

unittest {
	// global_position is the frame's origin in global coordinates.
	import std.math : abs, PI;

	auto frame = new Frame(Vec3(0, 0, 1), PI/2, Vec3(1, 2, 3), null, "hub", FrameType.connection);
	frame.update(Mat4.identity);
	auto position = frame.global_position();
	foreach(i, expected; [1.0, 2.0, 3.0]) {
		assert(abs(position[i] - expected) < 1.0e-12);
	}
}

unittest {
	// Chordwise control points sit on Lan's stations, x/c = (1 - cos(i pi/N))/2,
	// with no rounding of N to whole chunks.
	import std.math : abs, cos, PI;

	foreach(N; [3UL, 4]) {
		auto x = generate_chordwise_control_points(N);
		assert(x.length == N);
		foreach(i; 0..N) {
			assert(abs(x[i] - 0.5*(1.0 - cos((i + 1.0)*PI/N))) < 1.0e-15);
		}
	}
}

unittest {
	// Assigning a wing part keeps its side, and a wing keeps its span.
	WingPartGeometry part;
	part = WingPartGeometry(8, 2, Vec3(0, 0, 0), 0.2, 0.2, 0.2, 0, 0, 1.0, Location.left);
	assert(part.loc == Location.left);
	assert(WingGeometry(1, Vec3(0, 0, 0), 3.5).wing_span == 3.5);
}

unittest {
	// The near-wake angle must be finite: an infinite one would build a
	// near wake of zero length.
	import std.exception : assertThrown, assertNotThrown;
	BladeGeometry g;
	assertThrown(g.set_near_wake("near_wake", double.infinity));
	assertThrown(g.set_near_wake("near_wake", double.nan));
	// A refused setting leaves the earlier ones.
	g.set_near_wake("near_wake", 0.5, 3);
	assertThrown(g.set_near_wake("near_wake", double.nan, 4));
	assert(g.near_wake.angle == 0.5 && g.near_wake.num_trailers == 3);
	// The shed core: 0 is the default, a negative or non-finite one is refused.
	assert(g.near_wake.shed_core == 0.25);
	g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 1.5);
	assert(g.near_wake.shed_core == 1.5);
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, -1.0));
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, double.infinity));
	assert(!g.near_wake.reversed_tip_vortex);
	g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, true);
	assert(g.near_wake.reversed_tip_vortex);
	// The outboard sheet, the chordwise points and the far wake: 0 is the default.
	assert(g.near_wake.sheet == 4 && g.near_wake.samples == 4 && g.near_wake.far_distance == 6.0);
	g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, false, 1, 1, double.infinity);
	assert(g.near_wake.sheet == 1 && g.near_wake.samples == 1 && g.near_wake.far_distance == double.infinity);
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, false, 17));
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, false, 1, 9));
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, false, 1, 1, -1.0));
	assertThrown(g.set_near_wake("near_wake", 0.5, 3, 1.5, 1.0e-8, 50, 0, false, 1, 1, double.nan));
	assertNotThrown(g.set_near_wake("near_wake", 0.5));
	assert(g.near_wake.angle == 0.5);
}

unittest {
	// The span vector of a swept blade lies along its quarter-chord line.
	import std.math : abs, hypot;
	enum size_t N = 16;
	foreach(slope; [-0.6, 0.0, 0.6]) {
		auto blade = BladeGeometryT!(ArrayContainer.none)(N, 0.0, 0.06, null, 0.2);
		auto r = new double[N], xi = new double[N], twist = new double[N];
		foreach(i; 0..N) {
			r[i] = 0.2 + 0.8*(i + 0.5)/N;
			xi[i] = slope*r[i];
			twist[i] = 0.1;
		}
		blade.set_geometry_array!"r"(r);
		blade.set_geometry_array!"xi"(xi);
		blade.set_geometry_array!"twist"(twist);
		blade.set_geometry_array!"sweep"(sweep_from_quarter_chord(r, xi));
		compute_blade_vectors(blade);
		foreach(ref chunk; blade.chunks) foreach(k; 0..chunk_size) {
			assert(abs(chunk.af_norm[0][k] - 1.0/hypot(1.0, slope)) < 1.0e-6);
			assert(abs(chunk.af_norm[1][k] - slope/hypot(1.0, slope)) < 1.0e-6);
			assert(abs(chunk.af_norm[2][k]) < 1.0e-6);
		}
	}
}
