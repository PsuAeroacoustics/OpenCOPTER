module opencopter.fuselage;

import opencopter.aircraft.geometry : Frame;
import opencopter.config : chunk_size;
import opencopter.math;
import opencopter.memory : Chunk;

import numd.linearalgebra.matrix;

import std.exception : enforce;
import std.math : abs, isFinite, pow, sqrt;

/// One of the functions the fuselage's velocity is the sum of. With d the
/// height above the fuselage's center, and all lengths over `length`:
///
///     w/V = amplitude/(decay*d^2 + 1)/(stretch_x/d^2*|x - x_0|^exponent + stretch_y/d^2*y^2 + 1)
struct FuselageTerm {
	double amplitude = 0;
	double decay = 0;
	double x_0 = 0;
	double stretch_x = 0;
	double stretch_y = 0;
	double exponent = 2;
}

/// The velocity a fuselage without sideslip induces on the rotor and its wake,
/// by the analytic model of van der Wall et al., NASA/CR-2015-218840, eq. (3).
///
/// The model has only the component normal to the rotor disk, downwash
/// positive, as a fraction of the speed of the freestream. It is a fit to
/// computed flows for -0.1 <= z/length <= 0.2, at one angle of attack for one
/// set of terms. Below `lowest` the velocity is held at its value there: the
/// fit turns singular at the fuselage's center.
///
/// Without a frame there is no fuselage and no velocity.
struct FuselageFlow {
	enum size_t max_terms = 4;

	/// The fuselage's axes: x aft, y to starboard (advancing side of a
	/// counter-clockwise rotor), z up.
	Frame* frame = null;
	/// The rotor hub in `frame`, m: the origin of x, y and z.
	Vec3 hub = Vec3(0, 0, 0);
	/// The reference length of the model: the radius of the rotor, m.
	double length = 1;
	/// Height of the fuselage's center above the hub, over length; negative.
	double center_height = 0;
	/// Height above the hub, over length, below which the velocity is constant.
	double lowest = 0;

	FuselageTerm[max_terms] terms;
	size_t num_terms = 0;

	this(Frame* _frame, Vec3 _hub, double _length, double _center_height, double _lowest) {
		enforce(_frame !is null, "a fuselage needs a frame");
		enforce(isFinite(_length) && _length > 0, "the fuselage's reference length must be positive");
		enforce(isFinite(_center_height) && isFinite(_lowest) && _lowest > _center_height,
			"the fuselage's velocity must be held from a height above its center");
		enforce(isFinite(_hub[0]) && isFinite(_hub[1]) && isFinite(_hub[2]), "the fuselage's hub position must be finite");
		frame = _frame;
		hub = _hub;
		length = _length;
		center_height = _center_height;
		lowest = _lowest;
	}

	void add_term(FuselageTerm term) {
		enforce(frame !is null, "set the fuselage before its terms");
		enforce(num_terms < max_terms, "too many fuselage terms");
		enforce(isFinite(term.amplitude) && isFinite(term.x_0), "the fuselage's terms must be finite");
		enforce(term.decay >= 0 && term.stretch_x >= 0 && term.stretch_y >= 0 && term.exponent > 0
			&& isFinite(term.decay) && isFinite(term.stretch_x) && isFinite(term.stretch_y) && isFinite(term.exponent),
			"the fuselage's decay and stretch factors cannot be negative, and its exponent must be positive");
		terms[num_terms++] = term;
	}

	@property bool active() const { return frame !is null && num_terms > 0; }

	/// Downwash over the freestream speed at points from the hub, over length.
	Chunk downwash_ratio(const ref Chunk x, const ref Chunk y, const ref Chunk z) const {
		Chunk w = 0;
		foreach(e; 0..chunk_size) {
			// Wake elements that do not exist yet can have any position.
			if(!isFinite(x[e]) || !isFinite(y[e]) || !isFinite(z[e])) continue;
			immutable double d = (z[e] > lowest ? z[e] : lowest) - center_height;
			immutable double d2 = d*d;
			foreach(ref t; terms[0..num_terms]) {
				w[e] += t.amplitude/(t.decay*d2 + 1)
					/(t.stretch_x/d2*pow(abs(x[e] - t.x_0), t.exponent) + t.stretch_y/d2*y[e]*y[e] + 1);
			}
		}
		return w;
	}

	/// The velocity at global points, in global axes, m/s.
	Vector!(4, Chunk) velocity_at(const ref Chunk x, const ref Chunk y, const ref Chunk z, Vec4 freestream) {
		auto global = Vector!(4, Chunk)(1);
		global.mData[0][] = x[];
		global.mData[1][] = y[];
		global.mData[2][] = z[];
		auto local = frame.inverse_global_matrix * global;
		Chunk x_h = (local[0][] - hub[0])/length;
		Chunk y_h = (local[1][] - hub[1])/length;
		Chunk z_h = (local[2][] - hub[2])/length;

		immutable double speed = sqrt(freestream[0]*freestream[0] + freestream[1]*freestream[1] + freestream[2]*freestream[2]);
		immutable Chunk w = downwash_ratio(x_h, y_h, z_h);
		auto velocity = Vector!(4, Chunk)(0);
		velocity[2][] = -speed*w[];
		return frame.global_matrix * velocity;
	}
}

version(unittest) {
	/// The HART II fuselage at 4.3 deg, as in oc_fly's example.
	private FuselageFlow hart_fuselage(Frame* frame, double length) {
		auto fuselage = FuselageFlow(frame, Vec3(0, 0, 0), length, -0.3, -0.1);
		fuselage.add_term(FuselageTerm(-0.656, 53.5, -0.426, 1.023, 1.394));
		fuselage.add_term(FuselageTerm(2.917, 198.0, 0.232, 2.615, 2.921));
		fuselage.add_term(FuselageTerm(0.098, 34.0, 1.0, 0.568, 1.480, 6));
		return fuselage;
	}
}

unittest {
	import std.exception : assertThrown;
	import std.math : cos, isClose, sin, PI;

	auto level = new Frame(Vec3(0, 1, 0), 0.0, Vec3(0, 0, 0), null, "fuselage", "aircraft");
	level.update(Mat4.identity);
	auto fuselage = hart_fuselage(level, 2.0);

	// One term alone, at its center: amplitude/(decay*d^2 + 1).
	auto one = FuselageFlow(level, Vec3(0, 0, 0), 2.0, -0.3, -0.1);
	assert(!one.active);
	one.add_term(FuselageTerm(-0.656, 53.5, -0.426, 1.023, 1.394));
	assert(one.active);
	Chunk x = -0.426*2.0, y = 0, z = 0;
	immutable flow = Vec4(30, 0, 0, 0);
	auto v = one.velocity_at(x, y, z, flow);
	assert(isClose(v[2][0], 30*0.656/(53.5*0.09 + 1), 1e-12));
	assert(v[0][0] == 0 && v[1][0] == 0);

	// Upwash ahead of the hub and downwash behind it, the same on both sides,
	// dying out above; and constant below the lowest height.
	x[0..4] = [-0.8, 0.5, 0.5, 0.5]; y[0..4] = [0, 0.4, -0.4, 0.4]; z[0..4] = [0, 0, 0, 0.6];
	v = fuselage.velocity_at(x, y, z, flow);
	assert(v[2][0] > 0 && v[2][1] < 0);
	assert(isClose(v[2][1], v[2][2], 1e-12));
	assert(abs(v[2][3]) < 0.5*abs(v[2][1]));
	z[0..2] = [-0.2, -0.5]; x[0..2] = 0.5; y[0..2] = 0.4;
	v = fuselage.velocity_at(x, y, z, flow);
	assert(isClose(v[2][0], v[2][1], 1e-12));

	// The velocity follows the fuselage's axes: pitched nose up about +y, the
	// point that moves with it sees the same velocity, along its own normal.
	immutable double a = 10*PI/180;
	auto pitched = new Frame(Vec3(0, 1, 0), a, Vec3(0, 0, 0), null, "fuselage", "aircraft");
	pitched.update(Mat4.identity);
	auto turned = hart_fuselage(pitched, 2.0);
	Chunk x_l = 0.5, y_l = 0.4, z_l = 0.1;
	Chunk x_g = 0.5*cos(a) + 0.1*sin(a), z_g = -0.5*sin(a) + 0.1*cos(a);
	auto reference = fuselage.velocity_at(x_l, y_l, z_l, flow);
	v = turned.velocity_at(x_g, y_l, z_g, flow);
	assert(isClose(v[0][0], reference[2][0]*sin(a), 1e-9));
	assert(isClose(v[2][0], reference[2][0]*cos(a), 1e-9));

	// Elements without a position give nothing; bad input is refused.
	x[0] = double.nan; y[0] = 0; z[0] = 0;
	assert(fuselage.downwash_ratio(x, y, z)[0] == 0);
	assertThrown(FuselageFlow(null, Vec3(0, 0, 0), 2.0, -0.3, -0.1));
	assertThrown(FuselageFlow(level, Vec3(0, 0, 0), 0.0, -0.3, -0.1));
	assertThrown(FuselageFlow(level, Vec3(0, 0, 0), 2.0, -0.3, -0.3));
	assertThrown(fuselage.add_term(FuselageTerm(1.0, -1.0)));
	FuselageFlow none;
	assertThrown(none.add_term(FuselageTerm(1.0, 1.0)));
}
