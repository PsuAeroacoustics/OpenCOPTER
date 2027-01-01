module opencopter.bladeelement;

import opencopter.aircraft;
import opencopter.airfoilmodels : ChunkFlowConditions, YawedFlow;
import opencopter.atmosphere;
import opencopter.inflow;
import opencopter.liftmodels;
import opencopter.math;
import opencopter.memory;
import opencopter.velocityfield;
import opencopter.wake : WakeHistoryT, WakeT, is_wake, update_wake, compute_wake_induced_velocities, InducedVelocities, near_wake_skip_chunks, track_blade_vortex_interactions, hold_bound_segments;
import opencopter.weissingerl : NearWakeSolveStatus;
import opencopter.bwi;
import opencopter.config : chunk_size;

import numd.linearalgebra.matrix;

import std.algorithm;
import std.array;
import std.conv;
import std.math;
import std.traits;
import std.typecons;

import core.memory;

/// The trailed vortices' velocity over a section's chord.
struct ChordwiseGust {
	/// The mean that sets the quasi-steady circulation, in global axes.
	Vector!(4, Chunk) velocity;
	/// The mean over the chord of the upwash weighted by 1 - xi^2, whose rate
	/// of change gives the noncirculatory lift, in global axes.
	Vector!(4, Chunk) moment;
	/// The mean weighted by the loading of a section at an angle of attack, which
	/// sets the direction of the wind at its lift, in global axes.
	Vector!(4, Chunk) turning;
}

/// Chordwise point i of num of a section, xi from -1 at the leading edge to 1
/// at the trailing edge, and its weights in a ChordwiseGust: Gauss-Chebyshev
/// quadrature of thin-airfoil theory's (1/pi) integral of w (1 + xi)/sqrt(1 - xi^2)
/// and (1/pi) integral of w sqrt(1 - xi^2), for flow from the leading edge, and of
/// (1/pi) integral of w (1 - xi)/sqrt(1 - xi^2), the mean over the bound vorticity
/// of a section at an angle of attack.
struct ChordPoint {
	double xi, circulation_weight, moment_weight, turning_weight;

	this(size_t i, size_t num) {
		xi = std.math.cos((2.0*i + 1.0)*PI/(2.0*num));
		circulation_weight = (1.0 + xi)/num;
		moment_weight = (1.0 - xi*xi)/num;
		turning_weight = (1.0 - xi)/num;
	}
}

unittest {
	// Exact for a polynomial upwash: a uniform one counts whole, and one that
	// rises to 1 along the semichord counts by its value at 3/4 chord, or at 1/4
	// chord where it turns the lift.
	foreach(num; 2..9) {
		double uniform = 0, linear = 0, moment = 0, turning = 0, turning_linear = 0;
		foreach(i; 0..num) {
			immutable p = ChordPoint(i, num);
			uniform += p.circulation_weight;
			linear += p.circulation_weight*p.xi;
			moment += p.moment_weight;
			turning += p.turning_weight;
			turning_linear += p.turning_weight*p.xi;
		}
		assert(isClose(uniform, 1.0) && isClose(linear, 0.5) && isClose(moment, 0.5));
		assert(isClose(turning, 1.0) && isClose(turning_linear, -0.5));
	}
}

/++
 +	The trailed vortices' velocity over the chord of a chunk of sections with
 +	quarter chords at x, y, z, in global axes: chord is dimensional, pitch the
 +	angle of the chord in aero_frame. Vortices far away act once, at the mean of
 +	the points weighted as the circulation takes them, the 3/4 chord.
 +/
ChordwiseGust chordwise_gust(F, AF)(ref F field, ref const VelocityQuery query, ref AF aero_frame, immutable Chunk x, immutable Chunk y, immutable Chunk z, immutable Chunk chord, immutable Chunk pitch, double rotation_sign, size_t num) {
	Chunk[3][NearWakeSettings.max_chord_samples] at, v;
	immutable Chunk cos_pitch = cos(pitch), sin_pitch = sin(pitch);
	Chunk[3] centre;
	foreach(k; 0..3) centre[k][] = 0;
	foreach(i; 0..num) {
		immutable point = ChordPoint(i, num);
		// Aft of the quarter chord.
		immutable Chunk aft = (0.5*(1.0 + point.xi) - 0.25)*chord[];
		auto offset = Vector!(4, Chunk)(0);
		offset[1][] = -rotation_sign*aft[]*cos_pitch[];
		offset[2][] = -aft[]*sin_pitch[];
		immutable global_offset = aero_frame.to_global*offset;
		at[i][0][] = x[] + global_offset[0][];
		at[i][1][] = y[] + global_offset[1][];
		at[i][2][] = z[] + global_offset[2][];
		foreach(k; 0..3) centre[k][] += point.circulation_weight*at[i][k][];
	}
	field.trailed_at(query, centre[0], centre[1], centre[2], at, num, v);

	ChordwiseGust gust;
	gust.velocity = Vector!(4, Chunk)(0);
	gust.moment = Vector!(4, Chunk)(0);
	gust.turning = Vector!(4, Chunk)(0);
	foreach(i; 0..num) {
		immutable point = ChordPoint(i, num);
		auto velocity = Vector!(4, Chunk)(0);
		foreach(k; 0..3) velocity[k][] = v[i][k][];
		foreach(k; 0..3) gust.velocity[k][] += point.circulation_weight*velocity[k][];
		foreach(k; 0..3) gust.moment[k][] += point.moment_weight*velocity[k][];
		foreach(k; 0..3) gust.turning[k][] += point.turning_weight*velocity[k][];
	}
	return gust;
}

/++
 +	The angle by which the wind at a section's lift is turned down from that of
 +	u_p and u_t, whose upwash is the mean that sets the circulation: the force on
 +	each part of the bound vorticity is normal to the wind it is in, so the
 +	direction of the lift follows the upwash's mean over the bound vorticity, more
 +	by upwash. In reversed flow the leading and trailing edges change places, and
 +	u_p has that mean already.
 +/
Chunk gust_turning_angle(const Chunk u_p, const Chunk u_t, const Chunk upwash) @nogc nothrow @safe {
	static import std.math;
	Chunk angle = 0;
	foreach(i; 0..chunk_size) {
		if(u_t[i] > 0.0) angle[i] = std.math.atan2(u_p[i] - upwash[i], u_t[i]) - std.math.atan2(u_p[i], u_t[i]);
	}
	return angle;
}

unittest {
	// A flat plate at an angle of attack, half a chord above or beside a vortex:
	// the force along the wind is that of the wind's upwash on each part of the
	// bound vorticity, here of 200 vortices along the chord.
	import std.math : abs, atan;
	import opencopter.weissingerl : lu_factor, lu_solve;
	enum size_t N = 200;
	immutable double alpha = 0.1, strength = 0.05;
	foreach(place; [[0.1, 0.4], [-0.5, 0.15], [0.6, 0.4], [1.5, 0.15]]) {
		double upwash(double x) { return strength/(2.0*PI)*(x - place[0])/((x - place[0])^^2 + place[1]^^2); }
		auto a = new double[][](N, N);
		auto gamma = new double[N];
		auto pivot = new size_t[N];
		foreach(i; 0..N) {
			immutable double x = (i + 0.75)/N;
			foreach(j; 0..N) a[i][j] = 1.0/(2.0*PI*(x - (j + 0.25)/N));
			gamma[i] = alpha + upwash(x);
		}
		lu_factor(a, pivot);
		lu_solve(a, pivot, gamma);
		double lift = 0, along = 0, at_circulation = 0, at_lift = 0;
		foreach(j; 0..N) {
			lift += gamma[j];
			along += gamma[j]*upwash((j + 0.25)/N);
		}
		foreach(i; 0..4) {
			immutable p = ChordPoint(i, 4);
			at_circulation += p.circulation_weight*upwash(0.5*(1.0 + p.xi));
			at_lift += p.turning_weight*upwash(0.5*(1.0 + p.xi));
		}
		Chunk u_p = -at_circulation, u_t = 1.0, change = at_lift - at_circulation;
		immutable double angle = atan(-at_circulation) + gust_turning_angle(u_p, u_t, change)[0];
		// The loading the vortex itself adds is not in the weights.
		assert(abs(angle + along/lift) < 0.1*abs(at_lift - at_circulation), "direction of the lift");
		u_t = -1.0;
		assert(gust_turning_angle(u_p, u_t, change)[0] == 0.0);
	}
}

/// Relative velocity, inflow angle and geometric angle of attack of a section.
struct SectionKinematics {
	/// Perpendicular velocity, positive down through the disk, flapping included.
	Chunk u_p;
	/// atan2(u_p, u_t), in [-pi, pi]; zero when the section has no relative speed.
	Chunk inflow_angle;
	/// theta - inflow_angle, wrapped to [-pi, pi].
	Chunk aoa;
}

/++
 +	Section kinematics from the air's perpendicular velocity u_p_air, the
 +	tangential velocity u_t and the section's flapping velocity u_p_flap,
 +	all over the tip speed, and the pitch theta. The flapping velocity
 +	enters the relative velocity once, so the angle is exact in every
 +	quadrant, reverse flow and u_t = 0 included; for small u_p/u_t it
 +	reduces to the classical theta - u_p_air/u_t - u_p_flap/u_t.
 +/
SectionKinematics section_kinematics(const Chunk u_p_air, const Chunk u_t, const Chunk theta, const Chunk u_p_flap) @nogc nothrow @safe {
	static import std.math;
	SectionKinematics k;
	foreach(i; 0..chunk_size) {
		immutable double up = u_p_air[i] + u_p_flap[i];
		k.u_p[i] = up;
		k.inflow_angle[i] = (up == 0.0 && u_t[i] == 0.0) ? 0.0 : std.math.atan2(up, u_t[i]);
		k.aoa[i] = wrap_angle(theta[i] - k.inflow_angle[i]);
	}
	return k;
}

/++
 +	The angle the section's pitch rate adds to the angle of attack that sets
 +	its circulation. A section pitching about its quarter chord moves its
 +	three-quarter chord, where the flow must be tangent to the thin airfoil,
 +	down through the air at theta_dot c/2 when the nose goes up:
 +
 +		atan2(u_p, u_t) - atan2(u_p - theta_dot c/(2 Omega R), u_t),
 +
 +	theta_dot c/(2 U) for small angles. chord is over the rotor radius and
 +	theta_dot_hat over |Omega|. Zero in reverse flow (|aoa| > 90 deg), where the
 +	quarter chord is the one three quarters behind the edge that meets the air
 +	and does not move. The wake's lag is not in it: the shed wake gives that.
 +	Nor is the apparent-mass lift.
 +/
Chunk pitch_rate_angle(const Chunk u_p, const Chunk u_t, const Chunk aoa, const Chunk chord, const Chunk theta_dot_hat) @nogc nothrow @safe {
	static import std.math;
	Chunk angle;
	foreach(i; 0..chunk_size) {
		immutable double w = 0.5*chord[i]*theta_dot_hat[i];
		angle[i] = (w == 0.0 || std.math.abs(aoa[i]) > 0.5*PI || (u_p[i] == 0.0 && u_t[i] == 0.0)) ? 0.0
			: wrap_angle(std.math.atan2(u_p[i], u_t[i]) - std.math.atan2(u_p[i] - w, u_t[i]));
	}
	return angle;
}

unittest {
	// theta_dot c/(2U) for small angles; none without a rate or in reverse
	// flow; bounded where the tangential speed vanishes.
	immutable Chunk chord = 0.06, rate = 0.1, none = 0.0, u_p = 0.02, aoa = 0.05;
	immutable Chunk u_t = 0.8, back = -0.3, aoa_back = 3.0, slow = 1.0e-9;
	immutable a = pitch_rate_angle(u_p, u_t, aoa, chord, rate);
	immutable zero = pitch_rate_angle(u_p, u_t, aoa, chord, none);
	immutable reverse = pitch_rate_angle(u_p, back, aoa_back, chord, rate);
	immutable edge = pitch_rate_angle(none, slow, aoa, chord, rate);
	foreach(k; 0..chunk_size) {
		assert(isClose(a[k], 0.5*0.06*0.1/0.8, 2.0e-3));
		assert(zero[k] == 0.0 && reverse[k] == 0.0);
		assert(edge[k] > 0.0 && edge[k] <= 0.5*PI + 1.0e-12);
	}
}

/// Section lift and drag, and their thrust and in-plane components.
struct SectionForces {
	Chunk dC_L, dC_D;
	/// Direction cosines of the wind at the bound vortex.
	Chunk cos_inflow, sin_inflow;
	/// Normal (thrust) and in-plane (drag, torque) components.
	Chunk dC_T, dC_Db;
}

// Direction of rotation along the aerodynamic frame's chordwise axis.
double chordwise_rotation_sign(const AerodynamicFrame frame, const Mat4 rotor_to_global, const Mat4 global_to_rotor, double omega) {
	immutable span = global_to_rotor*(frame.to_global*Vec4(1, 0, 0, 0));
	immutable tangent = frame.to_local*(rotor_to_global*Vec4(-span[1], span[0], 0, 0));
	return omega*tangent[1] < 0.0 ? -1.0 : 1.0;
}

/++
 +	The axes of the sections of a swept blade in its aerodynamic frame. Sweep
 +	lies in the plane of the blade, which the blade's pitch turns about the
 +	span axis, so a pitched blade's quarter-chord line leaves the hub plane
 +	where it is swept:
 +
 +		along: along the quarter-chord line, outboard.
 +		across: normal to that in the hub plane, along the frame's y for an
 +			unswept blade.
 +		normal: normal to both, up.
 +
 +	Only the blade's own pitch moves the line. Twist, built in or elastic,
 +	turns the sections about it.
 +/
struct SweptAxes {
	Vector!(4, Chunk) along, across, normal;
	/// Angle of the blade's plane from across, the pitch of an unswept blade.
	Chunk pitch;
}

/// ditto
SweptAxes swept_axes(const Chunk sweep, double pitch, double rotation_sign) {
	static import std.math;
	SweptAxes a = { Vector!(4, Chunk)(0), Vector!(4, Chunk)(0), Vector!(4, Chunk)(0) };
	immutable double cos_pitch = std.math.cos(pitch), sin_pitch = std.math.sin(pitch);
	foreach(k; 0..chunk_size) {
		immutable double c = std.math.cos(sweep[k]), s = std.math.sin(sweep[k]);
		immutable double x = c, y = s*cos_pitch, z = rotation_sign*s*sin_pitch;
		immutable double h = sqrt(x*x + y*y);
		a.along[0][k] = x;
		a.along[1][k] = y;
		a.along[2][k] = z;
		a.across[0][k] = -y/h;
		a.across[1][k] = x/h;
		a.normal[0][k] = -z*x/h;
		a.normal[1][k] = -z*y/h;
		a.normal[2][k] = h;
		// The direction to the leading edge in the blade's plane, square to
		// the line, is (-rotation_sign s, rotation_sign c cos_pitch, c sin_pitch).
		immutable double forward = (s*y + c*cos_pitch*x)/h;
		immutable double up = rotation_sign*z*(s*x - c*cos_pitch*y)/h + c*sin_pitch*h;
		a.pitch[k] = pitch + wrap_angle(std.math.atan2(up, forward) - std.math.atan2(sin_pitch, cos_pitch));
	}
	return a;
}

/// Offset of the quarter chord xi in the aerodynamic frame's y and z on a blade at a pitch.
Chunk[2] pitched_offset(const Chunk xi, double pitch, double rotation_sign) {
	static import std.math;
	Chunk[2] offset;
	offset[0][] = xi[]*std.math.cos(pitch);
	offset[1][] = xi[]*(rotation_sign*std.math.sin(pitch));
	return offset;
}

unittest {
	// The axes are orthonormal, and in any wind the flow through the blade's
	// plane is u sin(pitch - inflow angle) of the section across the line, for
	// either sweep and direction of rotation.
	static import std.math;
	foreach(sign; [1.0, -1.0]) foreach(s; [0.0, 0.5, -0.5]) foreach(pitch; [0.0, 0.2, -0.3]) {
		immutable Chunk sweep = s;
		immutable a = swept_axes(sweep, pitch, sign);
		double dot(const Vector!(4, Chunk) p, const Vector!(4, Chunk) q) { return p[0][0]*q[0][0] + p[1][0]*q[1][0] + p[2][0]*q[2][0]; }
		assert(abs(dot(a.along, a.along) - 1) < 1e-14 && abs(dot(a.across, a.across) - 1) < 1e-14 && abs(dot(a.normal, a.normal) - 1) < 1e-14);
		assert(abs(dot(a.along, a.across)) < 1e-14 && abs(dot(a.along, a.normal)) < 1e-14 && abs(dot(a.across, a.normal)) < 1e-14);
		if(s == 0.0) assert(a.pitch[0] == pitch && a.across[1][0] == 1.0 && a.normal[2][0] == 1.0);
		foreach(radial; [0.0, 0.3, -0.3]) foreach(down; [0.0, 0.08]) {
			immutable double[3] wind = [radial, -sign*0.9, -down];
			double along(const Vector!(4, Chunk) q) { return wind[0]*q[0][0] + wind[1]*q[1][0] + wind[2]*q[2][0]; }
			immutable double u_t = -sign*along(a.across), u_p = -along(a.normal);
			immutable double through = -sign*std.math.sin(pitch)*wind[1] + std.math.cos(pitch)*wind[2];
			assert(abs(sqrt(u_t*u_t + u_p*u_p)*std.math.sin(a.pitch[0] - std.math.atan2(u_p, u_t)) - through) < 1e-14);
		}
	}
}

/// The section drag coefficient and spanwise force of yawed flow (see yawed_flow_terms).
struct YawedFlowTerms {
	/// Drag coefficient to resolve with the flow normal to the span.
	Chunk C_d;
	/// Spanwise force, outward, normalised as dC_T.
	Chunk dC_R;
}

/++
 +	Yawed flow (see BladeAirfoil.yawed_flow) for a section with table drag
 +	C_d. With U_n = sqrt(u_t^2 + u_p^2) the speed normal to the span and
 +	U = sqrt(U_n^2 + u_r^2) the whole speed:
 +
 +	friction: friction with coefficient C_d0 acts along the whole velocity,
 +	so the drag along the normal flow is (1/2)(c/pi) C_d0 (U - U_n) U_n more
 +	than the table's, whose friction is at U_n (C_d gains C_d0 (U - U_n)/U_n),
 +	and dC_R = (1/2)(c/pi) C_d0 U u_r.
 +	off: C_d unchanged and no spanwise force.
 +
 +	C_d0 is read only for friction.
 +/
YawedFlowTerms yawed_flow_terms(YawedFlow model, const Chunk C_d, const Chunk C_d0, const Chunk u_p, const Chunk u_t, const Chunk u_r, const Chunk chord) {
	YawedFlowTerms terms;
	terms.C_d[] = C_d[];
	terms.dC_R[] = 0.0;
	if(model == YawedFlow.off) return terms;
	foreach(k; 0..chunk_size) {
		immutable double U_n = sqrt(u_t[k]*u_t[k] + u_p[k]*u_p[k]);
		immutable double q = 0.5*(chord[k]/PI);
		immutable double U = sqrt(U_n*U_n + u_r[k]*u_r[k]);
		if(U_n > 0.0) terms.C_d[k] += C_d0[k]*(U - U_n)/U_n;
		terms.dC_R[k] = q*C_d0[k]*U*u_r[k];
	}
	return terms;
}

unittest {
	immutable Chunk u_t = 0.6, u_p = 0.05, chord = 0.05, C_d0 = 0.008, theta = 0.1, aoa = 0.04;
	immutable Chunk C_l = 0.4, C_d = 0.01;
	immutable double U_n = sqrt(0.6*0.6 + 0.05*0.05);
	immutable double q = 0.5*0.05/PI;
	immutable base = section_forces(u_p, u_t, C_l, C_d, chord, theta, aoa);

	// Off, or no spanwise flow: no change.
	immutable Chunk none = 0.0, u_r = -0.3;
	foreach(model; [YawedFlow.off, YawedFlow.friction]) {
		immutable t = yawed_flow_terms(model, C_d, C_d0, u_p, u_t, model == YawedFlow.off ? u_r : none, chord);
		foreach(k; 0..chunk_size) assert(t.C_d[k] == C_d[k] && t.dC_R[k] == 0.0);
	}

	// Friction: the friction vector q C_d0 U (U_n, u_r) is along the whole
	// in-plane velocity, its normal part the table friction plus the increment.
	immutable double U = sqrt(U_n*U_n + 0.09);
	immutable fr = yawed_flow_terms(YawedFlow.friction, C_d, C_d0, u_p, u_t, u_r, chord);
	immutable f = section_forces(u_p, u_t, C_l, fr.C_d, chord, theta, aoa);
	foreach(k; 0..chunk_size) {
		assert(isClose(fr.dC_R[k], q*0.008*U*-0.3));
		immutable double dD = f.dC_D[k] - base.dC_D[k];
		assert(isClose(dD + q*0.008*U_n*U_n, q*0.008*U*U_n));
		assert(isClose(f.dC_Db[k] - base.dC_Db[k], dD*base.cos_inflow[k]));
		assert(f.dC_L[k] == base.dC_L[k]);
	}
}

/// Loads of a blade's non-lifting root end (see root_end_loads).
struct RootEndLoads {
	double C_T = 0.0;
	double C_Db = 0.0;
	double C_My = 0.0;
	double C_Mz = 0.0;
}

/++
 +	Loads of a blade's non-lifting root end, from root.r_start out to the
 +	first section at r0: drag only, on the velocity normal to the span
 +	(cross-flow principle), dD = (1/2)(c/pi) c_d U_n (u_t, u_p), resolved
 +	into a normal force -dD_p and an in-plane force dD_t against the rotation,
 +	normalised as dC_T. Along the root end u_t changes with radius as the
 +	rotation does, u_t0 + (r - r0) cos_sweep, and u_p is the first section's.
 +/
RootEndLoads root_end_loads(const RootDrag root, double r0, double u_t0, double u_p0, double chord0, double cos_sweep) {
	RootEndLoads loads;
	if(!root.active() || root.r_start >= r0) return loads;
	// Eight-point Gauss-Legendre rule on [r_start, r0].
	static immutable double[8] x = [-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];
	static immutable double[8] w = [0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
	immutable double half = 0.5*(r0 - root.r_start);
	immutable double mid = 0.5*(r0 + root.r_start);
	immutable double q = 0.5*((root.chord > 0.0 ? root.chord : chord0)/PI)*root.c_d;
	foreach(i; 0..8) {
		immutable double r = mid + half*x[i];
		immutable double u_t = u_t0 + (r - r0)*cos_sweep;
		immutable double U_n = sqrt(u_t*u_t + u_p0*u_p0);
		immutable double dT = -q*U_n*u_p0;
		immutable double dDb = q*U_n*u_t;
		loads.C_T += half*w[i]*dT;
		loads.C_Db += half*w[i]*dDb;
		loads.C_My += half*w[i]*dT*r;
		loads.C_Mz += half*w[i]*dDb*r;
	}
	return loads;
}

unittest {
	// With no inflow, D = (1/2)(c/pi) c_d u_t^2 integrated over the root end;
	// u_t = r here, so C_Db = (1/2)(c/pi) c_d (r0^3 - r1^3)/3.
	immutable root = RootDrag(0.08, 0.04, 0.05);
	immutable loads = root_end_loads(root, 0.16, 0.16, 0.0, 0.07, 1.0);
	immutable double q = 0.5*(0.05/PI)*0.04;
	assert(isClose(loads.C_Db, q*(0.16^^3 - 0.08^^3)/3.0));
	assert(isClose(loads.C_Mz, q*(0.16^^4 - 0.08^^4)/4.0));
	assert(loads.C_T == 0.0);
	// Reversed flow pushes the blade forward; downward flow pushes it down.
	immutable rev = root_end_loads(root, 0.16, -0.5, 0.02, 0.07, 1.0);
	assert(rev.C_Db < 0.0 && rev.C_T < 0.0);
	// Off, or with no length, nothing.
	assert(root_end_loads(RootDrag(0.08, 0.0, 0.05), 0.16, 0.16, 0.0, 0.07, 1.0).C_Db == 0.0);
	assert(root_end_loads(root, 0.05, 0.16, 0.0, 0.07, 1.0).C_Db == 0.0);
}

/++
 +	Resolve the section's lift and drag coefficients C_l, C_d into thrust
 +	and in-plane force. Lift is normal and drag parallel to the wind at the
 +	bound vortex, at theta - aoa_wind from the hub plane; the dynamic
 +	pressure uses the same velocity, u_t and u_p with flapping included,
 +	as the angle. Continuous in every quadrant; zero at zero speed.
 +/
SectionForces section_forces(const Chunk u_p, const Chunk u_t, const Chunk C_l, const Chunk C_d, const Chunk chord, const Chunk theta, const Chunk aoa_wind) {
	SectionForces f;
	f.dC_L = steady_sectional_model(u_p, u_t, C_l, chord);
	f.dC_D = steady_sectional_model(u_p, u_t, C_d, chord);
	Chunk inflow_angle = theta[] - aoa_wind[];
	f.cos_inflow = cos(inflow_angle);
	f.sin_inflow = sin(inflow_angle);
	f.dC_T[] = f.dC_L[]*f.cos_inflow[] - f.dC_D[]*f.sin_inflow[];
	f.dC_Db[] = f.dC_L[]*f.sin_inflow[] + f.dC_D[]*f.cos_inflow[];
	return f;
}

/++
 +	Onset speed, as a fraction of the tip speed, below which a section takes
 +	no part in the near-wake solve. Near the reverse-flow boundary the
 +	section lift from the circulation, cl = (b/c) G/u with c the chord across
 +	the quarter-chord line, is otherwise
 +	unbounded.
 +/
enum double near_wake_min_onset_speed = 1.0e-3;

/++
 +	Bound on the near-wake lift offset delta of a station moving at the
 +	blade's fastest speed. The offset enters the circulation system as the
 +	normal velocity u delta/(2 pi), and that is what is bounded: a slower
 +	station's bound grows as u_max/u. A station moving much slower than its
 +	neighbours sees their trailers turn its effective angle by an amount
 +	that grows as 1/u, and its offset with it.
 +/
enum double near_wake_max_cl_offset = 8.0*std.math.PI;

/++
 +	Speed, as a fraction of the blade's fastest section speed, below which a
 +	section that is not separated may still be decoupled from a near-wake
 +	solve that fails: next to the reverse-flow boundary a section's angle
 +	turns quickly along the span and its load is small.
 +/
enum double near_wake_slow_fraction = 0.1;

/++
 +	How a false solution of the near-wake equations is told (see
 +	leave_false_solution in solve_near_wake_circulation): a section that meets
 +	the air at less than near_wake_attached_angle turned by the near wake by
 +	more than near_wake_largest_turn, radians. The near wake turns an attached
 +	section by a few degrees.
 +/
enum double near_wake_attached_angle = 15.0*std.math.PI/180.0;
/// ditto
enum double near_wake_largest_turn = 20.0*std.math.PI/180.0;

/++
 +	Bound circulation and effective angle of attack of every section of a
 +	blade with the near_wake model.
 +
 +	With the circulation normalised as G = Gamma/((b/2) Omega R), b the blade
 +	length, and u the section speed over Omega R, the Weissinger-L condition
 +	with near-wake trailers is
 +
 +		A G = u (alpha - alpha_0 + delta/(2 pi)),
 +
 +	where alpha is the section angle from the blade-element kinematics, with
 +	the angle its pitch rate adds (see pitch_rate_angle), which
 +	already includes the vortex wake beyond the near wake. The section lift of
 +	the circulation is cl_KJ = (b/c) G/u, with c the chord across the
 +	quarter-chord line, and the effective angle is the one
 +	at which a 2 pi section with offset delta gives it,
 +	alpha_eff = alpha_0 + (cl_KJ - delta)/(2 pi). delta is iterated to
 +	cl_table(alpha_eff) - 2 pi (alpha_eff - alpha_0), so at convergence the
 +	table lift equals the Kutta-Joukowski lift: camber, the Mach and Reynolds
 +	dependence of the slope and stall all reach the circulation and the wake.
 +	The previous step's delta starts the iteration.
 +
 +	Writes aoa_eff and cl_offset in blade_state, and the dimensional
 +	circulation to circulation_model.solved_gamma. conditions holds the
 +	section flow conditions of each chunk, which are fixed during the solve.
 +/
NearWakeSolveStatus solve_near_wake_circulation(BG, BS, RG, RIS)(auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, double near_wake_angle, const ChunkFlowConditions[] conditions) {
	static import std.math;
	import std.math : PI, abs, sqrt, fmax, fmin, isFinite;
	import opencopter.weissingerl : lu_factor, lu_solve;

	auto wl = blade_state.circulation_model;
	wl.ensure(blade, BoundCirculationModel.near_wake, near_wake_angle);

	immutable double omega = rotor_input.angular_velocity;
	immutable double two_pi = 2.0*PI;
	immutable double gamma_scale = std.math.sgn(omega)*0.5*blade.blade_length*rotor.radius*abs(omega);
	immutable size_t num_chunks = blade.chunks.length;
	immutable size_t n = num_chunks*chunk_size;
	auto rhs = wl.scratch_rhs;
	auto g = wl.scratch_g;

	// The seed is restored if the solve fails, so a failed step cannot
	// start the next one from a diverged offset.
	auto work = &wl.work;
	work.reset(n);
	auto seed = work.seed;
	foreach(chunk_idx; 0..num_chunks) seed[chunk_idx*chunk_size..(chunk_idx + 1)*chunk_size] = blade_state.chunks[chunk_idx].cl_offset[];

	// Per-station quantities. k = (b/c)/R turns g/u into a lift coefficient; c
	// is the chord across the quarter-chord line, as u is the wind across it.
	// The circulation is linear in the angle the section is linearized
	// about, lin_aoa, measured from its zero-lift angle lin_alpha_0. In
	// reverse flow (|aoa| > 90 deg) the air meets the trailing edge first:
	// the section is linearized about the reversed flow, with the angle
	// from the reversed chord, aoa - 180 deg, and the reversed section's
	// zero-lift angle, -alpha_0 for a thin section. Mirroring the blade
	// chordwise maps that problem onto the forward one with the circulation
	// unchanged, so the same influence matrix and Kutta-Joukowski relation
	// hold; the trailers' coupling between forward and reversed stations
	// is the forward geometry's.
	auto u = work.u, k_lift = work.k_lift, aoa = work.aoa, alpha_0 = work.alpha_0;
	auto lin_aoa = work.lin_aoa, lin_alpha_0 = work.lin_alpha_0;
	auto reversed = work.reversed;
	auto active = work.active;
	auto delta = work.delta;
	foreach(chunk_idx; 0..num_chunks) {
		immutable Chunk a0 = blade.airfoil.zero_lift_aoa(chunk_idx);
		foreach(k; 0..chunk_size) {
			immutable size_t i = chunk_idx*chunk_size + k;
			immutable double u_p = blade_state.chunks[chunk_idx].u_p[k];
			immutable double u_t = blade_state.chunks[chunk_idx].u_t[k];
			u[i] = sqrt(u_t*u_t + u_p*u_p);
			aoa[i] = blade_state.chunks[chunk_idx].aoa[k] + blade_state.chunks[chunk_idx].aoa_rate[k];
			alpha_0[i] = a0[k];
			reversed[i] = abs(aoa[i]) > 0.5*PI;
			lin_aoa[i] = reversed[i] ? aoa[i] - std.math.copysign(PI, aoa[i]) : aoa[i];
			lin_alpha_0[i] = reversed[i] ? -alpha_0[i] : alpha_0[i];
			k_lift[i] = blade.blade_length/(blade.chunks[chunk_idx].chord[k]*std.math.cos(blade.chunks[chunk_idx].sweep[k])*rotor.radius);
			// Stations with almost no onset flow carry no circulation; see
			// near_wake_min_onset_speed. They are left out of the coupled
			// system, not just given a zero right-hand side, so their
			// circulation is zero and the other stations' equations hold.
			active[i] = u[i] >= near_wake_min_onset_speed;
			// An offset found on the other side of the reversal belongs to
			// the other linearization, so it does not seed this one.
			delta[i] = active[i] && isFinite(seed[i]) && (wl.seed_reversed[i] == reversed[i]) ? seed[i] : 0.0;
		}
	}

	auto aoa_eff = work.aoa_eff, aoa_eff_lin = work.aoa_eff_lin, cl_kj = work.cl_kj, cl_table = work.cl_table, slope = work.slope, residual = work.residual;

	// Stations decoupled from the lifting-line equations: their offset is
	// held, not solved for. See the decoupling stage below.
	auto fixed = work.fixed;

	NearWakeSolveStatus finish(NearWakeSolveStatus status, size_t iterations, double worst_residual, size_t worst) {
		wl.decoupled[] = fixed[];
		wl.last_status = status;
		wl.last_iterations = iterations;
		wl.last_residual = worst_residual;
		wl.last_worst_station = worst;
		if(status == NearWakeSolveStatus.converged) {
			// Publish one consistent state: the circulation, effective angle
			// and offset of the same evaluation.
			foreach(i; 0..n) wl.solved_gamma[i] = gamma_scale*g[i];
			wl.set_quarter_chord_wash(g, u, active);
			foreach(chunk_idx; 0..num_chunks) {
				foreach(k; 0..chunk_size) {
					immutable size_t i = chunk_idx*chunk_size + k;
					blade_state.chunks[chunk_idx].aoa_eff[k] = aoa_eff[i];
					blade_state.chunks[chunk_idx].cl_offset[k] = delta[i];
					wl.seed_reversed[i] = reversed[i];
				}
			}
		} else {
			foreach(chunk_idx; 0..num_chunks) blade_state.chunks[chunk_idx].cl_offset[] = seed[chunk_idx*chunk_size..(chunk_idx + 1)*chunk_size];
		}
		return status;
	}

	foreach(i; 0..n) {
		if(!isFinite(u[i]) || !isFinite(aoa[i])) {
			g[] = 0;
			return finish(NearWakeSolveStatus.nonfinite, 0, double.nan, i);
		}
	}

	enum double slope_probe = 1.0e-5;

	size_t nonfinite_station = size_t.max;

	double u_max = 0;
	foreach(i; 0..n) if(active[i]) u_max = fmax(u_max, u[i]);
	auto offset_bound = work.offset_bound;
	foreach(i; 0..n) offset_bound[i] = active[i] ? near_wake_max_cl_offset*fmax(1.0, u_max/u[i]) : 0.0;

	// Residual cl_table(alpha_eff) - cl_KJ at offsets d, with the circulation
	// in g. Returns the sum of squares over the stations solved for (not the
	// decoupled ones), or NaN with nonfinite_station set.
	double evaluate(const double[] d, bool with_slope) {
		foreach(i; 0..n) rhs[i] = active[i] ? u[i]*(lin_aoa[i] - lin_alpha_0[i] + d[i]/two_pi) : 0.0;
		wl.solve_active(rhs, active, g);
		double sum_sq = 0;
		foreach(chunk_idx; 0..num_chunks) {
			Chunk a_eff;
			foreach(k; 0..chunk_size) {
				immutable size_t i = chunk_idx*chunk_size + k;
				if(!isFinite(g[i])) { nonfinite_station = i; return double.nan; }
				if(active[i]) {
					cl_kj[i] = k_lift[i]*g[i]/u[i];
					aoa_eff_lin[i] = lin_alpha_0[i] + (cl_kj[i] - d[i])/two_pi;
					aoa_eff[i] = reversed[i] ? wrap_angle(aoa_eff_lin[i] + PI) : aoa_eff_lin[i];
				} else {
					// No circulation and negligible lift: the section keeps
					// its kinematic angle.
					cl_kj[i] = 0.0;
					aoa_eff_lin[i] = lin_aoa[i];
					aoa_eff[i] = aoa[i];
				}
				a_eff[k] = aoa_eff[i];
			}
			// Only lift enters the residual.
			immutable Chunk C_l = blade.airfoil.compute_lift(chunk_idx, a_eff, conditions[chunk_idx]);
			Chunk C_l_probe;
			if(with_slope) {
				Chunk a_probe = a_eff[] + slope_probe;
				C_l_probe = blade.airfoil.compute_lift(chunk_idx, a_probe, conditions[chunk_idx]);
			}
			foreach(k; 0..chunk_size) {
				immutable size_t i = chunk_idx*chunk_size + k;
				cl_table[i] = C_l[k];
				if(!active[i]) { residual[i] = 0; slope[i] = 0; continue; }
				// Checked explicitly: fmax would pass over a NaN.
				if(!isFinite(cl_table[i]) || !isFinite(cl_kj[i])) { nonfinite_station = i; return double.nan; }
				residual[i] = cl_table[i] - cl_kj[i];
				if(!fixed[i]) sum_sq += residual[i]*residual[i];
				if(with_slope) {
					slope[i] = (C_l_probe[k] - C_l[k])/slope_probe;
					if(!isFinite(slope[i])) slope[i] = 0;
				}
			}
		}
		return sum_sq;
	}

	// Newton iteration on the offsets. cl_KJ is linear in them,
	// cl_KJ = c0 + M delta with M_ij = k_i D_ij u_j/(2 pi u_i), D the inverse
	// of the circulation system; alpha_eff = alpha_0 + (cl_KJ - delta)/(2 pi);
	// so the Jacobian of the residual is S (M - I)/(2 pi) - M, S the table
	// slopes. Past stall the slopes are negative and the stations strongly
	// coupled, where a station-by-station update fails to converge.
	const D = wl.active_inverse(active);
	// M is fixed for the solve; only the slopes change between iterations.
	auto M = work.M;
	foreach(i; 0..n) {
		if(!active[i]) continue;
		foreach(j; 0..n) if(active[j]) M[i*n + j] = k_lift[i]*D[i][j]*u[j]/(two_pi*u[i]);
	}
	auto trial = work.trial;
	auto fallback = work.fallback;

	// Each section's offset as if it saw no induced flow: cl_table at its
	// kinematic angle less the linear lift there. It puts every station on
	// the branch of the polar its kinematic angle is on.
	// A section is separated where the table slope is not positive, or where
	// its lift is far from linear: an offset from the linear lift of more
	// than half the larger of the two. (Past stall a polar's slope can turn
	// positive again, toward 45 deg.) Compressibility alone raises the
	// attached slope well below that.
	static bool separated(double cl_table, double linear_lift, double slope) {
		return !(slope > 0.0) || abs(cl_table - linear_lift) > 0.5*fmax(abs(cl_table), abs(linear_lift));
	}
	// Only a solve that fails from the last step's offsets needs them.
	double[] polar_offset;
	bool[] kinematic_separated;
	void compute_polar_offsets() {
		polar_offset = work.polar_offset;
		kinematic_separated = work.kinematic_separated;
		foreach(chunk_idx; 0..num_chunks) {
			Chunk a_kin;
			foreach(k; 0..chunk_size) a_kin[k] = aoa[chunk_idx*chunk_size + k];
			Chunk a_probe = a_kin[] + slope_probe;
			immutable Chunk C_l = blade.airfoil.compute_lift(chunk_idx, a_kin, conditions[chunk_idx]);
			immutable Chunk C_l_probe = blade.airfoil.compute_lift(chunk_idx, a_probe, conditions[chunk_idx]);
			foreach(k; 0..chunk_size) {
				immutable size_t i = chunk_idx*chunk_size + k;
				immutable double linear = two_pi*(lin_aoa[i] - lin_alpha_0[i]);
				immutable double d0 = C_l[k] - linear;
				polar_offset[i] = active[i] && isFinite(d0) ? fmax(-offset_bound[i], fmin(offset_bound[i], d0)) : 0.0;
				kinematic_separated[i] = separated(C_l[k], linear, (C_l_probe[k] - C_l[k])/slope_probe);
			}
		}
	}

	size_t total_iterations = 0;
	double last_worst_residual = double.nan;
	size_t last_worst = 0;

	// Newton iteration from the offsets in delta, for the stations not decoupled.
	NearWakeSolveStatus iterate() {
		size_t m = 0;
		foreach(i; 0..n) if(active[i] && !fixed[i]) work.index[m++] = i;
		const size_t[] index = work.index[0..m];
		auto J = work.jacobian(m);
		auto pivot = work.pivot[0..m];
		auto step = work.step[0..m];

		// The loop leaves residual, slope and the table lift describing the
		// final offsets, for the next round's selection: the last iteration
		// stops right after evaluating them.
		foreach(iteration; 0..blade.near_wake.max_iterations) {
			total_iterations++;
			// The decoupled stations' residuals are not driven to zero.
			immutable double sum_sq = evaluate(delta, true);
			if(!isFinite(sum_sq)) return NearWakeSolveStatus.nonfinite;

			double worst_residual = 0;
			size_t worst = m > 0 ? index[0] : 0;
			foreach(i; index) {
				if(abs(residual[i]) > worst_residual) {
					worst_residual = abs(residual[i]);
					worst = i;
				}
			}
			last_worst_residual = worst_residual;
			last_worst = worst;
			if(worst_residual <= blade.near_wake.tolerance) return NearWakeSolveStatus.converged;
			if(iteration + 1 == blade.near_wake.max_iterations) break;

			// The plain update delta <- cl_table - 2 pi (alpha_eff - alpha_0),
			// kept for when the Newton step cannot be used.
			foreach(i; 0..n) fallback[i] = active[i] ? cl_table[i] - two_pi*(aoa_eff_lin[i] - lin_alpha_0[i]) - delta[i] : 0.0;

			foreach(r, i; index) {
				foreach(c, j; index) {
					immutable double M_ij = M[i*n + j];
					J[r][c] = slope[i]*(M_ij - (i == j ? 1.0 : 0.0))/two_pi - M_ij;
				}
				step[r] = -residual[i];
			}
			lu_factor(J, pivot);
			lu_solve(J, pivot, step);
			immutable bool newton_ok = step.all!(v => isFinite(v));

			// Backtracking on the sum of squared residuals; the plain update if
			// no Newton step reduces it.
			bool accepted = false;
			if(newton_ok) {
				double t = 1.0;
				foreach(attempt; 0..8) {
					trial[] = delta[];
					foreach(r, i; index) trial[i] = fmax(-offset_bound[i], fmin(offset_bound[i], delta[i] + t*step[r]));
					immutable double trial_sq = evaluate(trial, false);
					if(isFinite(trial_sq) && trial_sq < (1.0 - 1.0e-4*t)*sum_sq) {
						delta[] = trial[];
						accepted = true;
						break;
					}
					t *= 0.5;
				}
			}
			if(!accepted) {
				foreach(i; index) delta[i] = fmax(-offset_bound[i], fmin(offset_bound[i], delta[i] + 0.5*fallback[i]));
			}
		}
		return NearWakeSolveStatus.iteration_limit;
	}

	// The coupled equations can also have a false solution, on the far side of
	// the polar: the near wake turns a section that meets the air at a few
	// degrees by tens of degrees, past stall, and the lift there holds the
	// circulation that turns it. The last step's offsets then keep the blade
	// on it. This is the largest turn of a section that meets the air at less
	// than near_wake_attached_angle.
	double largest_turn() {
		double turn = 0;
		foreach(i; 0..n) {
			if(!active[i] || u[i] < near_wake_slow_fraction*u_max || abs(lin_aoa[i]) > near_wake_attached_angle) continue;
			turn = fmax(turn, abs(aoa_eff_lin[i] - lin_aoa[i]));
		}
		return turn;
	}
	// Given such a solution, looks for another from the sections' own polar
	// offsets and from none, and takes one that turns them half as much.
	void leave_false_solution() {
		immutable double turn = largest_turn();
		if(turn <= near_wake_largest_turn) return;
		auto found = work.kept;
		found[] = delta[];
		compute_polar_offsets();
		foreach(start; 0..2) {
			if(start == 0) delta[] = polar_offset[];
			else delta[] = 0;
			if(iterate() == NearWakeSolveStatus.converged && largest_turn() < 0.5*turn) return;
		}
		delta[] = found[];
		iterate();
	}

	// Past stall, with negative slopes, the solve can have more than one
	// solution and the iteration can stall in a local minimum of the
	// residual: a station settling on a different branch of the polar from
	// its neighbours. The solve is tried in stages:
	//
	// 1. from the last step's offsets;
	// 2. from the sections' own polar offsets;
	// 3. with separated stations decoupled. A station separated at its
	//    kinematic angle or where the last stage stopped (see separated)
	//    whose own equation still fails keeps its polar offset and drops out
	//    of the unknowns. It still sheds its circulation into the trailers
	//    and is still induced on by the others; only its own equation, which
	//    past stall is what admits several solutions, is no longer solved. A
	//    lifting line is no model of separated flow, and a decoupled
	//    station's load is its polar's at the angle the rest of the blade
	//    gives it. Each round decouples the worst of them, those within a
	//    factor of four of the largest separated residual, and goes on from
	//    the last offsets; the last round decouples every separated station,
	//    failing or not, since decoupling some can leave a neighbour with no
	//    solution where the table's slope changes abruptly. When no
	//    separated station is left failing, a round decouples the worst
	//    failing slow stations instead (see near_wake_slow_fraction): next
	//    to the reverse-flow boundary, once their separated neighbours are
	//    out. When only attached stations fail, the round instead restarts
	//    them once from their polar offsets, with the decoupled set kept;
	//    after that, or with none decoupled, the rounds that remain go on
	//    from the last offsets.
	//    A station can separate during the last round itself; further rounds
	//    like the last go on while they find a station to decouple. A solve
	//    that still fails is reported.
	//
	// Stations are decoupled only after a coupled solve fails, not classified
	// as separated up front: separation is judged at the kinematic angle
	// before the solve, and a station past stall there may be attached at
	// its effective angle once the near wake's downwash is in. Decoupling
	// those stations from the start was measured on the H-34 subset (27
	// points, mu 0.46 to 1.06): about 30% less solver time, but every point's
	// loads changed (C_T by 1.8% median, 10% at most; the 1/rev hinge moment
	// by up to 16% of the mean).
	enum size_t num_coupled_starts = 2;
	enum size_t num_decoupling_rounds = 8;
	bool restarted_free = false;
	enum size_t num_stages = num_coupled_starts + num_decoupling_rounds;
	// Each round past num_stages decouples at least one station, so there are
	// at most n of them.
	for(size_t stage = 0; stage < num_stages + n; stage++) {
		if(stage == 1) {
			compute_polar_offsets();
			delta[] = polar_offset[];
		}
		if(stage >= num_coupled_starts) {
			// The candidates, from the last stage's final offsets: the
			// separated stations that still fail (on the last round and
			// after, every separated station, failing or not: decoupling some
			// can leave a neighbour without a solution where the table's
			// slope changes abruptly); if there are none, the failing slow
			// ones.
			immutable bool last_round = stage + 1 >= num_stages;
			bool separated_candidate(size_t i) {
				if(!active[i] || fixed[i]) return false;
				if(!last_round && abs(residual[i]) <= blade.near_wake.tolerance) return false;
				return kinematic_separated[i] || separated(cl_table[i], two_pi*(aoa_eff_lin[i] - lin_alpha_0[i]), slope[i]);
			}
			bool slow_candidate(size_t i) {
				return active[i] && !fixed[i] && u[i] < near_wake_slow_fraction*u_max
					&& abs(residual[i]) > blade.near_wake.tolerance;
			}
			bool take_separated = false;
			foreach(i; 0..n) if(separated_candidate(i)) take_separated = true;
			bool candidate(size_t i) { return take_separated ? separated_candidate(i) : slow_candidate(i); }

			bool found = false;
			double worst_candidate = 0;
			foreach(i; 0..n) {
				if(!candidate(i)) continue;
				found = true;
				worst_candidate = fmax(worst_candidate, abs(residual[i]));
			}
			bool changed = false;
			if(found) {
				// The worst first, within a factor of four of the largest
				// residual; on the last round and after, all of them.
				foreach(i; 0..n) {
					if(!candidate(i) || !(last_round || abs(residual[i]) >= 0.25*worst_candidate)) continue;
					fixed[i] = true;
					delta[i] = polar_offset[i];
					changed = true;
				}
			} else if(!restarted_free && fixed.canFind(true)) {
				// Only attached stations fail, typically stuck on a breakpoint
				// of a tabulated polar: restart them once from their polar
				// offsets. With none decoupled that would repeat the second
				// stage.
				restarted_free = true;
				changed = true;
				foreach(i; 0..n) if(active[i] && !fixed[i]) delta[i] = polar_offset[i];
			} else if(!last_round) {
				// Only attached stations fail and there is nothing left to
				// decouple or restart. On a breakpoint of a tabulated polar
				// the Newton step can fail there, and the plain update closes
				// in at its slower rate: go on from the last offsets for the
				// rounds that remain.
				changed = true;
			}
			if(!changed) break;
		}

		immutable status = iterate();
		if(status == NearWakeSolveStatus.nonfinite) return finish(status, total_iterations, double.nan, nonfinite_station);
		if(status == NearWakeSolveStatus.converged) {
			if(stage == 0) leave_false_solution();
			return finish(status, total_iterations, last_worst_residual, last_worst);
		}
	}
	return finish(NearWakeSolveStatus.iteration_limit, total_iterations, last_worst_residual, last_worst);
}

/++
 +	A near_wake circulation solve that did not converge. The step that
 +	raised it has not updated the wake or the inflow, and the blade's
 +	lift-offset seed is left as it was before the step; the blade and rotor
 +	loads of that step are incomplete and must not be used.
 +/
class NearWakeSolveError : Exception {
	NearWakeSolveStatus status;
	size_t rotor_idx, blade_idx, step, station, iterations;
	double residual;

	this(NearWakeSolveStatus status, size_t rotor_idx, size_t blade_idx, size_t step, size_t station, double residual, size_t iterations, string file = __FILE__, size_t line = __LINE__) {
		import std.format : format;
		this.status = status;
		this.rotor_idx = rotor_idx;
		this.blade_idx = blade_idx;
		this.step = step;
		this.station = station;
		this.residual = residual;
		this.iterations = iterations;
		super(format("near-wake circulation solve failed (%s): rotor %s, blade %s, step %s, worst station %s, residual %g after %s iterations",
			status, rotor_idx, blade_idx, step, station, residual, iterations), file, line);
	}
}

//extern (C++) void compute_blade_properties(BG, BS, RG, RIS, RS, AS, I, W)(auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, auto ref RS rotor_state, auto ref AS ac_state, I inflow, auto ref W wake, double time, double dt, size_t rotor_idx, size_t blade_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
void compute_blade_properties(BG, BS, RG, RIS, RS, AS, W)   (auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, auto ref RS rotor_state, auto ref AS ac_state, auto ref W wake, double dt, size_t rotor_idx, size_t blade_idx, immutable Atmosphere atmo, size_t iteration, bool trackBWIevents, bool converged)
	if(is_blade_geometry!BG && is_blade_state!BS && is_rotor_geometry!RG && is_rotor_input_state!RIS && is_rotor_state!RS && is_aircraft_state!AS && is_wake!W)
{
	version(LDC) pragma(inline, true);
	version(GNU) pragma(inline, true);

	static import std.math;

	import std.stdio : writeln;
	// The interactions are read in the converged revolutions only (below).
	immutable bool track_interactions = trackBWIevents && converged;

	debug writeln("SOS: ", atmo.speed_of_sound);
	debug writeln("density: ", atmo.density);
	debug writeln("dynamic_viscosity: ", atmo.dynamic_viscosity);

	debug writeln("rotor state frame name: ", rotor_state.inflow_model.frame.name);

	// The blade's own trailers act on it only beyond the near wake, which its
	// Weissinger-L circulation represents.
	immutable size_t own_trailer_skip = near_wake_skip_chunks(blade.near_wake.angle, rotor_input.angular_velocity, dt);

	// Inflow is measured in the aerodynamic frame, the blade frame without
	// feathering, because theta is measured from the hub plane. See
	// aerodynamic_frame.
	immutable AerodynamicFrame aero_frame = aerodynamic_frame(blade.frame.global_matrix, blade.frame.inverse_global_matrix, rotor.frame.global_matrix);
	
	// Optional per-blade inputs (blade deflection API) override the pitch and
	// flapping rate and add elastic deflection velocities and twist.
	immutable double pitch_val = rotor_input.effective_pitch(blade_idx);
	immutable double flapping_rate = rotor_input.effective_flapping_rate(blade_idx);
	immutable double pitch_rate = rotor_input.pitch_rate(blade_idx);

	//writeln("blade_idx = ", blade_idx);
	immutable rotor_to_global = rotor.frame.global_matrix;
	immutable global_to_rotor = rotor.frame.inverse_global_matrix;
	immutable omega = rotor_input.angular_velocity;
	immutable tip_speed = rotor.radius*abs(omega);
	immutable rotation_sign = chordwise_rotation_sign(aero_frame, rotor_to_global, global_to_rotor, omega);
	// The loads below are components in this frame; their consumers (the hub
	// loads, the inflow) read it from here.
	*blade_state.load_frame = BladeLoadFrame(aero_frame, rotation_sign);

	// Every velocity source acts on the blade through this field.
	auto field = velocity_field(ac_state, wake);

	// The trailed vortices' velocity varies across the chord where one passes
	// close by, so it is taken at several chordwise points.
	immutable size_t chord_samples = blade.near_wake.samples;
	auto gust_lift = new Chunk[blade.chunks.length];
	foreach(ref lift; gust_lift) lift[] = 0;
	// Pitch of the sections across the quarter-chord line, from the hub plane.
	auto section_pitch = new Chunk[blade.chunks.length];
	// Turn of the wind at the sections' lift from that of their circulation.
	auto gust_turning = new Chunk[blade.chunks.length];
	foreach(ref turning; gust_turning) turning[] = 0;

	foreach(chunk_idx; 0..blade.chunks.length) {
		immutable Chunk cos_sweep = cos(blade.chunks[chunk_idx].sweep);
		//writeln("\t Chunk idx = ", chunk_idx);
		// The rotors' filaments (the blade's own trailers beyond its near
		// wake), then the wings and the fuselage, then the freestream; the
		// shed wake and the other blades' bound vortices are kept apart for
		// shed_u_p.
		VelocityQuery query = { receiver: Receiver.blade, rotor_idx: rotor_idx, blade_idx: blade_idx, chunk_idx: chunk_idx, own_trailer_skip: own_trailer_skip, track_bwi: track_interactions };
		immutable Chunk x = blade_state.chunks[chunk_idx].x[];
		immutable Chunk y = blade_state.chunks[chunk_idx].y[];
		immutable Chunk z = blade_state.chunks[chunk_idx].z[];

		// Elastic twist from a blade input adds to the geometric twist.
		Chunk twist = blade.chunks[chunk_idx].twist[];
		if(auto twist_deflection = rotor_input.station_input!"twist_deflection"(blade_idx, chunk_idx)) {
			twist[] += (*twist_deflection)[];
		}

		auto wake_global_vel = Vector!(4, Chunk)(0);
		auto global_gust_moment = Vector!(4, Chunk)(0);
		auto global_gust_turning = Vector!(4, Chunk)(0);
		if(chord_samples > 1) {
			immutable Chunk chord = blade.chunks[chunk_idx].chord[]*rotor.radius;
			immutable Chunk pitch = pitch_val + twist[];
			auto gust = chordwise_gust(field, query, aero_frame, x, y, z, chord, pitch, rotation_sign, chord_samples);
			wake_global_vel = gust.velocity;
			global_gust_moment = gust.moment;
			foreach(k; 0..3) global_gust_turning[k][] = gust.turning[k][] - gust.velocity[k][];
			if(track_interactions) track_blade_vortex_interactions(wake, x, y, z, ac_state, rotor_idx, blade_idx, chunk_idx, own_trailer_skip);
		} else {
			wake_global_vel = field.velocity_at(query, x, y, z, Sources.rotor_trailed);
		}
		immutable body_vel = field.velocity_at(query, x, y, z, cast(Sources)(Sources.wings | Sources.fuselage));
		foreach(k; 0..3) wake_global_vel[k][] += body_vel[k][];
		auto shed_wake_global_vel = field.velocity_at(query, x, y, z, Sources.rotor_shed);
		field.add(query, Sources.freestream, x, y, z, wake_global_vel);

		immutable total_vel_vec = aero_frame.to_local * wake_global_vel;  // back corrected!!
		immutable shed_vel_vec = aero_frame.to_local * shed_wake_global_vel; // back corrected!!

		blade_state.chunks[chunk_idx].blade_local_vel = total_vel_vec;

		// Shaft rotation gives the section velocity Omega cross r about the hub.
		auto section_position = Vector!(4, Chunk)(1);
		section_position[0][] = blade_state.chunks[chunk_idx].x[];
		section_position[1][] = blade_state.chunks[chunk_idx].y[];
		section_position[2][] = blade_state.chunks[chunk_idx].z[];
		immutable lever = global_to_rotor*section_position;
		auto rotational_velocity = Vector!(4, Chunk)(0);
		rotational_velocity[0][] = -omega*lever[1][];
		rotational_velocity[1][] = omega*lever[0][];
		// The blade's own motion in its frame: the pitch rate carries a quarter
		// chord that is off the pitch axis with it, and a blade input may give
		// the elastic lag velocity of the section (over Omega R, positive toward
		// the leading edge).
		auto blade_velocity = Vector!(4, Chunk)(0);
		immutable offset = pitched_offset(blade.chunks[chunk_idx].xi, pitch_val, rotation_sign);
		blade_velocity[1][] = -rotation_sign*pitch_rate*rotor.radius*offset[1][];
		blade_velocity[2][] = rotation_sign*pitch_rate*rotor.radius*offset[0][];
		if(auto lag_velocity = rotor_input.station_input!"lag_velocity"(blade_idx, chunk_idx)) {
			blade_velocity[1][] += rotation_sign*tip_speed*(*lag_velocity)[];
		}
		immutable relative_vel = total_vel_vec + shed_vel_vec - aero_frame.to_local*(rotor_to_global*rotational_velocity) - blade_velocity;

		immutable SweptAxes axes = swept_axes(blade.chunks[chunk_idx].sweep, pitch_val, rotation_sign);
		immutable span = axes.along;
		immutable projected_vel = relative_vel - span*relative_vel.dot(span);
		immutable shed_projected_vel = shed_vel_vec - span*shed_vel_vec.dot(span);
		blade_state.chunks[chunk_idx].projected_vel = projected_vel;

		// The component across the quarter chord is positive for rotation in still air.
		immutable Chunk u_t = -rotation_sign*projected_vel.dot(axes.across)[]/tip_speed;
		immutable Chunk u_p_air = -projected_vel.dot(axes.normal)[]/tip_speed;

		// The noncirculatory lift of the gust, C_l = 2 pi b/U^2 dM/dt with b the
		// semichord across the quarter-chord line and M gust_moment.
		immutable Chunk gust_moment = (aero_frame.to_local*global_gust_moment).dot(axes.normal);
		if(chord_samples > 1) foreach(e; 0..chunk_size) {
			immutable double before = blade_state.chunks[chunk_idx].gust_moment[e];
			if(isFinite(before) && u_t[e] > 0.1) {
				immutable double U = tip_speed*u_t[e];
				gust_lift[chunk_idx][e] = 2.0*PI*0.5*rotor.radius*blade.chunks[chunk_idx].chord[e]*cos_sweep[e]/(U*U)*(gust_moment[e] - before)/dt;
			}
		}
		blade_state.chunks[chunk_idx].gust_moment[] = gust_moment[];
		blade_state.chunks[chunk_idx].shed_u_p[] = shed_projected_vel.dot(axes.normal)[]/tip_speed;

		// The section's flapping velocity, (r - e) beta_dot about a hinge at
		// e = flap_hinge_offset, moves the blade up through the air, which adds
		// to the downward relative flow. A blade input may override the
		// flapping rate and add the elastic flap velocity of the section
		// (positive up, over Omega R).
		Chunk u_p_flap = (flapping_rate/abs(rotor_input.angular_velocity))*(blade.chunks[chunk_idx].r[] - rotor_input.flap_hinge_offset);
		if(auto flap_velocity = rotor_input.station_input!"flap_velocity"(blade_idx, chunk_idx)) {
			u_p_flap[] += (*flap_velocity)[];
		}
		immutable Chunk spanwise_flap = u_p_flap[]*axes.along[2][];
		u_p_flap[] *= axes.normal[2][];

		// The section across the quarter-chord line. A twist about the line turns
		// the section out of the whole wind, but meets only its component across
		// the line, slower by cos_sweep.
		immutable Chunk theta = (axes.pitch[] + twist[])[] + twist[]*(1.0/cos_sweep[] - 1.0);
		section_pitch[chunk_idx][] = theta[];
		immutable SectionKinematics kinematics = section_kinematics(u_p_air, u_t, theta, u_p_flap);
		immutable Chunk u_p = kinematics.u_p;

		immutable Chunk turning_upwash = (aero_frame.to_local*global_gust_turning).dot(axes.normal)[]/tip_speed;
		gust_turning[chunk_idx] = gust_turning_angle(u_p, u_t, turning_upwash);

		blade_state.chunks[chunk_idx].u_p[] = u_p[];
		blade_state.chunks[chunk_idx].u_t[] = u_t[];
		blade_state.chunks[chunk_idx].u_r[] = relative_vel.dot(span)[]/tip_speed - spanwise_flap[];
		blade_state.chunks[chunk_idx].theta[] = pitch_val + twist[];
		blade_state.chunks[chunk_idx].inflow_angle[] = kinematics.inflow_angle[];
		blade_state.chunks[chunk_idx].aoa[] = kinematics.aoa[];

		// The rates of the pitch and the elastic twist. The section is half a chord
		// long along the wind from its quarter to its three-quarter chord however it
		// is swept, so its velocity there needs no factor of the sweep.
		Chunk theta_dot = pitch_rate;
		if(auto twist_rate = rotor_input.station_input!"twist_rate"(blade_idx, chunk_idx)) {
			theta_dot[] += (*twist_rate)[];
		}
		theta_dot[] /= abs(omega);
		blade_state.chunks[chunk_idx].aoa_rate = pitch_rate_angle(u_p, u_t, kinematics.aoa, blade.chunks[chunk_idx].chord, theta_dot);

		debug writeln("aoa: ", blade_state.chunks[chunk_idx].aoa);
		debug writeln("inflow_angle: ", kinematics.inflow_angle);
	}

	// Section conditions for the airfoil model, fixed for the rest of the
	// step. chord and r are normalized by the rotor radius. Atmosphere's
	// constructor derives the kinematic viscosity; without one,
	// Reynolds-dependent models use their reference value.
	immutable double kinematic_viscosity = atmo.kinematic_viscosity;
	auto section_conditions = new ChunkFlowConditions[blade.chunks.length];
	foreach(chunk_idx, ref conditions; section_conditions) {
		immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
		immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];
		Chunk u_squared = u_t[]*u_t[] + u_p[]*u_p[];
		immutable Chunk dimensional_u_inf = sqrt(u_squared)[]*tip_speed;

		conditions.mach[] = dimensional_u_inf[]/atmo.speed_of_sound;
		if(kinematic_viscosity > 0.0 && isFinite(kinematic_viscosity)) {
			immutable Chunk cos_sweep = cos(blade.chunks[chunk_idx].sweep);
			conditions.reynolds[] = dimensional_u_inf[]*blade.chunks[chunk_idx].chord[]*cos_sweep[]*(rotor.radius/kinematic_viscosity);
		} else {
			conditions.reynolds[] = double.nan;
		}
		conditions.tip_relief_dmach = blade.airfoil.tip_relief_dmach(blade.chunks[chunk_idx].r, blade.chunks[chunk_idx].chord);
	}

	// The Weissinger-L trailers end where the blade's own free-wake trailers
	// start acting on it, a whole number of wake chunks behind it.
	{
		immutable status = solve_near_wake_circulation(blade, blade_state, rotor, rotor_input, own_trailer_skip*chunk_size*abs(omega)*dt, section_conditions);
		if(status != NearWakeSolveStatus.converged) {
			auto wl = blade_state.circulation_model;
			throw new NearWakeSolveError(status, rotor_idx, blade_idx, iteration, wl.last_worst_station, wl.last_residual, wl.last_iterations);
		}
	}

	auto moment_x = new Chunk[blade.chunks.length];
	foreach(chunk_idx; 0..blade.chunks.length) {
		immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
		immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];

		immutable Chunk u_squared = (u_t[]*u_t[] + u_p[]*u_p[]);
		immutable Chunk u_inf = sqrt(u_squared);
		immutable Chunk dimensional_u_inf = u_inf[]*tip_speed;

		// Circulation and effective angle from the near-wake solve above.
		Chunk gamma;
		gamma[] = blade_state.circulation_model.solved_gamma[chunk_idx*chunk_size..(chunk_idx + 1)*chunk_size];

		debug writeln("aoa_eff: ", blade_state.chunks[chunk_idx].aoa_eff);
		debug writeln("aoa_0: ", blade.airfoil.zero_lift_aoa(chunk_idx)[]);

		auto af_coefficients = blade.airfoil.compute_coefficients(chunk_idx, blade_state.chunks[chunk_idx].aoa_eff, section_conditions[chunk_idx]);
		af_coefficients.C_l[] += gust_lift[chunk_idx][];

		blade_state.chunks[chunk_idx].d_gamma[] = blade_state.chunks[chunk_idx].gamma[] - gamma[];
		blade_state.chunks[chunk_idx].gamma[] = gamma[];

		// The friction coefficient of yawed flow is the section's drag at zero lift.
		immutable Chunk C_d0 = blade.airfoil.yawed_flow == YawedFlow.friction ? blade.airfoil.zero_lift_drag(chunk_idx, section_conditions[chunk_idx]) : af_coefficients.C_d;
		immutable YawedFlowTerms yawed = yawed_flow_terms(blade.airfoil.yawed_flow, af_coefficients.C_d, C_d0, u_p, u_t, blade_state.chunks[chunk_idx].u_r, blade.chunks[chunk_idx].chord);
		// The lift is normal to the wind at the bound vortex, which the
		// near wake turns by its downwash at the quarter chord. aoa_eff is
		// not that angle: it has the downwash at the three-quarter chord,
		// where the circulation is set and the trailers act more strongly,
		// and the pitch rate, which changes the circulation but not the
		// direction of the wind. Likewise the trailed vortices' velocity, which
		// varies over the chord, is taken by its mean over the bound vorticity.
		immutable Chunk near_wake_wash = blade_state.circulation_model.quarter_chord_wash[chunk_idx*chunk_size..(chunk_idx + 1)*chunk_size];
		immutable Chunk aoa_wind = blade_state.chunks[chunk_idx].aoa[] - near_wake_wash[] - gust_turning[chunk_idx][];
		immutable SectionForces forces = section_forces(u_p, u_t, af_coefficients.C_l, yawed.C_d, blade.chunks[chunk_idx].chord, section_pitch[chunk_idx], aoa_wind);
		immutable Chunk dC_L = forces.dC_L;
		immutable Chunk dC_D = forces.dC_D;
		immutable Chunk dC_M = steady_sectional_model(u_p, u_t, af_coefficients.C_m, blade.chunks[chunk_idx].chord)[];
		blade_state.chunks[chunk_idx].dC_M[] = dC_M[];

		blade_state.chunks[chunk_idx].dC_l[] = af_coefficients.C_l[];
		blade_state.chunks[chunk_idx].dC_d[] = af_coefficients.C_d[];

		blade_state.chunks[chunk_idx].dC_L_dot = (dC_L[] - blade_state.chunks[chunk_idx].dC_L[])/dt;
		blade_state.chunks[chunk_idx].dC_L[] = dC_L[];
		blade_state.chunks[chunk_idx].dC_D[] = dC_D[];

		immutable Chunk cos_inflow = forces.cos_inflow;
		immutable Chunk sin_inflow = forces.sin_inflow;

		// Force normal to the chord and along it (positive toward the trailing
		// edge): lift and drag act on the effective wind, which meets the chord
		// at aoa_wind.
		immutable Chunk cos_aoa_eff = cos(aoa_wind);
		immutable Chunk sin_aoa_eff = sin(aoa_wind);
		immutable Chunk dC_N = dC_L[]*cos_aoa_eff[] + dC_D[]*sin_aoa_eff[];
		immutable Chunk dC_c = dC_D[]*cos_aoa_eff[] - dC_L[]*sin_aoa_eff[];

		// The section's forces lie across the quarter-chord line and the yawed
		// flow's along it; turn them to the frame's axes.
		immutable SweptAxes axes = swept_axes(blade.chunks[chunk_idx].sweep, pitch_val, rotation_sign);
		immutable Chunk dC_T = forces.dC_T[]*axes.normal[2][] + yawed.dC_R[]*axes.along[2][];
		immutable Chunk dC_Db = forces.dC_Db[]*axes.across[1][] - rotation_sign*(forces.dC_T[]*axes.normal[1][] + yawed.dC_R[]*axes.along[1][]);
		immutable Chunk dC_R = yawed.dC_R[]*axes.along[0][] + forces.dC_T[]*axes.normal[0][] - rotation_sign*forces.dC_Db[]*axes.across[0][];
		// The lift's part and the rest.
		immutable Chunk dC_Db_induced = dC_L[]*(sin_inflow[]*axes.across[1][] - rotation_sign*cos_inflow[]*axes.normal[1][]);
		immutable Chunk dC_Db_profile = dC_D[]*(cos_inflow[]*axes.across[1][] + rotation_sign*sin_inflow[]*axes.normal[1][]) - rotation_sign*yawed.dC_R[]*axes.along[1][];

		blade_state.chunks[chunk_idx].dC_T_dot = (dC_T[] - blade_state.chunks[chunk_idx].dC_T[])/dt;
		blade_state.chunks[chunk_idx].dC_T[] = dC_T[];
		blade_state.chunks[chunk_idx].dC_Db[] = dC_Db[];
		blade_state.chunks[chunk_idx].dC_R[] = dC_R[];
		blade_state.chunks[chunk_idx].dC_Db_induced[] = dC_Db_induced[];
		blade_state.chunks[chunk_idx].dC_Db_profile[] = dC_Db_profile[];
		blade_state.chunks[chunk_idx].dC_N[] = dC_N[];
		blade_state.chunks[chunk_idx].dC_c[] = dC_c[];

		// Moments about the hub, from where the quarter chord is: past an
		// offset hinge, swept, or bent.
		// Not in place: LDC 1.43 can get x[] = (x[] - a)/b wrong at -O3.
		auto from_hub = Vector!(4, Chunk)(0);
		immutable hub = rotor.frame.global_position;
		from_hub[0][] = (blade_state.chunks[chunk_idx].x[] - hub[0])/rotor.radius;
		from_hub[1][] = (blade_state.chunks[chunk_idx].y[] - hub[1])/rotor.radius;
		from_hub[2][] = (blade_state.chunks[chunk_idx].z[] - hub[2])/rotor.radius;
		immutable arm = aero_frame.to_local*from_hub;
		// The section's own moment acts about its quarter-chord line, nose up
		// about the direction outboard for rotation along the frame's y.
		immutable Chunk couple = dC_M[]*blade.chunks[chunk_idx].chord[]*cos(blade.chunks[chunk_idx].sweep)[];
		blade_state.chunks[chunk_idx].dC_My[] = dC_T[]*arm[0][] - dC_R[]*arm[2][] - rotation_sign*couple[]*axes.along[1][];
		blade_state.chunks[chunk_idx].dC_Mz[] = dC_Db[]*arm[0][] + rotation_sign*dC_R[]*arm[1][] - couple[]*axes.along[2][];
		moment_x[chunk_idx][] = -dC_T[]*arm[1][] - rotation_sign*dC_Db[]*arm[2][] - rotation_sign*couple[]*axes.along[0][];

	}

	blade_state.chunks[$-1].d_gamma[$-1] = 0;
	blade_state.chunks[0].d_gamma[0] = 0;

	blade_state.C_T = integrate_trapaziodal!"dC_T"(blade_state, blade);
	blade_state.C_Mz = integrate_trapaziodal!"dC_Mz"(blade_state, blade);
	blade_state.C_My = integrate_trapaziodal!"dC_My"(blade_state, blade);
	blade_state.C_Mx = integrate_trapaziodal(moment_x, blade);

	blade_state.C_L = integrate_trapaziodal!"dC_L"(blade_state, blade);
	blade_state.C_D = integrate_trapaziodal!"dC_D"(blade_state, blade);
	blade_state.C_Db = integrate_trapaziodal!"dC_Db"(blade_state, blade);
	blade_state.C_R = integrate_trapaziodal!"dC_R"(blade_state, blade);

	{
		immutable root = root_end_loads(blade.root_drag, blade.chunks[0].r[0], blade_state.chunks[0].u_t[0], blade_state.chunks[0].u_p[0], blade.chunks[0].chord[0], cos(blade.chunks[0].sweep[0]));
		blade_state.C_T += root.C_T;
		blade_state.C_Db += root.C_Db;
		blade_state.C_My += root.C_My;
		blade_state.C_Mz += root.C_Mz;
	}

	// The blade's share of the rotor's torque: its moments about the shaft,
	// through the aerodynamic frame, as compute_rotor_properties sums them.
	// C_Mz is positive against the rotation, whichever way that is, and C_Mx
	// follows the frame.
	immutable to_hub = rotor.frame.parent.inverse_global_matrix*aero_frame.to_global;
	blade_state.C_Q = (to_hub*Vec4(rotation_sign*blade_state.C_Mx, blade_state.C_My, blade_state.C_Mz, 0.0))[2];
	foreach(chunk_idx, ref chunk; blade_state.chunks) {
		chunk.dC_Q[] = to_hub[2, 0]*rotation_sign*moment_x[chunk_idx][] + to_hub[2, 1]*chunk.dC_My[] + to_hub[2, 2]*chunk.dC_Mz[];
	}

	// Nitya, 09.14
	
	if(converged && trackBWIevents){
		auto normal = Vector!(4, Chunk)(0);
		normal[2][] = 1;
		auto updated_normal = blade.frame.global_matrix * normal;  // Darshan : Haven't changed, kept for Nitya
		double[3] normalVec;
		normalVec[0] = updated_normal[0][0];
		normalVec[1] = updated_normal[1][0];
		normalVec[2] = updated_normal[2][0];
		//double[] r = get_geometry_array!"r"(blade);
		//writeln("1. bladeElement, before  iteration:", iteration);
		// foreach (i_rotor_idx; 0..wake.rotor_wakes.length){
		// 	//writeln("wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length:", wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length);
		// 	foreach (i_blade_idx; 0..wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length) {
		// 		/*if(wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.empty){
		// 			writeln("no interaction point");
		// 		} else{
		// 			wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.clear();
		// 		}*/
		// 		wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.clear();
		// 	} 
		// }
		calculate_BWI_points(wake, blade_state, rotor_idx, blade_idx, blade, normalVec, iteration);
		// writeln("1. bladeElement, after iteration:", iteration);
	}
}

/++
 +	The loads of every blade of a rotor, and their sums in the rotor's
 +	non-rotating hub frame: the thrust C_T, the torque C_Q, positive against
 +	the rotation, and the hub moments C_Mx and C_My. The blades are solved in
 +	turn, and each one's circulation acts on those after it in the same step.
 +/
 //extern (C++) void compute_rotor_properties(RG, RS, RIS, AS, I, W)      (auto ref RG rotor, auto ref RS rotor_state, auto ref RIS rotor_input, auto ref AS ac_state, I inflow, auto ref W wake, double C_Ti,double C_Qi, double time, double dt, size_t rotor_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
void compute_rotor_properties(RG, RS, RIS, AS, WIS, WG, W)(auto ref RG rotor, auto ref RS rotor_state, auto ref RIS rotor_input, auto ref AS ac_state,  auto ref WIS wing_input_states, auto ref WG wings, auto ref W wake, double C_Ti,double C_Qi, size_t iteration, double dt, size_t rotor_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
	if(is_rotor_geometry!RG && is_rotor_input_state!RIS && is_rotor_state!RS && is_aircraft_state!AS && is_wake!W)
{
	version(LDC) pragma(inline, true);
	version(GNU) pragma(inline, true);

	double C_T = 0;
	rotor_state.C_Q = 0.0;
	rotor_state.C_Mx = 0.0;
	rotor_state.C_My = 0.0;

	import std.math : cos, sin, abs;
	import std.stdio : writeln;

	//debug writeln("wing geometry frame: ", wings[0].frame);
	//debug writeln("wing geometry frame: ", wings[0].frame.name);

	foreach(blade_idx; 0..rotor.blades.length) {
		rotor_state.blade_states[blade_idx].azimuth = rotor_input.azimuth + rotor.blades[blade_idx].azimuth_offset;
		debug writeln("blade ", blade_idx, " azimuth: ", rotor_state.blade_states[blade_idx].azimuth);
		// Nitya: blade azimuth calculated here! 
	}

	

	foreach(blade_idx; 0..rotor.blades.length) {
		rotor.blades[blade_idx].compute_blade_properties(
			rotor_state.blade_states[blade_idx],
			rotor,
			rotor_input,
			rotor_state,
			ac_state,
			wake,
			dt,
			rotor_idx,
			blade_idx,
			atmo, 
			iteration,
			trackBWIevents,
			converged
		);
		// The blades after this one feel the circulation just solved.
		if(wake.rotor_wakes[rotor_idx].far_trailers[blade_idx].bound.length > 0) {
			static if(is(typeof(wake.rotor_wakes[rotor_idx]) : U*, U)) hold_bound_segments(*wake.rotor_wakes[rotor_idx], blade_idx, rotor_state.blade_states[blade_idx]);
			else hold_bound_segments(wake.rotor_wakes[rotor_idx], blade_idx, rotor_state.blade_states[blade_idx]);
		}
		// The blade loads are components along the aerodynamic frame's
		// axes (see aerodynamic_frame), so they are taken to the hub
		// through it rather than through the blade frame: a rotation of
		// the blade frame about its span, which theta already accounts
		// for, would otherwise tilt the thrust moment into the torque.
		immutable BladeLoadFrame load_frame = *rotor_state.blade_states[blade_idx].load_frame;
		immutable AerodynamicFrame aero_frame = load_frame.frame;
		immutable rotation_sign = load_frame.rotation_sign;
		// Indexing returns an rvalue for the array container, so read the fields directly.
		auto blade_frame_forces = Vec4(
			rotor_state.blade_states[blade_idx].C_R,
			-rotation_sign*rotor_state.blade_states[blade_idx].C_Db,
			rotor_state.blade_states[blade_idx].C_T,
			0
		);
		// C_Mz is positive against the rotation, not along the frame's axis.
		auto blade_frame_moments = Vec4(rotor_state.blade_states[blade_idx].C_Mx, rotor_state.blade_states[blade_idx].C_My, rotation_sign*rotor_state.blade_states[blade_idx].C_Mz, 0.0);
		
		// Hub loads are resolved in the non-rotating hub frame, the rotor
		// frame's parent: the rotor frame spins about the shaft (its z
		// axis, which it shares with the parent), so thrust and torque are
		// the same in either, but the in-plane moments must not rotate
		// with the blades.
		immutable Mat4 global_to_hub = rotor.frame.parent.inverse_global_matrix;
		auto global_frame_forces = aero_frame.to_global*blade_frame_forces;
		auto rotor_frame_forces = global_to_hub*global_frame_forces;

		auto global_frame_moments = aero_frame.to_global*blade_frame_moments;
		auto rotor_frame_moments = global_to_hub*global_frame_moments;

		C_T += rotor_frame_forces[2];
		rotor_state.C_Q += rotor_state.blade_states[blade_idx].C_Q;

		rotor_state.C_Mx += rotor_frame_moments[0];
		rotor_state.C_My += rotor_frame_moments[1];
	}

	rotor_state.C_T = C_T;

	//writeln("rotor_C_T = ", rotor_state.C_T);
}

void update_global_aircraft_state(ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, ref AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state) {
	
	aircraft.root_frame.update(Mat4.identity);
	debug aircraft.root_frame.print_frame;

	foreach(rotor_idx; 0..aircraft.rotors.length) {

		auto rotor_local_freestream = aircraft.rotors[rotor_idx].frame.parent.inverse_global_matrix * ac_state.freestream;  //back corrected!!
		
		ac_state.rotor_states[rotor_idx].advance_ratio = abs(rotor_local_freestream[0])/abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity*aircraft.rotors[rotor_idx].radius);
		ac_state.rotor_states[rotor_idx].axial_advance_ratio = rotor_local_freestream[2]/abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity*aircraft.rotors[rotor_idx].radius);
		
		foreach(blade_idx, ref blade; aircraft.rotors[rotor_idx].blades) {
			//writeln("blade_idx = ", blade_idx);
			auto local_blade_pos = Vector!(4, Chunk)(0);

			// The blade's pitch turns the offset of a swept quarter chord about
			// the span axis, from the frame that has no feathering, as theta.
			auto swept_pos = Vector!(4, Chunk)(0);
			immutable rotor_to_global = aircraft.rotors[rotor_idx].frame.global_matrix;
			immutable AerodynamicFrame aero_frame = aerodynamic_frame(blade.frame.global_matrix, blade.frame.inverse_global_matrix, rotor_to_global);
			immutable double rotation_sign = chordwise_rotation_sign(aero_frame, rotor_to_global, aircraft.rotors[rotor_idx].frame.inverse_global_matrix, ac_input_state.rotor_inputs[rotor_idx].angular_velocity);
			immutable double pitch = ac_input_state.rotor_inputs[rotor_idx].effective_pitch(blade_idx);
			
			foreach(chunk_idx, ref state_chunk; ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks) {

				immutable Chunk adjusted_r = blade.chunks[chunk_idx].r[] - blade.r_c;
				local_blade_pos[0][] = adjusted_r[]*aircraft.rotors[rotor_idx].radius;
				local_blade_pos[1][] = 0;
				local_blade_pos[2][] = 0;
				local_blade_pos[3][] = 1;
				
				// Blade deformation deflections (new API)
				// Flap: z displacement in blade frame, Lag: x displacement in blade frame
				// Both are non-dimensional deltas from base blade shape
				if(auto lag = ac_input_state.rotor_inputs[rotor_idx].station_input!"lag_deflection"(blade_idx, chunk_idx)) {
					local_blade_pos[1][] += (*lag)[] * aircraft.rotors[rotor_idx].radius;
				}
				if(auto flap = ac_input_state.rotor_inputs[rotor_idx].station_input!"flap_deflection"(blade_idx, chunk_idx)) {
					local_blade_pos[2][] += (*flap)[] * aircraft.rotors[rotor_idx].radius;
				}

				//writeln("local_blade_pos: x = ", local_blade_pos[0][], " y = ", local_blade_pos[1][], " z = ", local_blade_pos[2][]);

				//auto blade_pos_in_rotor_coordinate = blade.frame.local_matrix * local_blade_pos; // back corrected!!   //Just check if this part is still correct!!!???
				//auto global_blade_pos = blade.frame.parent.global_matrix * blade_pos_in_rotor_coordinate; //back corrected!!
				immutable offset = pitched_offset(blade.chunks[chunk_idx].xi, pitch, rotation_sign);
				swept_pos[1][] = offset[0][]*aircraft.rotors[rotor_idx].radius;
				swept_pos[2][] = offset[1][]*aircraft.rotors[rotor_idx].radius;
				auto global_blade_pos = blade.frame.global_matrix*local_blade_pos + aero_frame.to_global*swept_pos;
 
				state_chunk.x[] = global_blade_pos[0][];
				state_chunk.y[] = global_blade_pos[1][];
				state_chunk.z[] = global_blade_pos[2][];

				//writeln("global_blade_pos: x = ", state_chunk.x[], " y = ", state_chunk.y[], " z = ", state_chunk.z[]);
			}
		}
	}
}

/++
 +	Solve the flow around the fuselage for the blades and the wake where they
 +	are now. The blades and the wake see it from the next step on.
 +/
void update_fuselage(ArrayContainer AC)(ref AircraftStateT!AC ac_state, ref AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history) {
	// The onset flow of the panels: every source but the fuselage itself
	// through the field (the rotors' filaments and the wings, apart, since the
	// pressures treat them differently), and the freestream, which the solve
	// adds in the fuselage's axes.
	auto field = velocity_field(ac_state, wake_history.history[0]);
	void velocity_of(Sources sources)(const ref Chunk x, const ref Chunk y, const ref Chunk z, ref Chunk v_x, ref Chunk v_y, ref Chunk v_z) {
		immutable VelocityQuery query = { receiver: Receiver.fuselage };
		immutable v = field.velocity_at(query, x, y, z, sources);
		v_x[] = v[0][];
		v_y[] = v[1][];
		v_z[] = v[2][];
	}

	// The forces of the blade elements on the air, over density and 4 pi.
	struct PointForce { double[3] at, force; }
	PointForce[] forces;
	auto frame = ac_state.fuselage.frame;
	foreach(rotor_idx, ref rotor_state; ac_state.rotor_states) {
		immutable double R = aircraft.rotors[rotor_idx].radius;
		immutable double omega = ac_input_state.rotor_inputs[rotor_idx].angular_velocity;
		immutable double norm = -PI*R^^4*omega^^2/(4*PI);
		foreach(blade_idx, ref blade_state; rotor_state.blade_states) {
			immutable load_frame = *blade_state.load_frame;
			auto to_local = frame.inverse_global_matrix*load_frame.frame.to_global;
			immutable size_t elements = blade_state.chunks.length*chunk_size;
			double r(size_t e) { return aircraft.rotors[rotor_idx].blades[blade_idx].chunks[e/chunk_size].r[e%chunk_size]; }
			foreach(c_idx, ref chunk; blade_state.chunks) {
				foreach(k; 0..chunk_size) {
					immutable size_t e = c_idx*chunk_size + k;
					// The weights of integrate_trapaziodal.
					immutable double dr = 0.5*((e > 0 ? abs(r(e) - r(e - 1)) : 0) + (e + 1 < elements ? abs(r(e + 1) - r(e)) : 0));
					auto position = frame.inverse_global_matrix*Vec4(chunk.x[k], chunk.y[k], chunk.z[k], 1);
					auto force = to_local*Vec4(chunk.dC_R[k], -load_frame.rotation_sign*chunk.dC_Db[k], chunk.dC_T[k], 0);
					PointForce f;
					foreach(i; 0..3) {
						f.at[i] = position[i];
						f.force[i] = norm*dr*force[i];
					}
					forces ~= f;
				}
			}
		}
	}
	double rotor_pressure(double[3] point) {
		double p = 0;
		foreach(ref f; forces) {
			double[3] d = point[] - f.at[];
			immutable double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
			p += (f.force[0]*d[0] + f.force[1]*d[1] + f.force[2]*d[2])/(r2*sqrt(r2));
		}
		return p;
	}

	ac_state.fuselage.solve(ac_state.freestream, &velocity_of!(Sources.rotors), &rotor_pressure, &velocity_of!(Sources.wings));
}

//void step(I, ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, I[] inflows, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
void step(ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, ref AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
	
	import opencopter.config : chunk_size;

	import std.conv : to;
	import std.math : PI, cos, sin;
	import std.numeric : findRoot;
	import std.stdio : writeln;

	//GC.collect();

	update_global_aircraft_state(ac_state, aircraft, ac_input_state);
	
	void hold_all_bound_segments(bool held) {
		foreach(r_idx, ref rotor_state; ac_state.rotor_states) foreach(b_idx; 0..rotor_state.blade_states.length) {
			static if(AC == ArrayContainer.none) hold_bound_segments(wake_history.history[0].rotor_wakes[r_idx], b_idx, rotor_state.blade_states[b_idx], held);
			else hold_bound_segments(*wake_history.history[0].rotor_wakes[r_idx], b_idx, rotor_state.blade_states[b_idx], held);
		}
	}
	hold_all_bound_segments(true);
	scope(exit) hold_all_bound_segments(false);

	//writeln("calculating rotor properties");
	foreach(rotor_idx; 0..aircraft.rotors.length) {
		//writeln("rotor properties for rotor ", rotor_idx);
		aircraft.rotors[rotor_idx].compute_rotor_properties(
			ac_state.rotor_states[rotor_idx],
			ac_input_state.rotor_inputs[rotor_idx],
			ac_state,
			ac_input_state.wing_inputs,
			aircraft.wings,
			wake_history[0],
			ac_state.rotor_states[rotor_idx].C_T,
			ac_state.rotor_states[rotor_idx].C_Q,
			iteration,
			dt,
			rotor_idx,
			atmo,
			trackBWIevents,
			converged
		);
	}
	
	// Nitya: HOW?? - you can call a function by referencing first argument in the function too!
	//aircraft.update_wake(ac_state, ac_input_state, wake_history, inflows, atmo, iteration, dt);
	aircraft.update_wake(ac_state, ac_input_state, wake_history, atmo, iteration, dt);
	
	if(ac_state.fuselage !is null && ac_state.fuselage.due(dt)) {
		update_fuselage(ac_state, aircraft, ac_input_state, wake_history);
	}

	debug writeln("aircraft wake updated");
	auto ac_forces = Vec4(0.0);
	//foreach(rotor_idx; 0..aircraft.rotors.length) {
	foreach(rotor_idx, ref rotor_state ; ac_state.rotor_states) {
		//inflows[rotor_idx].update(ac_state.rotor_states[rotor_idx].C_T, ac_input_state.rotor_inputs[rotor_idx], ac_state.rotor_states[rotor_idx], ac_state.rotor_states[rotor_idx].advance_ratio, ac_state.rotor_states[rotor_idx].axial_advance_ratio, &ac_state, dt);
		static if(AC == ArrayContainer.none) {
			rotor_state.inflow_model.update(ac_state, wake_history[0], dt);
		} else {
			rotor_state.inflow_model.update(ac_state, *wake_history[0], dt);
		}
		
		foreach(blade_idx, ref blade; aircraft.rotors[rotor_idx].blades) {
			foreach(chunk_idx, ref state_chunk; ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks) {
				state_chunk.x_old[] = state_chunk.x[];
				state_chunk.y_old[] = state_chunk.y[];
				state_chunk.z_old[] = state_chunk.z[];
			}
		}

		auto rotor_forces = Vec4(0.0);

		rotor_forces[2] = rotor_state.C_T*atmo.density*PI*aircraft.rotors[rotor_idx].radius^^4.0*abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity)^^2.0;

		auto global_rotor_forces = aircraft.rotors[rotor_idx].frame.global_matrix*rotor_forces; //back corrected!!
		ac_forces += aircraft.root_frame.inverse_global_matrix * global_rotor_forces;
	}

	// debug writeln("\n rotor properties computed");
	// aircraft.update_wake(ac_state, ac_input_state, wake_history, atmo, iteration, dt);


	
	// foreach(r_idx, ref rotor_state ; ac_state.rotor_states) {
	// 	rotor_state.inflow_model.update(ac_state, dt);

	// 	auto rotor_forces = Vec4(0.0);

	// 	rotor_forces[2] = rotor_state.C_T*atmo.density*PI*aircraft.rotors[r_idx].radius^^4.0*abs(ac_input_state.rotor_inputs[r_idx].angular_velocity)^^2.0;

	// 	auto global_rotor_forces = aircraft.rotors[r_idx].frame.global_matrix*rotor_forces;
	// 	ac_forces += aircraft.root_frame.global_matrix.inverse.get * global_rotor_forces;
	// }
	debug writeln("\n rotor inflows updated");
	ac_state.forces = ac_forces;

	foreach(ref wing_state ; ac_state.wing_states) {
		static if(AC == ArrayContainer.none) {
			wing_state.inflow_model.update(ac_state, wake_history[0], dt);
		} else {
			wing_state.inflow_model.update(ac_state, *wake_history[0], dt);
		}
		
	}
	debug writeln("\n wing inflows updated");
}

version(unittest) {
	import opencopter.airfoilmodels : AirfoilModel, BladeAirfoil;

	/// Test airfoil: linear lift of slope `slope` up to `stall`, then falling,
	/// periodic in alpha; optionally NaN.
	private class TestAirfoil : AirfoilModel {
		double slope = 0.9*2.0*PI;
		double alpha_0 = -0.02;
		double stall = 12.0*PI/180.0;
		bool nan_out = false;
		/// Pitching moment about the quarter chord.
		double moment = 0;
		/// A full-circle polar for reverse flow: the stall below applied to
		/// sin(2x)/2 instead of x, so the lift is smooth everywhere, passes
		/// through zero at 90 and 180 deg, and repeats every 180 deg (the
		/// same about the reversed chord).
		bool full_circle = false;

		/// Smooth stall: slope*x_s*sin(x/x_s), peaking at x = pi x_s/2, then
		/// held at its value at x = 3 pi x_s/4 (about 0.7 cl_max).
		double cl(double a) const {
			immutable double x = full_circle ? 0.5*sin(2.0*(a - alpha_0)) : wrap_angle(a - alpha_0);
			immutable double x_s = 2.0*stall/PI;
			immutable double ax = fmin(abs(x), 0.75*PI*x_s);
			return sgn(x)*slope*x_s*sin(ax/x_s);
		}
		double cd(double a) const { return 0.01 + 0.5*(1.0 - cos(a - alpha_0)); }

		override double lift_curve_slope() { return slope; }
		override double zero_lift_aoa() { return alpha_0; }
		override Chunk get_Cl(Chunk a, Chunk mach) {
			Chunk r;
			foreach(i; 0..chunk_size) r[i] = nan_out ? double.nan : cl(a[i]);
			return r;
		}
		override Chunk get_Cd(Chunk a, Chunk mach) {
			Chunk r;
			foreach(i; 0..chunk_size) r[i] = cd(a[i]);
			return r;
		}
		override Chunk get_Cm(Chunk a, Chunk mach) { Chunk m = moment; return m; }
		override double get_Cm(double a, double mach) { return moment; }
		override double get_Cl(double a, double mach) { return nan_out ? double.nan : cl(a); }
		override double get_Cd(double a, double mach) { return cd(a); }
	}

	private struct TestRotor { double radius = 2.0; }
	private struct TestRotorInput { double angular_velocity = 100.0; }

	/// A straight blade of n elements with the test airfoil, its state, and
	/// a solve over prescribed kinematics.
	private struct NearWakeFixture {
		enum double R = 2.0, r_c = 0.22, c = 0.06;
		size_t n;
		TestAirfoil airfoil;
		BladeGeometry blade;
		BladeState state;
		TestRotor rotor;
		TestRotorInput input;
		double[] r;

		this(size_t _n) {
			n = _n;
			airfoil = new TestAirfoil;
			auto blade_af = new BladeAirfoil([cast(AirfoilModel)airfoil], [[0, n - 1]]);
			blade = BladeGeometry(n, 0.0, c, blade_af, r_c);
			blade.blade_length = R*(1.0 - r_c);
			blade.near_wake.model = BoundCirculationModel.near_wake;
			r = new double[n];
			foreach(e; 0..n) {
				r[e] = r_c + (1.0 - r_c)*(e + 0.5)/n;
				blade.chunks[e/chunk_size].r[e%chunk_size] = r[e];
				blade.chunks[e/chunk_size].chord[e%chunk_size] = c;
				blade.chunks[e/chunk_size].xi[e%chunk_size] = 0;
				blade.chunks[e/chunk_size].xi_p[e%chunk_size] = 0;
				blade.chunks[e/chunk_size].sweep[e%chunk_size] = 0;
				blade.chunks[e/chunk_size].twist[e%chunk_size] = 0;
			}
			state = BladeState(n/chunk_size, blade, R, 1.0);
		}

		/// Set the kinematics from per-element u_t, u_p (air), flap velocity and theta.
		void set(scope double delegate(size_t) u_t, scope double delegate(size_t) u_p_air, scope double delegate(size_t) flap, scope double delegate(size_t) theta) {
			foreach(ch; 0..n/chunk_size) {
				Chunk ut, up, fl, th;
				foreach(k; 0..chunk_size) {
					immutable e = ch*chunk_size + k;
					ut[k] = u_t(e); up[k] = u_p_air(e); fl[k] = flap(e); th[k] = theta(e);
				}
				immutable kin = section_kinematics(up, ut, th, fl);
				state.chunks[ch].u_t[] = ut[];
				state.chunks[ch].u_p[] = kin.u_p[];
				state.chunks[ch].theta[] = th[];
				state.chunks[ch].aoa[] = kin.aoa[];
			}
		}

		NearWakeSolveStatus solve() {
			auto conditions = new ChunkFlowConditions[blade.chunks.length];
			foreach(ref cfc; conditions) cfc.mach[] = 0.3;
			return solve_near_wake_circulation(blade, state, rotor, input, 40.0*PI/180.0, conditions);
		}

		double speed(size_t e) {
			immutable ut = state.chunks[e/chunk_size].u_t[e%chunk_size];
			immutable up = state.chunks[e/chunk_size].u_p[e%chunk_size];
			return sqrt(ut*ut + up*up);
		}

		/// Kutta-Joukowski lift coefficient of the published circulation.
		double cl_kj(size_t e) {
			immutable double gamma_scale = 0.5*blade.blade_length*R*input.angular_velocity;
			return blade.blade_length/(c*R)*(state.circulation_model.solved_gamma[e]/gamma_scale)/speed(e);
		}

		/// Largest |table lift - Kutta-Joukowski lift| over the active stations,
		/// recomputed independently of the solver's own residual.
		double lift_mismatch() {
			double worst = 0;
			foreach(e; 0..n) {
				if(speed(e) < near_wake_min_onset_speed) continue;
				// A decoupled station's own equation is not solved.
				if(state.circulation_model.decoupled[e]) continue;
				immutable double table = airfoil.cl(state.chunks[e/chunk_size].aoa_eff[e%chunk_size]);
				worst = fmax(worst, abs(table - cl_kj(e)));
			}
			return worst;
		}

		/// Sum of Gamma u over the blade, proportional to its lift.
		double total_lift() {
			double l = 0;
			foreach(e; 0..n) l += state.circulation_model.solved_gamma[e]*speed(e);
			return l;
		}
	}
}

unittest {
	// Section kinematics and forces through reverse flow: u_t from -0.3 to
	// 0.3 with u_t = 0 exactly, a finite perpendicular velocity of either
	// sign, and flap rates of either sign and zero.
	immutable double theta = 0.15;
	foreach(up_air; [0.05, -0.05]) {
		foreach(flap; [0.02, 0.0, -0.02]) {
			double last_T = double.nan, last_D = double.nan;
			double scale = 0;
			double largest_jump = 0;
			foreach(step; 0..601) {
				immutable double ut = -0.3 + 0.001*step;
				Chunk u_t = ut, u_p_air = up_air, fl = flap, th = theta;
				immutable kin = section_kinematics(u_p_air, u_t, th, fl);
				foreach(k; 0..chunk_size) {
					assert(isFinite(kin.inflow_angle[k]) && isFinite(kin.aoa[k]));
					assert(abs(kin.aoa[k]) <= PI);
					// The angle is theta - atan2(u_p, u_t) modulo a full turn.
					assert(abs(wrap_angle(kin.aoa[k] - (theta - atan2(up_air + flap, ut)))) < 1.0e-14);
					assert(kin.u_p[k] == up_air + flap);
				}
				Chunk cl, cd, chord = 0.06;
				foreach(k; 0..chunk_size) {
					cl[k] = 1.2*sin(2.0*kin.aoa[k]);
					cd[k] = 0.02 + (1.0 - cos(2.0*kin.aoa[k]));
				}
				immutable f = section_forces(kin.u_p, u_t, cl, cd, chord, th, kin.aoa);
				assert(isFinite(f.dC_T[0]) && isFinite(f.dC_Db[0]));
				scale = fmax(scale, fmax(abs(f.dC_T[0]), abs(f.dC_Db[0])));
				if(step > 0) largest_jump = fmax(largest_jump, fmax(abs(f.dC_T[0] - last_T), abs(f.dC_Db[0] - last_D)));
				last_T = f.dC_T[0];
				last_D = f.dC_Db[0];
			}
			// Loads are continuous through u_t = 0: no step larger than a few
			// percent of the load range for a 0.001 change in u_t.
			assert(largest_jump < 0.05*scale);
		}
	}

	// Small-angle limit in forward flight: the classical
	// theta - u_p/u_t - r beta_dot/(Omega u_t), to second order.
	{
		Chunk u_t = 0.7, u_p_air = 0.01, fl = 0.005, th = 0.1;
		immutable kin = section_kinematics(u_p_air, u_t, th, fl);
		assert(abs(kin.aoa[0] - (0.1 - 0.015/0.7)) < 2.0e-5);
		// The flapping term has the sign of the old plunging correction.
		Chunk no_flap = 0.0;
		immutable kin0 = section_kinematics(u_p_air, u_t, th, no_flap);
		assert(kin.aoa[0] < kin0.aoa[0]);
	}

	// Zero relative speed: zero inflow angle, the pitch as the angle, no load.
	{
		Chunk zero = 0.0, th = 0.1, chord = 0.06, cl = 1.0, cd = 0.1;
		immutable kin = section_kinematics(zero, zero, th, zero);
		assert(kin.inflow_angle[0] == 0.0 && kin.aoa[0] == 0.1);
		immutable f = section_forces(kin.u_p, zero, cl, cd, chord, th, kin.aoa);
		assert(f.dC_T[0] == 0.0 && f.dC_Db[0] == 0.0);
	}
}

unittest {
	import std.stdio : writefln;
	// Converged near-wake solves from attached flow (6 deg) through stall,
	// which this airfoil reaches at 12 deg, to deep stall: the table lift at
	// the published effective angle equals the Kutta-Joukowski lift of the
	// published circulation within the tolerance, checked independently.
	foreach(theta; [6.0, 12.0, 14.0, 16.0, 18.0, 20.0, 25.0]) {
		auto fx = NearWakeFixture(48);
		fx.set(e => fx.r[e], e => 0.02, e => 0.0, e => theta*PI/180.0);
		immutable status = fx.solve();
		assert(status == NearWakeSolveStatus.converged);
		assert(fx.lift_mismatch() <= fx.blade.near_wake.tolerance);
		writefln("near-wake solve, theta %s deg: %s iterations, independent lift mismatch %.2e",
			theta, fx.state.circulation_model.last_iterations, fx.lift_mismatch());
	}
}

unittest {
	// Iteration exhaustion with a mismatched seed: reported, and neither the
	// seed nor the published circulation changes.
	auto fx = NearWakeFixture(24);
	fx.blade.near_wake.max_iterations = 1;
	fx.set(e => fx.r[e], e => 0.02, e => 0.0, e => 0.1);
	foreach(ref ch; fx.state.chunks) ch.cl_offset[] = 0.7;
	fx.state.circulation_model.solved_gamma[] = 42.0;
	assert(fx.solve() == NearWakeSolveStatus.iteration_limit);
	foreach(ref ch; fx.state.chunks) foreach(v; ch.cl_offset) assert(v == 0.7);
	foreach(v; fx.state.circulation_model.solved_gamma) assert(v == 42.0);
	// One iteration from the seed, one from the restart, and, with only
	// attached stations failing, one in each of the decoupling rounds that go
	// on from the last offsets: all but the last of the eight.
	assert(fx.state.circulation_model.last_iterations == 2 + 7);
	assert(fx.state.circulation_model.last_residual > fx.blade.near_wake.tolerance);

	// A table that returns NaN: reported as non-finite, the seed untouched.
	auto fn = NearWakeFixture(24);
	fn.airfoil.nan_out = true;
	fn.set(e => fn.r[e], e => 0.02, e => 0.0, e => 0.1);
	foreach(ref ch; fn.state.chunks) ch.cl_offset[] = 0.3;
	assert(fn.solve() == NearWakeSolveStatus.nonfinite);
	foreach(ref ch; fn.state.chunks) foreach(v; ch.cl_offset) assert(v == 0.3);

	// So is a non-finite kinematic input.
	auto fi = NearWakeFixture(24);
	fi.set(e => e == 5 ? double.nan : fi.r[e], e => 0.02, e => 0.0, e => 0.1);
	assert(fi.solve() == NearWakeSolveStatus.nonfinite);
	assert(fi.state.circulation_model.last_worst_station == 5);
}

unittest {
	import std.stdio : writefln;
	// Inactive stations carry no circulation, the active ones converge, and
	// a whole inactive blade is quiet.
	import std.range : iota;
	foreach(inactive; [[20UL], [3UL, 4, 5, 6, 30], iota(0UL, 48).array]) {
		auto fx = NearWakeFixture(48);
		bool is_off(size_t e) { return inactive.canFind(e); }
		fx.set(e => is_off(e) ? 0.0 : fx.r[e], e => is_off(e) ? 0.0 : 0.02, e => 0.0, e => 0.1);
		assert(fx.solve() == NearWakeSolveStatus.converged);
		foreach(e; 0..48) {
			immutable double g = fx.state.circulation_model.solved_gamma[e];
			assert(isFinite(g));
			if(is_off(e)) assert(g == 0.0);
		}
		assert(fx.lift_mismatch() <= fx.blade.near_wake.tolerance);
	}

	// Either side of the speed threshold, where the speed rises from zero
	// (u_t = max(r - r_0, 0), no inflow, the stations inboard of r_0 at
	// rest): the load changes by little when station 20 switches off. (At a
	// reverse-flow boundary with no inflow the circulation falls to zero
	// from the same sign on both sides, and a station moving at the speed
	// threshold between neighbours with fifteen times its circulation has
	// no lifting-line solution: the inflow keeps real boundaries clear of
	// the threshold.)
	double[2] lift;
	foreach(side; 0..2) {
		auto fx = NearWakeFixture(48);
		immutable double u20 = near_wake_min_onset_speed*(side == 0 ? 1.0 + 1.0e-6 : 1.0 - 1.0e-6);
		immutable double r_0 = fx.r[20] - u20;
		fx.set(e => fmax(fx.r[e] - r_0, 0.0), e => 0.0, e => 0.0, e => 0.1);
		immutable status = fx.solve();
		writefln("near-wake solve at the threshold, side %s: %s after %s iterations", side, status, fx.state.circulation_model.last_iterations);
		assert(status == NearWakeSolveStatus.converged);
		lift[side] = fx.total_lift();
		assert((fx.state.circulation_model.solved_gamma[20] == 0.0) == (side == 1));
	}
	immutable double jump = abs(lift[0] - lift[1])/abs(lift[0]);
	{
		import std.stdio : stderr;
		stderr.writefln("near-wake solve: blade lift %.6e / %.6e, relative jump as a station crosses the speed threshold %.2e", lift[0], lift[1], jump);
	}
	// Holding the station's circulation at zero cuts a notch into an
	// otherwise smooth distribution, whose trailers offload its neighbours:
	// about 0.3% of the blade lift here, with the boundary at mid-span. The
	// test guards that level.
	assert(jump < 5.0e-3);

	// Reverse flow on the inboard blade, u_t = r - 0.45 with flapping of
	// either sign: the solve converges, and circulation and loads are finite.
	// (Reverse-flow linearization: see the tests below.)
	foreach(flap; [0.01, 0.0, -0.01]) {
		auto fx = NearWakeFixture(48);
		fx.airfoil.full_circle = true;
		fx.set(e => fx.r[e] - 0.45, e => 0.02, e => flap*fx.r[e], e => 0.12);
		assert(fx.solve() == NearWakeSolveStatus.converged);
		foreach(ch; 0..48/chunk_size) {
			Chunk cl, cd;
			foreach(k; 0..chunk_size) {
				cl[k] = fx.airfoil.cl(fx.state.chunks[ch].aoa_eff[k]);
				cd[k] = fx.airfoil.cd(fx.state.chunks[ch].aoa_eff[k]);
			}
			Chunk chord = NearWakeFixture.c;
			immutable f = section_forces(fx.state.chunks[ch].u_p, fx.state.chunks[ch].u_t, cl, cd, chord, fx.state.chunks[ch].theta, fx.state.chunks[ch].aoa_eff);
			foreach(k; 0..chunk_size) {
				assert(isFinite(f.dC_T[k]) && isFinite(f.dC_Db[k]));
				assert(isFinite(fx.state.circulation_model.solved_gamma[ch*chunk_size + k]));
			}
		}
	}
}

unittest {
	// Reverse-flow linearization. Reversing the whole relative wind, u_t and
	// u_p, mirrors the problem chordwise: with a symmetric section whose polar
	// is the same about the reversed chord, the circulation is unchanged and
	// the effective angle turns by 180 deg, in attached flow and past stall.
	foreach(theta; [0.12, 0.3]) {
		auto fwd = NearWakeFixture(48), rev = NearWakeFixture(48);
		foreach(fx; [&fwd, &rev]) { fx.airfoil.alpha_0 = 0; fx.airfoil.full_circle = true; }
		fwd.set(e => 0.3 + 0.7*fwd.r[e], e => 0.03, e => 0.0, e => theta);
		rev.set(e => -(0.3 + 0.7*rev.r[e]), e => -0.03, e => 0.0, e => theta);
		assert(fwd.solve() == NearWakeSolveStatus.converged);
		assert(rev.solve() == NearWakeSolveStatus.converged);
		double g_max = 0;
		foreach(e; 0..48) g_max = fmax(g_max, abs(fwd.state.circulation_model.solved_gamma[e]));
		foreach(e; 0..48) {
			immutable double g_f = fwd.state.circulation_model.solved_gamma[e];
			immutable double g_r = rev.state.circulation_model.solved_gamma[e];
			assert(abs(g_f - g_r) <= 1.0e-9*g_max);
			immutable double a_f = fwd.state.chunks[e/chunk_size].aoa_eff[e%chunk_size];
			immutable double a_r = rev.state.chunks[e/chunk_size].aoa_eff[e%chunk_size];
			assert(abs(wrap_angle(a_r - a_f - PI)) <= 1.0e-9);
			assert(rev.state.circulation_model.seed_reversed[e] && !fwd.state.circulation_model.seed_reversed[e]);
		}
		assert(rev.lift_mismatch() <= rev.blade.near_wake.tolerance);
	}
}

unittest {
	import std.stdio : stderr;
	// An edgewise rotor's retreating blade at high advance ratio,
	// u_t = r - mu, so the inboard sections are in reverse flow, with inflow
	// of either sign and a symmetric and a cambered section: the solve
	// converges and the table and Kutta-Joukowski lift agree at every
	// station that is not decoupled. With inflow, the stations next to the
	// reversal see the onset flow at near 90 deg, past stall. There the
	// coupled problem can have more than one solution (neighbours on opposite
	// branches of the polar); at the higher pitches and advance ratios the
	// coupled solve stalls on one in about a quarter of conditions, and the
	// stalled stations are decoupled, with slow ones next to the reversal
	// if still needed. No others are.
	size_t conditions = 0, with_decoupling = 0;
	foreach(alpha_0; [0.0, -0.02]) {
		foreach(mu; [0.455, 0.7, 1.0]) {
			foreach(theta; [0.05, 0.14, 0.25, 0.35]) {
				foreach(u_p; [0.03, 0.01, 0.0, -0.01, -0.03]) {
					auto fx = NearWakeFixture(48);
					fx.airfoil.full_circle = true;
					fx.airfoil.alpha_0 = alpha_0;
					fx.set(e => fx.r[e] - mu, e => u_p, e => 0.0, e => theta);
					immutable status = fx.solve();
					auto wl = fx.state.circulation_model;
					stderr.writefln("near-wake solve, retreating blade mu %.3f theta %.2f u_p %.2f alpha_0 %.2f: %s after %s iterations, %s stations decoupled",
						mu, theta, u_p, alpha_0, status, wl.last_iterations, wl.decoupled.count(true));
					assert(status == NearWakeSolveStatus.converged);
					assert(fx.lift_mismatch() <= fx.blade.near_wake.tolerance);
					double u_max = 0;
					foreach(j; 0..48) u_max = fmax(u_max, fx.speed(j));
					foreach(e; 0..48) {
						if(!wl.decoupled[e]) continue;
						// Decoupled only past stall: the polar's slope is not
						// positive at the station's kinematic angle, or was not
						// where a coupled stage stopped. That angle is not kept,
						// so the kinematic one is checked, and otherwise that
						// the station is beyond this polar's linear range.
						immutable double a_kin = fx.state.chunks[e/chunk_size].aoa[e%chunk_size];
						immutable double x = 0.5*sin(2.0*(a_kin - alpha_0));
						immutable double dcl = (fx.airfoil.cl(a_kin + 1.0e-5) - fx.airfoil.cl(a_kin))/1.0e-5;
						assert(dcl <= 0.0 || abs(x) > 0.5*fx.airfoil.stall || fx.speed(e) < near_wake_slow_fraction*u_max);
					}
					conditions++;
					if(wl.decoupled.canFind(true)) with_decoupling++;
				}
			}
		}
	}
	stderr.writefln("near-wake solve, retreating blade: %s of %s conditions decoupled stalled stations", with_decoupling, conditions);

	// A station that changes side between steps does not start from the
	// other linearization's offset: the second solve converges from it.
	auto fx = NearWakeFixture(48);
	fx.airfoil.full_circle = true;
	fx.set(e => fx.r[e] + 0.2, e => 0.03, e => 0.0, e => 0.2);
	assert(fx.solve() == NearWakeSolveStatus.converged);
	fx.set(e => -(fx.r[e] + 0.2), e => -0.03, e => 0.0, e => 0.2);
	assert(fx.solve() == NearWakeSolveStatus.converged);
	assert(fx.lift_mismatch() <= fx.blade.near_wake.tolerance);
}

unittest {
	// A solve started on a false solution, where the near wake turns sections
	// that meet the air at 2 deg to the far side of the polar, leaves it for
	// the one found from no offsets.
	auto fx = NearWakeFixture(48);
	foreach(full_circle; [false, true]) {
		fx.airfoil.full_circle = full_circle;
		fx.set(e => fx.r[e] + 0.3, e => 0.0, e => 0.0, e => 2.0*PI/180.0);
		foreach(ref chunk; fx.state.chunks) chunk.cl_offset[] = 0;
		assert(fx.solve() == NearWakeSolveStatus.converged);
		auto expected = fx.state.circulation_model.solved_gamma.dup;
		foreach(double seed; [-20, -12, -8, -4, -2, 2, 4, 8, 12, 20]) foreach(tip; [false, true]) {
			foreach(ref chunk; fx.state.chunks) chunk.cl_offset[] = 0;
			foreach(e; 0..48) if(tip ? e > 36 : e < 12) fx.state.chunks[e/chunk_size].cl_offset[e%chunk_size] = seed;
			assert(fx.solve() == NearWakeSolveStatus.converged);
			foreach(e; 0..48) assert(isClose(fx.state.circulation_model.solved_gamma[e], expected[e], 1.0e-4));
		}
	}
}

unittest {
	// A blade swept as a whole, in a wind U: the lift of the section's table,
	// from the wind U cos(sweep) across the quarter chord, is rho U Gamma per
	// unit radius, and at mid-span falls as cos(sweep).
	static import std.math;
	immutable double U = 0.7, angle = 0.04;
	double lift(double sweep) {
		auto fx = NearWakeFixture(48);
		immutable double cs = cos(sweep);
		foreach(e; 0..fx.n) {
			fx.blade.chunks[e/chunk_size].xi[e%chunk_size] = std.math.tan(sweep)*fx.r[e];
			fx.blade.chunks[e/chunk_size].sweep[e%chunk_size] = sweep;
		}
		// The influence matrix is the state's, from the geometry it is built with.
		fx.state = BladeState(fx.n/chunk_size, fx.blade, fx.R, 1.0);
		fx.set(e => U*cs, e => 0.0, e => 0.0, e => fx.airfoil.alpha_0 + angle/cs);
		assert(fx.solve == NearWakeSolveStatus.converged);
		foreach(e; 0..fx.n) {
			immutable double table = 0.5*U*U*cs*cs*fx.c*fx.airfoil.cl(fx.state.chunks[e/chunk_size].aoa_eff[e%chunk_size]);
			immutable double joukowski = U*fx.state.circulation_model.solved_gamma[e]/(fx.R*fx.R*fx.input.angular_velocity);
			assert(abs(table - joukowski) < 1.0e-6*abs(joukowski), "table lift is rho U Gamma");
		}
		return fx.state.circulation_model.solved_gamma[fx.n/2];
	}
	immutable double straight = lift(0.0);
	foreach(sweep; [PI/6, -PI/6]) assert(abs(lift(sweep)/straight/cos(PI/6) - 1.0) < 0.03, "sheared wing");
}

version(unittest) {
	/// Loads of one isolated blade in a wind on its first step, dimensional
	/// over the density: hub force (hub axes), moments and the stations.
	private struct OneBlade {
		double[3] force;
		double C_Q, C_Mx, C_My;
		/// Force and moment about the hub summed over the stations' own places and loads.
		double[3] summed_force = 0, summed_moment = 0;
		double[] u_t, u_p, u_r, aoa, x, y, z;
	}

	private struct OneBladeCase {
		double R = 2.0, r_c = 0.2, chord = 1.0e-5, omega = 100.0, azimuth = 0.7;
		double sweep = 0.0, pitch = 0.0, twist = 0.0, pitch_rate = 0.0, flapping_rate = 0.0;
		double[3] wind = [40.0, 0.0, -9.0];
		/// The blade frame's axes in the rotor's.
		double[3][3] axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
		/// Elastic lag velocity of every station, over |Omega| R.
		double lag_velocity = 0.0;
		/// The hinge the axes turn about, over R from the shaft.
		double hinge = 0.0;
		/// The airfoil's pitching moment.
		double c_m = 0.0;
	}

	private OneBlade one_blade(const OneBladeCase c) {
		import opencopter.aircraft : Aircraft, RotorGeometry, AircraftInputState, Frame;
		import opencopter.airfoilmodels : YawedFlow;
		import opencopter.inflow : Inflow;
		import opencopter.wake : WakeHistory;
		static import std.math;
		enum size_t n = 16;
		static class StillAir : Inflow {
			Frame* hub;
			this(Frame* _hub) { hub = _hub; }
			override @nogc Frame* frame() { return hub; }
		}

		auto aircraft = Aircraft(1, 0);
		aircraft.rotors[0] = RotorGeometry(1, Vec3(0, 0, 0), c.R, 0.05);
		auto hub = new Frame(Vec3(1, 0, 0), 0.0, Vec3(0, 0, 0), aircraft.root_frame, "hub", "connection");
		aircraft.root_frame.children ~= hub;
		auto rotor_frame = new Frame(Vec3(0, 0, 1), c.azimuth, Vec3(0, 0, 0), hub, "rotor", "rotor");
		hub.children ~= rotor_frame;
		auto blade_frame = new Frame(Vec3(1, 0, 0), 0.0, Vec3(0, 0, 0), rotor_frame, "blade", "blade");
		rotor_frame.children ~= blade_frame;
		foreach(row; 0..3) {
			foreach(col; 0..3) blade_frame.local_matrix[row, col] = c.axes[col][row];
			blade_frame.local_matrix[row, 3] = (c.axes[0][row]*(c.r_c - c.hinge) + (row == 0 ? c.hinge : 0.0))*c.R;
		}

		auto section = new TestAirfoil;
		section.moment = c.c_m;
		auto airfoil = new BladeAirfoil([cast(AirfoilModel)section], [[0, n - 1]]);
		airfoil.yawed_flow = YawedFlow.friction;
		auto blade = BladeGeometry(n, 0.0, c.chord*c.R, airfoil, c.r_c);
		blade.blade_length = c.R*(1.0 - c.r_c);
		blade.frame = blade_frame;
		foreach(e; 0..n) {
			immutable size_t ch = e/chunk_size, k = e%chunk_size;
			immutable double r = c.r_c + (1.0 - c.r_c)*(e + 0.5)/n;
			blade.chunks[ch].r[k] = r;
			blade.chunks[ch].chord[k] = c.chord;
			blade.chunks[ch].xi[k] = r*std.math.tan(c.sweep);
			blade.chunks[ch].xi_p[k] = 0;
			blade.chunks[ch].sweep[k] = c.sweep;
			blade.chunks[ch].twist[k] = c.twist*r;
			blade.chunks[ch].C_l_alpha[k] = 2.0*PI;
			blade.chunks[ch].alpha_0[k] = 0;
			blade.chunks[ch].thickness[k] = 0.12;
		}
		blade.compute_blade_vectors;
		aircraft.rotors[0].blades[0] = blade;
		aircraft.rotors[0].frame = rotor_frame;
		aircraft.root_frame.update(Mat4.identity);

		auto input = AircraftInputState(1, 1, 0, n/chunk_size);
		input.rotor_inputs[0].angular_velocity = c.omega;
		input.rotor_inputs[0].angular_accel = 0;
		input.rotor_inputs[0].azimuth = c.azimuth;
		input.rotor_inputs[0].r_0[0] = 0.01;
		input.rotor_inputs[0].blade_pitches[0] = c.pitch;
		input.rotor_inputs[0].blade_flapping_rate[0] = c.flapping_rate;
		input.rotor_inputs[0].blade_flapping[0] = 0;
		input.rotor_inputs[0].blade_inputs[0].pitch_rate = c.pitch_rate;
		foreach(ref lag; input.rotor_inputs[0].blade_inputs[0].lag_velocity) lag[] = c.lag_velocity;

		auto state = AircraftState(1, 1, n, 0, 0, 8, 1, aircraft, [new StillAir(hub)], [], [c.omega < 0 ? -1.0 : 1.0]);
		state.freestream = Vec4(c.wind[0], c.wind[1], c.wind[2], 0);
		auto wake = WakeHistory(1, 1, 16, 2, n, [size_t(16)], [size_t(1)]);
		update_global_aircraft_state(state, aircraft, input);
		aircraft.rotors[0].compute_rotor_properties(state.rotor_states[0], input.rotor_inputs[0], state, input.wing_inputs, aircraft.wings, wake.history[0], 0.0, 0.0, 0, 1.0*PI/180.0/abs(c.omega), 0, Atmosphere(1.2, 1.8e-5, 340.0), false, false);

		OneBlade o;
		auto b = &state.rotor_states[0].blade_states[0];
		immutable double f = c.R^^4;
		auto force = b.load_frame.frame.to_global*Vec4(b.C_R, -b.load_frame.rotation_sign*b.C_Db, b.C_T, 0);
		foreach(i; 0..3) o.force[i] = f*force[i];
		o.C_Q = f*c.R*state.rotor_states[0].C_Q;
		o.C_Mx = f*c.R*state.rotor_states[0].C_Mx;
		o.C_My = f*c.R*state.rotor_states[0].C_My;
		foreach(e; 0..n) {
			auto chunk = &b.chunks[e/chunk_size];
			immutable size_t k = e%chunk_size;
			immutable double dr = (1.0 - c.r_c)/n*(e == 0 || e == n - 1 ? 0.5 : 1.0);
			auto g = b.load_frame.frame.to_global*Vec4(chunk.dC_R[k], -b.load_frame.rotation_sign*chunk.dC_Db[k], chunk.dC_T[k], 0);
			immutable double[3] F = [f*dr*g[0], f*dr*g[1], f*dr*g[2]], p = [chunk.x[k], chunk.y[k], chunk.z[k]];
			foreach(i; 0..3) {
				o.summed_force[i] += F[i];
				o.summed_moment[i] += p[(i + 1)%3]*F[(i + 2)%3] - p[(i + 2)%3]*F[(i + 1)%3];
			}
		}
		foreach(ref chunk; b.chunks) {
			foreach(u; chunk.u_t) o.u_t ~= c.R*u;
			foreach(u; chunk.u_p) o.u_p ~= c.R*u;
			foreach(u; chunk.u_r) o.u_r ~= c.R*u;
			o.aoa ~= chunk.aoa[].dup;
			o.x ~= chunk.x[].dup;
			o.y ~= chunk.y[].dup;
			o.z ~= chunk.z[].dup;
		}
		return o;
	}
}

unittest {
	// A blade whose swept quarter chord runs through the hub is an unswept
	// blade along that line: the same stations, velocities, angles, and forces
	// and moments on the hub, with pitch, twist and wind along the span, for
	// either sweep and direction of rotation. The chord is small, so the near
	// wakes, whose trailers leave along different lines, do not matter.
	static import std.math;
	foreach(omega; [100.0, -100.0]) foreach(sweep; [0.4, -0.4]) foreach(pitch; [0.0, 0.15]) {
		immutable double sign = sgn(omega), cs = std.math.cos(sweep);
		OneBladeCase swept = { omega: omega, sweep: sweep, pitch: pitch, twist: -0.05 };
		OneBladeCase line = swept;
		immutable Chunk s = sweep;
		immutable a = swept_axes(s, pitch, sign);
		line.sweep = 0;
		line.pitch = a.pitch[0];
		line.twist = swept.twist/cs;
		line.R = swept.R/cs;
		line.chord = swept.chord*cs*cs;
		foreach(i; 0..3) {
			line.axes[0][i] = a.along[i][0];
			line.axes[1][i] = a.across[i][0];
			line.axes[2][i] = a.normal[i][0];
		}
		const p = one_blade(swept), q = one_blade(line);
		foreach(e; 0..p.u_t.length) {
			assert(isClose(p.x[e], q.x[e], 1e-10, 1e-10) && isClose(p.y[e], q.y[e], 1e-10, 1e-10) && isClose(p.z[e], q.z[e], 1e-10, 1e-10), "stations");
			assert(isClose(p.u_t[e], q.u_t[e], 1e-10) && isClose(p.u_p[e], q.u_p[e], 1e-9, 1e-10) && isClose(p.u_r[e], q.u_r[e], 1e-10, 1e-10), "velocities");
			assert(isClose(p.aoa[e], q.aoa[e], 1e-9, 1e-10), "angles");
		}
		immutable double scale = sqrt(q.force[0]^^2 + q.force[1]^^2 + q.force[2]^^2);
		foreach(i; 0..3) assert(abs(p.force[i] - q.force[i]) < 1e-3*scale, "hub force");
		assert(abs(p.C_Q - q.C_Q) < 1e-3*scale && abs(p.C_Mx - q.C_Mx) < 1e-3*scale && abs(p.C_My - q.C_My) < 1e-3*scale, "hub moments");
	}
}

unittest {
	// The pitch rate carries a swept quarter chord with it: the change of the
	// section's velocities is that of its stations as the pitch changes.
	static import std.math;
	foreach(omega; [100.0, -100.0]) foreach(sweep; [0.4, -0.4]) {
		immutable double rate = 3.0, h = 1.0e-5;
		OneBladeCase still = { omega: omega, sweep: sweep, pitch: 0.1 };
		OneBladeCase turning = still, before = still, after = still;
		turning.pitch_rate = rate;
		before.pitch -= h;
		after.pitch += h;
		const p = one_blade(still), q = one_blade(turning), b = one_blade(before), a = one_blade(after);
		immutable Chunk s = sweep;
		immutable axes = swept_axes(s, still.pitch, sgn(omega));
		immutable double ca = std.math.cos(still.azimuth), sa = std.math.sin(still.azimuth);
		foreach(e; 0..p.u_t.length) {
			immutable double vx = rate*(a.x[e] - b.x[e])/(2*h), vy = rate*(a.y[e] - b.y[e])/(2*h), vz = rate*(a.z[e] - b.z[e])/(2*h);
			immutable double[3] v = [ca*vx + sa*vy, ca*vy - sa*vx, vz];
			double along(const Vector!(4, Chunk) d) { return v[0]*d[0][0] + v[1]*d[1][0] + v[2]*d[2][0]; }
			assert(abs(v[2]) > 1e-3);
			// u_t and u_p are over |Omega| R, scaled here by R.
			assert(isClose((q.u_p[e] - p.u_p[e])*abs(omega), along(axes.normal), 1e-5, 1e-6));
			assert(isClose((q.u_t[e] - p.u_t[e])*abs(omega), sgn(omega)*along(axes.across), 1e-5, 1e-6));
		}
	}
}

unittest {
	// An elastic lag velocity of a swept section moves it across the quarter
	// chord at the velocity times the cosine of the sweep.
	OneBladeCase still = { sweep: 0.4 };
	OneBladeCase lagging = still;
	lagging.lag_velocity = 0.01;
	const p = one_blade(still), q = one_blade(lagging);
	foreach(e; 0..p.u_t.length) assert(isClose(q.u_t[e] - p.u_t[e], 0.01*still.R*cos(0.4), 1e-9));
}

unittest {
	// The hub loads of a coned, pitched, swept blade, on a hinge at the shaft
	// or off it, are the sums of F and r x F over its stations, for either
	// sweep and direction of rotation.
	// C_Q is against the rotation; C_Mx and C_My are minus the air's moment.
	static import std.math;
	foreach(omega; [100.0, -100.0]) foreach(sweep; [0.0, 0.4, -0.4]) foreach(cone; [0.0, 0.12]) foreach(hinge; [0.0, 0.15]) {
		OneBladeCase c = { omega: omega, sweep: sweep, pitch: 0.15, twist: -0.05, chord: 0.05, hinge: hinge };
		immutable double cc = std.math.cos(cone), sc = std.math.sin(cone);
		c.axes = [[cc, 0.0, sc], [0.0, 1.0, 0.0], [-sc, 0.0, cc]];
		const o = one_blade(c);
		immutable double force = sqrt(o.summed_force[0]^^2 + o.summed_force[1]^^2 + o.summed_force[2]^^2);
		immutable double moment = sqrt(o.summed_moment[0]^^2 + o.summed_moment[1]^^2 + o.summed_moment[2]^^2);
		assert(force > 0 && moment > 0);
		foreach(i; 0..3) assert(abs(o.force[i] - o.summed_force[i]) < 1e-9*force, "hub force");
		assert(abs(o.C_Q + sgn(omega)*o.summed_moment[2]) < 1e-9*moment, "torque");
		assert(abs(o.C_Mx + o.summed_moment[0]) < 1e-9*moment && abs(o.C_My + o.summed_moment[1]) < 1e-9*moment, "hub moments");
	}
}

unittest {
	// The sections' own moment, nose up: on a flat blade along the hub's x it
	// turns the rotor about that axis alone; coned, part of it is torque.
	static import std.math;
	foreach(omega; [100.0, -100.0]) foreach(cone; [0.0, 0.3]) {
		OneBladeCase c = { omega: omega, azimuth: 0.0, chord: 0.05 };
		immutable double cc = std.math.cos(cone), sc = std.math.sin(cone);
		c.axes = [[cc, 0.0, sc], [0.0, 1.0, 0.0], [-sc, 0.0, cc]];
		OneBladeCase d = c;
		d.c_m = 0.05;
		const p = one_blade(c), q = one_blade(d);
		// 1/2 U^2 c^2 c_m along the blade, by the stations' weights. The nose is
		// at +y for a positive rotation, so nose up is about +x.
		double couple = 0;
		foreach(e; 0..p.u_t.length) {
			immutable double speed2 = (p.u_t[e]^^2 + p.u_p[e]^^2)*omega^^2;
			couple += 0.5*speed2*(c.chord*c.R)^^2*d.c_m*c.R*(1.0 - c.r_c)/p.u_t.length*(e == 0 || e == p.u_t.length - 1 ? 0.5 : 1.0);
		}
		// one_blade's loads are over pi and Omega^2.
		couple /= PI*omega^^2;
		immutable double sign = sgn(omega);
		assert(isClose(q.C_Mx - p.C_Mx, -sign*couple*cc, 1.0e-9));
		assert(abs(q.C_My - p.C_My) < 1.0e-9*couple);
		assert(isClose(q.C_Q - p.C_Q, -couple*sc, 1.0e-9, 1.0e-9*couple));
	}
}

unittest {
	// Flapping moves a swept, pitched section through the air at the flapping
	// velocity, whichever way its axes point.
	foreach(sweep; [0.0, 0.5]) foreach(pitch; [0.0, 0.5]) {
		OneBladeCase still = { sweep: sweep, pitch: pitch };
		OneBladeCase flapping = still;
		flapping.flapping_rate = 5.0;
		const p = one_blade(still), q = one_blade(flapping);
		foreach(e; 0..p.u_t.length) {
			immutable double r = still.r_c + (1.0 - still.r_c)*(e + 0.5)/p.u_t.length;
			immutable double change = sqrt((q.u_t[e] - p.u_t[e])^^2 + (q.u_p[e] - p.u_p[e])^^2 + (q.u_r[e] - p.u_r[e])^^2);
			assert(isClose(change, 5.0/still.omega*r*still.R, 1.0e-9));
		}
	}
}
