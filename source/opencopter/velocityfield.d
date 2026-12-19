/// The velocity at points in the flow, summed from every source in one place.
///
/// Each source (the freestream, each rotor, each wing, the fuselage) is a
/// struct with one method, add, that adds its velocity at global points to a
/// global sum. VelocityField composes them, so every receiver, whatever it is,
/// sees every source: a new source is added to the field once, not at each
/// place that needs a velocity.
///
/// A rotor's vorticity can be represented two ways: by its inflow model's
/// field or by the Biot-Savart velocity of its vortex filaments. A receiver
/// takes exactly one of them for each rotor, so no vorticity is counted twice;
/// representation() is the policy that chooses.
module opencopter.velocityfield;

import opencopter.aircraft;
import opencopter.inflow;
import opencopter.math;
import opencopter.memory;
import opencopter.wake;

import numd.linearalgebra.matrix;

/// What is asking for a velocity, so that a source can treat it as it must.
enum Receiver {
	trailed, /// a point of a rotor's tip vortex or inboard trailer
	shed, /// a point of a rotor's shed filament
}

/// How one rotor's vorticity acts on a receiver.
enum RotorRepresentation {
	inflow_model, /// the rotor's inflow model's field
	vortex_wake, /// Biot-Savart of the rotor's trailed vortex filaments
}

/// The receiver asking for a velocity, and the rotor and blade that own it.
struct VelocityQuery {
	Receiver receiver;
	size_t rotor_idx = size_t.max; /// Owner, or size_t.max for none.
	size_t blade_idx = size_t.max; /// ditto
	/// For points of the owner's own trailed vortices, where they left the
	/// blade: the owner's inflow model may convect them by it
	/// (InflowT.trailed_velocity_at). Null otherwise.
	const(TrailedPoints)* release;
}

/// A position chunk in global axes as a homogeneous vector.
Vector!(4, Chunk) global_points(immutable Chunk x, immutable Chunk y, immutable Chunk z) {
	auto xyz = Vector!(4, Chunk)(1);
	xyz.mData[0][] = x[];
	xyz.mData[1][] = y[];
	xyz.mData[2][] = z[];
	return xyz;
}

/// The field of one rotor's inflow model, in global axes.
struct RotorInflowSource(RS) {
	RS* rotor_state;
	size_t rotor_idx;

	void add(ref const VelocityQuery q, Vector!(4, Chunk) xyz, ref Vector!(4, Chunk) v) {
		auto model = rotor_state.inflow_model;
		auto xyz_local = model.frame.inverse_global_matrix * xyz;
		Vector!(4, Chunk) local;
		if(q.release !is null && q.rotor_idx == rotor_idx) {
			local = model.trailed_velocity_at(xyz_local, *q.release);
		} else {
			local = model.induced_velocity_at(xyz_local);
		}
		v += model.frame.global_matrix * local;
	}
}

/// Biot-Savart of one rotor's tip vortices and inboard trailers, as the
/// hybrid wake uses it.
struct RotorVortexSource(W, AS) {
	W* wake;
	AS* ac_state;
	size_t rotor_idx;

	void add(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		auto induced = (*wake).compute_wake_induced_velocities(x, y, z, *ac_state, rotor_idx, q.blade_idx, 0, true, false, false, false);
		v[0][] += induced.v_x[];
		v[1][] += induced.v_y[];
		v[2][] += induced.v_z[];
	}
}

/// The velocity one wing's vortex lattice induces, in global axes.
struct WingSource(WS) {
	WS* wing_state;

	void add(ref const VelocityQuery q, Vector!(4, Chunk) xyz, ref Vector!(4, Chunk) v) {
		auto model = wing_state.inflow_model;
		auto xyz_local = model.frame.inverse_global_matrix * xyz;
		auto induced = model.compute_wing_induced_vel_on_blade(xyz_local[0], xyz_local[1], xyz_local[2]);
		auto local = Vector!(4, Chunk)(0);
		local[0][] = induced.v_x[];
		local[1][] = induced.v_y[];
		local[2][] = induced.v_z[];
		v += model.frame.global_matrix * local;
	}
}

/// Every velocity source of an aircraft, for the receivers named in Receiver.
///
/// The sum is split in two, in this order: add_unsteady (the rotors, then the
/// wings), whose velocities a receiver may average along a filament, and
/// add_steady (the fuselage, then the freestream), smooth and steady, added
/// point by point afterwards. velocity_at adds both.
struct VelocityField(AS, W) {
	AS* ac_state;
	/// The wake whose filaments act where a rotor is represented by its
	/// vortex wake.
	W* vortex_wake;
	/// Rotor 0's vortex filaments convect rotor 1's wake (see representation).
	bool hybrid;

	/// How rotor source_rotor's vorticity acts on receiver q.
	RotorRepresentation representation(ref const VelocityQuery q, size_t source_rotor) const {
		// The wake is convected by the rotors' inflow models (no free-wake
		// self-induction yet), except that the hybrid wake convects rotor 1's
		// trailed wake by rotor 0's filaments.
		if(hybrid && q.receiver == Receiver.trailed && source_rotor == 0 && q.rotor_idx == 1) {
			return RotorRepresentation.vortex_wake;
		}
		return RotorRepresentation.inflow_model;
	}

	/// Adds the rotors' and wings' velocities at global points x, y, z to v.
	void add_unsteady(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		foreach(r_idx, ref rotor_state; ac_state.rotor_states) {
			final switch(representation(q, r_idx)) {
				case RotorRepresentation.inflow_model:
					auto xyz = global_points(x, y, z);
					auto source = RotorInflowSource!(typeof(rotor_state))(&rotor_state, r_idx);
					source.add(q, xyz, v);
					break;
				case RotorRepresentation.vortex_wake:
					auto source = RotorVortexSource!(W, AS)(vortex_wake, ac_state, r_idx);
					source.add(q, x, y, z, v);
					break;
			}
		}

		foreach(ref wing_state; ac_state.wing_states) {
			auto xyz = global_points(x, y, z);
			auto source = WingSource!(typeof(wing_state))(&wing_state);
			source.add(q, xyz, v);
		}
	}

	/// Adds the fuselage's velocity and the freestream at global points x, y,
	/// z to v.
	void add_steady(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		if(ac_state.fuselage !is null) {
			v += ac_state.fuselage.velocity_at(x, y, z);
		}
		foreach(k; 0..3) v[k][] += ac_state.freestream[k];
	}

	/// The velocity at global points x, y, z, in global axes.
	Vector!(4, Chunk) velocity_at(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z) {
		auto v = Vector!(4, Chunk)(0);
		add_unsteady(q, x, y, z, v);
		add_steady(q, x, y, z, v);
		return v;
	}
}

/// A field over an aircraft state, with the filaments of wake acting where a
/// rotor is represented by its vortex wake.
auto velocity_field(AS, W)(ref AS ac_state, ref W wake, bool hybrid) {
	return VelocityField!(AS, W)(&ac_state, &wake, hybrid);
}

/// ditto, for a wake held by pointer.
auto velocity_field(AS, W)(ref AS ac_state, W* wake, bool hybrid) {
	return VelocityField!(AS, W)(&ac_state, wake, hybrid);
}
