/// The velocity at points in the flow, summed from every source in one place.
///
/// Each source (the freestream, the rotors, each wing, the fuselage) is a
/// struct with one method, add, that adds its velocity at global points to a
/// global sum. VelocityField composes them, so every receiver, whatever it is,
/// sees every source: a new source is added to the field once, not at each
/// place that needs a velocity.
///
/// A rotor's vorticity can be represented two ways: by its inflow model's
/// field or by the Biot-Savart velocity of its vortex filaments. A receiver
/// takes exactly one of them for each rotor, so no vorticity is counted twice;
/// representation() is the policy that chooses. The wake is convected by the
/// inflow models, but for the hybrid wake, where rotor 0's filaments convect
/// rotor 1's trailed wake; loads (blades, wings, the fuselage) take the
/// filaments.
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
	blade, /// a blade section
	wing, /// a wing control point
	fuselage, /// a fuselage panel
	/// A point in the flow that sees the rotors as the wake does, by their
	/// inflow models: the field that convects the wake.
	probe_convection,
	/// A point in the flow that sees the rotors as the loads do, by their
	/// filaments.
	probe_loads,
}

/// Whether a receiver sees the rotors by their filaments, as the loads do,
/// rather than by their inflow models, as the wake is convected.
bool sees_rotor_filaments(Receiver r) {
	return r == Receiver.blade || r == Receiver.wing || r == Receiver.fuselage || r == Receiver.probe_loads;
}

/// How one rotor's vorticity acts on a receiver.
enum RotorRepresentation {
	inflow_model, /// the rotor's inflow model's field
	vortex_wake, /// Biot-Savart of the rotor's vortex filaments
}

/// Which sources to sum, in the order they are added.
enum Sources : uint {
	/// The rotors' trailed vortices; where a rotor is represented by its
	/// inflow model, its whole field.
	rotor_trailed = 1,
	/// The rotors' shed filaments and the other blades' bound vortices, where
	/// a rotor is represented by its filaments (an inflow model has no
	/// separate part for them).
	rotor_shed = 2,
	wings = 4,
	fuselage = 8,
	freestream = 16,
	rotors = rotor_trailed | rotor_shed,
	/// The sources a receiver may average along a filament.
	unsteady = rotors | wings,
	/// Smooth and steady, added point by point.
	steady = fuselage | freestream,
	all = unsteady | steady,
	/// Everything but the freestream: the disturbance of the aircraft.
	induced = rotors | wings | fuselage,
}

/// The receiver asking for a velocity, and the rotor, blade and chunk that
/// own it.
struct VelocityQuery {
	Receiver receiver;
	size_t rotor_idx = size_t.max; /// Owner, or size_t.max for none.
	size_t blade_idx = size_t.max; /// ditto
	size_t wing_idx = size_t.max; /// ditto, for a wing control point
	size_t chunk_idx = 0; /// Blade chunk, for blade-vortex interaction tracking.
	/// For a blade: chunks of its own trailers left out, those its near-wake
	/// solve represents.
	size_t own_trailer_skip = 0;
	/// For a blade: record blade-vortex interactions with the tip vortices.
	bool track_bwi = false;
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
		immutable local = model.induced_velocity_at(xyz_local);
		v += model.frame.global_matrix * local;
	}
}

/// Biot-Savart of the rotors' vortex filaments: of one rotor's trailed
/// vortices for the hybrid wake, of every rotor's for the loads receivers.
struct RotorVortexSource(W, AS) {
	W* wake;
	AS* ac_state;

	/// The trailed vortices of rotor source_rotor, for a convected receiver.
	void add_rotor(ref const VelocityQuery q, size_t source_rotor, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		auto induced = (*wake).compute_wake_induced_velocities(x, y, z, *ac_state, source_rotor, q.blade_idx, 0, true, false, false, false);
		add_induced(induced, v);
	}

	/// Every rotor's filaments, for a loads receiver: parts says which.
	void add_all(ref const VelocityQuery q, Sources parts, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		final switch(q.receiver) {
			case Receiver.blade:
				// The blade's own bound vortex is its lifting line and is left
				// out, as are its own trailers within the near wake.
				if(parts & Sources.rotor_trailed) {
					auto induced = (*wake).compute_wake_induced_velocities(x, y, z, *ac_state, q.rotor_idx, q.blade_idx, q.chunk_idx, false, false, true, q.track_bwi, q.own_trailer_skip);
					add_induced(induced, v);
				}
				if(parts & Sources.rotor_shed) {
					auto induced = (*wake).compute_wake_induced_velocities(x, y, z, *ac_state, q.rotor_idx, q.blade_idx, 0, false, true, false, false);
					add_induced(induced, v);
				}
				break;
			case Receiver.wing:
			case Receiver.fuselage:
			case Receiver.probe_loads:
				assert((parts & Sources.rotors) == Sources.rotors, "away from the blades the rotors' filaments act whole");
				auto induced = (*wake).compute_wake_induced_velocities_on_wing(*ac_state, x, y, z);
				add_induced(induced, v);
				break;
			case Receiver.trailed:
			case Receiver.shed:
			case Receiver.probe_convection:
				assert(0, "a receiver that sees the inflow models takes the rotors one at a time");
		}
	}

	/// Every rotor's trailed vortices at chordwise points at[i] of a blade
	/// chunk; far ones act once, at (x, y, z).
	void trailed_at(size_t N)(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref const Chunk[3][N] at, size_t samples, ref Chunk[3][N] v) {
		(*wake).compute_trailed_velocities(*ac_state, q.rotor_idx, q.blade_idx, q.own_trailer_skip, x, y, z, at, samples, v);
	}

	private static void add_induced(I)(ref const I induced, ref Vector!(4, Chunk) v) {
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

/// Every velocity source of an aircraft.
///
/// add sums the sources a mask names into a global velocity, always in the
/// order of Sources: the rotors, the wings, the fuselage, the freestream. A
/// receiver that averages part of the sum along a filament adds
/// Sources.unsteady, averages, and then adds Sources.steady.
struct VelocityField(AS, W) {
	AS* ac_state;
	/// The wake whose filaments act where a rotor is represented by them.
	W* vortex_wake;
	/// Rotor 0's vortex filaments convect rotor 1's trailed wake (see representation).
	bool hybrid;

	/// How rotor source_rotor's vorticity acts on receiver q.
	RotorRepresentation representation(ref const VelocityQuery q, size_t source_rotor) const {
		if(q.receiver.sees_rotor_filaments) return RotorRepresentation.vortex_wake;
		// The wake is convected by the rotors' inflow models (no free-wake
		// self-induction yet), except that the hybrid wake convects rotor 1's
		// trailed wake by rotor 0's filaments.
		if(hybrid && q.receiver == Receiver.trailed && source_rotor == 0 && q.rotor_idx == 1) {
			return RotorRepresentation.vortex_wake;
		}
		return RotorRepresentation.inflow_model;
	}

	/// Adds the velocities of the sources in mask at global points x, y, z to v.
	void add(ref const VelocityQuery q, Sources mask, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref Vector!(4, Chunk) v) {
		auto vortices = RotorVortexSource!(W, AS)(vortex_wake, ac_state);

		if(mask & Sources.rotors) {
			if(q.receiver.sees_rotor_filaments) {
				vortices.add_all(q, cast(Sources)(mask & Sources.rotors), x, y, z, v);
			} else if(mask & Sources.rotor_trailed) {
				foreach(r_idx, ref rotor_state; ac_state.rotor_states) {
					final switch(representation(q, r_idx)) {
						case RotorRepresentation.inflow_model:
							auto source = RotorInflowSource!(typeof(rotor_state))(&rotor_state, r_idx);
							source.add(q, global_points(x, y, z), v);
							break;
						case RotorRepresentation.vortex_wake:
							vortices.add_rotor(q, r_idx, x, y, z, v);
							break;
					}
				}
			}
		}

		if(mask & Sources.wings) {
			foreach(w_idx, ref wing_state; ac_state.wing_states) {
				// A wing's own lattice is in its influence matrix.
				if(q.receiver == Receiver.wing && q.wing_idx == w_idx) continue;
				auto source = WingSource!(typeof(wing_state))(&wing_state);
				source.add(q, global_points(x, y, z), v);
			}
		}

		if((mask & Sources.fuselage) && ac_state.fuselage !is null && q.receiver != Receiver.fuselage) {
			v += ac_state.fuselage.velocity_at(x, y, z);
		}

		if(mask & Sources.freestream) {
			foreach(k; 0..3) v[k][] += ac_state.freestream[k];
		}
	}

	/// Sources.rotor_trailed for a blade section at several points of its
	/// chord: v[i] is the velocity at at[i], i < samples. Vortices far from the
	/// section act once, at (x, y, z).
	void trailed_at(size_t N)(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref const Chunk[3][N] at, size_t samples, ref Chunk[3][N] v) {
		assert(q.receiver == Receiver.blade);
		RotorVortexSource!(W, AS)(vortex_wake, ac_state).trailed_at(q, x, y, z, at, samples, v);
	}

	/// The velocity of the sources in mask at global points x, y, z, in
	/// global axes.
	Vector!(4, Chunk) velocity_at(ref const VelocityQuery q, immutable Chunk x, immutable Chunk y, immutable Chunk z, Sources mask = Sources.all) {
		auto v = Vector!(4, Chunk)(0);
		add(q, mask, x, y, z, v);
		return v;
	}
}

/// A field over an aircraft state, with the filaments of wake acting where a
/// rotor is represented by them.
auto velocity_field(AS, W)(ref AS ac_state, ref W wake, bool hybrid = false) {
	return VelocityField!(AS, W)(&ac_state, &wake, hybrid);
}

/// ditto, for a wake held by pointer.
auto velocity_field(AS, W)(ref AS ac_state, W* wake, bool hybrid = false) {
	return VelocityField!(AS, W)(&ac_state, wake, hybrid);
}
