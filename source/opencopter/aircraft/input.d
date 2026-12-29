module opencopter.aircraft.input;

import opencopter.aircraft;
import opencopter.config;
import opencopter.memory;

import std.math : abs, fmod, PI;
import std.traits;

template is_aircraft_input_state(A) {
	enum bool is_aircraft_input_state = {
		static if(isPointer!(A)) {
			return isInstanceOf!(AircraftInputStateT, PointerTarget!A);
		} else {
			return isInstanceOf!(AircraftInputStateT, A);
		}
	}();
}

alias AircraftInputState = AircraftInputStateT!(ArrayContainer.none);

struct AircraftInputStateT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, RotorInputStateT!(AC), "rotor_inputs");
	mixin ArrayDeclMixin!(AC, WingInputStateT!(AC), "wing_inputs");

	this(size_t num_rotors, size_t num_blades, size_t num_wings, size_t num_chunks = 0) {
		mixin(array_ctor_mixin!(AC, "RotorInputStateT!(AC)", "rotor_inputs", "num_rotors"));
		
		mixin(array_ctor_mixin!(AC, "WingInputStateT!(AC)", "wing_inputs", "num_wings"));
		
		foreach(r_idx, ref rotor; rotor_inputs) {
			mixin(array_ctor_mixin!(AC, "double", "rotor.r_0", "num_blades"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_pitches", "num_blades"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_flapping_rate", "num_blades"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_flapping", "num_blades"));
			mixin(array_ctor_mixin!(AC, "BladeInputStateT!(AC)", "rotor.blade_inputs", "num_blades"));
			if(num_chunks > 0) {
				foreach(b_idx; 0..rotor.blade_inputs.length)
					rotor.blade_inputs[b_idx] = BladeInputStateT!(AC)(num_chunks);
			}
		}
	}

	this(size_t num_rotors, size_t[] num_blades, size_t num_wings) {
		mixin(array_ctor_mixin!(AC, "RotorInputStateT!(AC)", "rotor_inputs", "num_rotors"));
		
		mixin(array_ctor_mixin!(AC, "WingInputStateT!(AC)", "wing_inputs", "num_wings"));

		foreach(r_idx, ref rotor; rotor_inputs) {
			mixin(array_ctor_mixin!(AC, "double", "rotor.r_0", "num_blades[r_idx]"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_pitches", "num_blades[r_idx]"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_flapping_rate", "num_blades[r_idx]"));
			mixin(array_ctor_mixin!(AC, "double", "rotor.blade_flapping", "num_blades[r_idx]"));
			mixin(array_ctor_mixin!(AC, "BladeInputStateT!(AC)", "rotor.blade_inputs", "num_blades[r_idx]"));
		}
	}

	/++
	 +	Constructor that also allocates per-station deflection/velocity
	 +	arrays on each `BladeInputStateT`. `num_chunks[r_idx]` is the
	 +	number of radial stations for rotor `r_idx`. Pass 0 for any rotor
	 +	that should keep empty per-station arrays.
	 +/
	this(size_t num_rotors, size_t[] num_blades, size_t num_wings, size_t[] num_chunks) {
		this(num_rotors, num_blades, num_wings);
		foreach(r_idx, ref rotor; rotor_inputs) {
			if(num_chunks.length > r_idx && num_chunks[r_idx] > 0) {
				foreach(b_idx; 0..rotor.blade_inputs.length)
					rotor.blade_inputs[b_idx] = BladeInputStateT!(AC)(num_chunks[r_idx]);
			}
		}
	}
	// Orientation data?
}

template is_blade_input_state(A) {
	enum bool is_blade_input_state = {
		static if(isPointer!(A)) {
			return isInstanceOf!(BladeInputStateT, PointerTarget!A);
		} else {
			return isInstanceOf!(BladeInputStateT, A);
		}
	}();
}

alias BladeInputState = BladeInputStateT!(ArrayContainer.none);

/++
 +	Per-station blade deflection input state.
 +
 +	Contains per-station deflection arrays that represent deltas from
 +	the base blade shape. These deflections are combined with the base
 +	geometry when computing global x,y,z positions of each radial station.
 +
 +	Uses plain Chunk[] arrays (not ArrayDeclMixin) so the per-station
 +	data is always accessible via value semantics (chunk[idx][]), which
 +	is required for the SIMD-style position/twist accumulation in the
 +	blade element solver. This holds for both ArrayContainer.none and
 +	ArrayContainer.array variants.
 +/
extern (C++) struct BladeInputStateT(ArrayContainer AC) {
	/++
	 +	Per-blade collective pitch (radians).
	 +	Default: `inf` (sentinel meaning "not set", fall back to legacy array).
	 +/
	double pitch = double.infinity;
	/++
	 +	Per-blade flapping angle (radians).
	 +	Default: `inf` (sentinel meaning "not set", fall back to legacy array).
	 +	Like the legacy blade_flapping array, it is carried for the caller and
	 +	not read by the solver: the blade flaps through its frame, and the
	 +	flapping velocity comes from flapping_rate.
	 +/
	double flapping = double.infinity;
	/++
	 +	Per-blade flapping rate (rad/s).
	 +	Default: `inf` (sentinel meaning "not set", fall back to legacy array).
	 +/
	double flapping_rate = double.infinity;
	/++
	 +	Feathering rate of the blade (rad/s, nose up positive). Unlike the
	 +	inputs above it has no legacy array: 0, the default, is no rate.
	 +/
	double pitch_rate = 0.0;
	/++
	 +	Per-blade initial vortex core size (non-dim).
	 +	Default: `inf` (sentinel meaning "not set", fall back to legacy array).
	 +/
	double r_0 = double.infinity;

	/++
	 +	Per-station flapping displacement (over R, along z of the blade frame).
	 +/
	Chunk[] flap_deflection;
	/++
	 +	Per-station lagging displacement (over R, along y of the blade frame).
	 +/
	Chunk[] lag_deflection;
	/++
	 +	Per-station twist angle delta (radians).
	 +/
	Chunk[] twist_deflection;
	/++
	 +	Per-station rate of the twist angle (rad/s, nose up positive).
	 +/
	Chunk[] twist_rate;
	/++
	 +	Per-station flapping velocity (over the tip speed, positive up).
	 +/
	Chunk[] flap_velocity;
	/++
	 +	Per-station lagging velocity (over the tip speed, positive toward the
	 +	leading edge: along y of the blade frame for counter-clockwise rotation
	 +	and against it for clockwise).
	 +/
	Chunk[] lag_velocity;

	this(size_t num_chunks) {
		flap_deflection = new Chunk[num_chunks];
		lag_deflection = new Chunk[num_chunks];
		twist_deflection = new Chunk[num_chunks];
		twist_rate = new Chunk[num_chunks];
		flap_velocity = new Chunk[num_chunks];
		lag_velocity = new Chunk[num_chunks];

		foreach(i; 0..num_chunks) {
			flap_deflection[i][] = 0.0;
			lag_deflection[i][] = 0.0;
			twist_deflection[i][] = 0.0;
			twist_rate[i][] = 0.0;
			flap_velocity[i][] = 0.0;
			lag_velocity[i][] = 0.0;
		}
	}
}

template is_rotor_input_state(A) {
	enum bool is_rotor_input_state = {
		static if(isPointer!(A)) {
			return isInstanceOf!(RotorInputStateT, PointerTarget!A);
		} else {
			return isInstanceOf!(RotorInputStateT, A);
		}
	}();
}

alias RotorInputState = RotorInputStateT!(ArrayContainer.none);
extern (C++) struct RotorInputStateT(ArrayContainer AC) {
	double angular_velocity; // rad/s
	double angular_accel; // rad/s^2
	double azimuth; // radians
	/++
	 +	Distance of the blades' flap hinge from the shaft, over the rotor
	 +	radius. A section's plunge from the flapping rate is
	 +	(r - flap_hinge_offset) beta_dot. 0, a hinge on the shaft, by default.
	 +/
	double flap_hinge_offset = 0.0;

	/++
	 +	DEPRECATED: Use `blade_inputs[blade_idx].r_0` instead.
	 +	Per-blade initial core radius of the tip vortex, over R.
	 +/
	mixin ArrayDeclMixin!(AC, double, "r_0");
	/++
	 +	DEPRECATED: Use `blade_inputs` for new code.
	 +	Per-blade pitch (radians), read every timestep.
	 +/
	mixin ArrayDeclMixin!(AC, double, "blade_pitches");
	/++
	 +	DEPRECATED: Use `blade_inputs` for new code.
	 +	Per-blade flapping rate (rad/s), read every timestep.
	 +/
	mixin ArrayDeclMixin!(AC, double, "blade_flapping_rate");
	/++
	 +	DEPRECATED: Use `blade_inputs` for new code.
	 +	Per-blade flapping angle (radians), read every timestep.
	 +/
	mixin ArrayDeclMixin!(AC, double, "blade_flapping");

	/++
	 +	Per-blade deflection input states (new API).
	 +	Each element contains per-station flap/lag/twist deflection arrays.
	 +/
	mixin ArrayDeclMixin!(AC, BladeInputStateT!(AC), "blade_inputs");

	// The values the solver uses: a blade input where one is set, else the
	// legacy per-blade array. A blade input's scalars are unset at infinity.

	/// Pitch of a blade (radians).
	extern(D) double effective_pitch(size_t blade_idx) {
		if(blade_inputs.length > blade_idx && blade_inputs[blade_idx].pitch != double.infinity) return blade_inputs[blade_idx].pitch;
		return blade_pitches[blade_idx];
	}

	/// Flapping rate of a blade (rad/s).
	extern(D) double effective_flapping_rate(size_t blade_idx) {
		if(blade_inputs.length > blade_idx && blade_inputs[blade_idx].flapping_rate != double.infinity) return blade_inputs[blade_idx].flapping_rate;
		return blade_flapping_rate[blade_idx];
	}

	/// Feathering rate of a blade (rad/s).
	extern(D) double pitch_rate(size_t blade_idx) {
		return blade_inputs.length > blade_idx ? blade_inputs[blade_idx].pitch_rate : 0.0;
	}

	/// Initial tip-vortex core radius of a blade (over the rotor radius).
	extern(D) double effective_r_0(size_t blade_idx) {
		if(blade_inputs.length > blade_idx && blade_inputs[blade_idx].r_0 != double.infinity) return blade_inputs[blade_idx].r_0;
		return r_0[blade_idx];
	}

	/++
	 +	A blade's per-station input `field` (flap_deflection, lag_deflection,
	 +	twist_deflection, twist_rate, flap_velocity or lag_velocity) at a chunk, or null
	 +	when the blade has none there.
	 +/
	extern(D) const(Chunk)* station_input(string field)(size_t blade_idx, size_t chunk_idx) {
		if(blade_inputs.length <= blade_idx) return null;
		auto values = mixin("blade_inputs[blade_idx]."~field);
		return values.length > chunk_idx ? &values[chunk_idx] : null;
	}
}

template is_wing_input_state(A) {
	enum bool is_wing_input_state = {
		static if(isPointer!(A)) {
			return isInstanceOf!(WingInputStateT, PointerTarget!A);
		} else {
			return isInstanceOf!(WingInputStateT, A);
		}
	}();
}

alias WingInputState = WingInputStateT!(ArrayContainer.none);
extern (C++) struct WingInputStateT(ArrayContainer AC) {
	double angle_of_attack; // rad
	double cos_aoa;
	double sin_aoa;
	double freestream_velocity; // m/s
}

void basic_aircraft_rotor_dynamics(RIS)(auto ref RIS ac_input, double dt) {
	foreach(ref rotor; ac_input.rotor_inputs) {
		basic_single_rotor_dynamics(rotor, dt);
	}
}

double basic_single_rotor_dynamics(RIS)(auto ref RIS input_state, double dt) {
	double angle = input_state.angular_velocity*dt + 0.5*input_state.angular_accel*dt*dt;

	input_state.azimuth += angle;

	// Keep the azimuth between -2*PI and 2*PI so we don't
	// lose fp precicion as the sim marches in time and
	// the azimuth grows unbounded (in either direction).
	if(abs(input_state.azimuth) > 2.0*PI) {
		input_state.azimuth = fmod(input_state.azimuth, 2.0*PI);
	}

	return angle;
}
