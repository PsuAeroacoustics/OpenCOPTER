module opencopter.wake;

import opencopter.aircraft;
import opencopter.atmosphere;
import opencopter.config;
import opencopter.inflow;
import opencopter.math;
import opencopter.memory;
import opencopter.bwi;
import opencopter.segments;
import opencopter.sheetrollup;
import opencopter.velocityfield;

import numd.linearalgebra.matrix;

import std.algorithm;
import std.conv : to;
import std.math;
import std.stdio;
import std.traits;
import std.typecons;
import std.stdio : writeln;

extern (C++) struct FilamentChunk {
	Chunk x;
	Chunk y;
	Chunk z;
	Chunk x_e;  // Nitya: what is this?
	Chunk gamma; // Vortex circulation
	Chunk phi; // Time marched wake strain integral
	Chunk r_c; // vortex core radius.
	Chunk r_0; // vortex core radius.
	Chunk dx;
	Chunk dy;
	Chunk dz;
	Chunk l_0;
	Chunk v_z;
	Chunk volume;
	Chunk d_volume;
}

extern (C++) struct VortexFilamentT(ArrayContainer AC) {

	//Nitya: mixin template from "memory.d" used here 
	//		 '!' before parentheses is for type declaration 
	// 		declaring an array of FilamentChunk named chunks 	
	mixin ArrayDeclMixin!(AC, FilamentChunk, "chunks");
	// 09/02: Nitya
	// mixin ArrayDeclMixin!(AC, BWIinputsChunk, "BWI_inputs");

	size_t length;

	this(size_t wake_history) {

		assert(wake_history % chunk_size == 0);

		immutable num_chunks = wake_history/chunk_size;

		// Nitya: definig the size of the array "chunks"
		// 		IS D CASE SENSITIVE?? YESSS
		mixin(array_ctor_mixin!(AC, "FilamentChunk", "chunks", "num_chunks"));
		// 09/02: Nitya
		// mixin(array_ctor_mixin!(AC, "BWIinputsChunk", "BWI_inputs", "num_chunks"));

		foreach(ref chunk; chunks) {
			chunk.gamma[] = 0;
			chunk.phi[] = 0;
			// Those of the newest point, which has not moved yet.
			chunk.v_z[] = 0;
			chunk.d_volume[] = 0;
			chunk.r_c = 0.00001;
		}

		length = 0;
	}

	this(FilamentChunk* slice, size_t slice_length) {
		mixin(array_ctor_mixin_slice!(AC, "FilamentChunk", "chunks", "cast(FilamentChunk[])slice[0..slice_length]"));

		foreach(ref chunk; chunks) {
			chunk.gamma[] = 0;
			chunk.phi[] = 0;
			// Those of the newest point, which has not moved yet.
			chunk.v_z[] = 0;
			chunk.d_volume[] = 0;
			chunk.r_c = 0.000001;
		}

		length = 0;
	}
}

extern(C++) struct ShedVortexT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, VortexFilamentT!(AC), "shed_filaments");

	private size_t shed_wake_length;
	// Nitya: WHERE DO WE GET shed_wake_length FROM?
	this(size_t radial_elements, size_t _shed_wake_length) {
		shed_wake_length = _shed_wake_length;
		immutable radial_chunks = radial_elements/chunk_size;

		auto shed_filament_mem = new FilamentChunk[radial_chunks*shed_wake_length];
		mixin(array_ctor_mixin!(AC, "VortexFilamentT!(AC)", "shed_filaments", "shed_wake_length"));

		foreach(i, ref shed_filament; shed_filaments) {
			shed_filament = VortexFilamentT!AC(&shed_filament_mem[i*radial_chunks], radial_chunks);
		}
	}
}

/++
 +	A set of trailed vortex filaments released by one blade. RotorWakeT keeps
 +	the tip vortex, or the outermost filament of the outboard sheet, in
 +	tip_vortices and the blade's other trailed filaments here.
 +/
extern(C++) struct TipVortexT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, VortexFilamentT!(AC), "trailing_filaments");

	/// How many of them, the last ones, carry the outboard sheet with the tip
	/// vortex: its other groups and, last, the reversed tip's. 0 without a
	/// sheet, where the tip vortex is the whole of it.
	size_t num_sheet = 0;

	this(size_t num_trailers, size_t wake_history) {
		mixin(array_ctor_mixin!(AC, "VortexFilamentT!(AC)", "trailing_filaments", "num_trailers"));
		foreach(ref filament; trailing_filaments) {
			filament = VortexFilamentT!AC(wake_history);
		}
	}
}

/// One trailed vortex as it acts far from it: a filament on its own, or the
/// filaments of a sheet lumped at their centre.
struct LumpedFilament {
	/// The filaments it stands for: 0 the tip vortex, k the blade's
	/// trailing filament k - 1.
	size_t[] members;
	FilamentChunk[] chunks;
	/// Centre and radius of a sphere around each chunk's segments and those
	/// of its members; the radius is negative past the end of the filament.
	double[4][] sphere;
	/// Whether the chunk has no circulation.
	bool[] empty;
	/// The chunks' segments.
	SegmentCache segments;
}

/// The trailed vortices of one blade as they act far from them, and the
/// segments of all its vortices, which update_wake brings up to date. Empty
/// for a wake it has not touched, whose filaments are then summed as they are.
struct FarTrailers {
	/// Distance past which they act so.
	double reach = double.infinity;
	LumpedFilament[] filaments;
	/// The segments of each trailed filament: 0 the tip vortex, k the
	/// blade's trailing filament k - 1.
	SegmentCache[] members;
	/// Those of its shed filaments.
	SegmentCache shed;
	/// Those of its bound vortex, during a step only (see hold_bound_segments).
	SegmentCache bound;
}

alias VortexFilament = VortexFilamentT!(ArrayContainer.none);

alias RotorWake = RotorWakeT!(ArrayContainer.none);

extern(C++) struct RotorWakeT(ArrayContainer AC) {
		
	mixin ArrayDeclMixin!(AC, VortexFilamentT!(AC), "tip_vortices");
	mixin ArrayDeclMixin!(AC, ShedVortexT!(AC), "shed_vortices");
	/++
	 +	Per blade, the trailed filaments besides the one in tip_vortices: the
	 +	trailers of the inboard vortex sheet, root first, then the other
	 +	filaments of the outboard sheet, from the tip in, and the reversed tip
	 +	vortex. The blade's NearWakeSettings set how many; update_wake sizes them.
	 +/
	mixin ArrayDeclMixin!(AC, TipVortexT!(AC), "inboard_trailers");
	// 09/02: Nitya
	mixin ArrayDeclMixin!(AC, VortexInteraction_multiRotorT!(AC), "interaction_perRotor");

	/// Per blade, its trailed vortices as they act far away.
	FarTrailers[] far_trailers;

	Chunk[][] last_gammas;

	size_t current_shed_idx;
	alias tip_vortices this;

	size_t shed_update_rate;

	this(size_t num_blades, size_t radial_elements, size_t _shed_update_rate, size_t num_rotors) {

		mixin(array_ctor_mixin!(AC, "VortexFilamentT!(AC)", "tip_vortices", "num_blades"));
		mixin(array_ctor_mixin!(AC, "ShedVortexT!(AC)", "shed_vortices", "num_blades"));
		mixin(array_ctor_mixin!(AC, "TipVortexT!(AC)", "inboard_trailers", "num_blades"));
		// 09/02: Nitya
		mixin(array_ctor_mixin!(AC, "VortexInteraction_multiRotorT!(AC)", "interaction_perRotor", "num_rotors"));
		debug writeln("interaction_perRotor.length:", interaction_perRotor.length);

		far_trailers = new FarTrailers[num_blades];
		last_gammas = new Chunk[][num_blades];

		foreach(ref gamma_array; last_gammas) {
			gamma_array = new Chunk[radial_elements/chunk_size];
			foreach(ref gamma_chunk; gamma_array) {
				gamma_chunk[] = 0;
			}
		}
		current_shed_idx = 0;
		shed_update_rate = _shed_update_rate;
	}
}

template is_wake(A) {
	enum bool is_wake = {
		return true;
		// Nitya: isInstanceOf(S, T) check if template T is an instance of S 
		// static if(isPointer!(A)) {
		// 	return isInstanceOf!(WakeT, PointerTarget!A);
		// } else {
		// 	return isInstanceOf!(WakeT, A);
		// }
	}();
}

alias Wake = WakeT!(ArrayContainer.none);

/// The same value for each of num_rotors rotors.
private size_t[] per_rotor(size_t num_rotors, size_t value) {
	auto values = new size_t[num_rotors];
	values[] = value;
	return values;
}

/++
 +	Holds the wake data for the specified number of rotors. This represents a single timestep
 +/
struct WakeT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, RotorWakeT!(AC), "rotor_wakes");

	// The scalar forms give every rotor the same blade count or wake length.
	this(size_t num_rotors, size_t num_blades, size_t wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {
		this(num_rotors, per_rotor(num_rotors, num_blades), per_rotor(num_rotors, wake_history), radial_elements, shed_history, shed_release);
	}

	/// ditto
	this(size_t num_rotors, size_t num_blades, const(size_t[]) wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {
		this(num_rotors, per_rotor(num_rotors, num_blades), wake_history, radial_elements, shed_history, shed_release);
	}

	/// ditto
	this(size_t num_rotors, const(size_t[]) num_blades, size_t wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {
		this(num_rotors, num_blades, per_rotor(num_rotors, wake_history), radial_elements, shed_history, shed_release);
	}

	this(size_t num_rotors, const(size_t[]) num_blades, const(size_t[]) wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {

		auto actual_wake_history = wake_history.map!(w => w%chunk_size == 0 ? w : w + (chunk_size - w%chunk_size)).array;

		immutable actual_radial_elements = radial_elements%chunk_size == 0 ? radial_elements : radial_elements + (chunk_size - radial_elements%chunk_size);

		mixin(array_ctor_mixin!(AC, "RotorWakeT!(AC)", "rotor_wakes", "num_rotors"));
		foreach(r_idx, ref rotor_wake; rotor_wakes) {

			rotor_wake = RotorWakeT!AC(num_blades[r_idx], actual_radial_elements, shed_release[r_idx], num_rotors);
			foreach(ref filament; rotor_wake.tip_vortices) {
				filament = VortexFilamentT!AC(actual_wake_history[r_idx]);
			}

			foreach(ref shed_vortex; rotor_wake.shed_vortices) {
				shed_vortex = ShedVortexT!AC(actual_radial_elements, shed_history[r_idx]);
			}
			
			// 09/02: Nitya
			foreach(r_idx2, ref interaction; rotor_wake.interaction_perRotor) {
			 	interaction = VortexInteraction_multiRotorT!AC(num_blades[r_idx], num_blades[r_idx2], actual_wake_history[r_idx], actual_radial_elements);
			}

		}
	}
}

template is_wake_history(A) {
	enum bool is_wake_history = {
		static if(isPointer!(A)) {
			return isInstanceOf!(WakeHistoryT, PointerTarget!A);
		} else {
			return isInstanceOf!(WakeHistoryT, A);
		}
	}();
}

alias WakeHistory = WakeHistoryT!(ArrayContainer.none);

/++
 +	Contains the history of the wake at each timestep. The number of timesteps
 +	to store is configurable, but at least 2 are required.
 +/
struct WakeHistoryT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, WakeT!(AC), "history");
	alias history this;
	// Nitya: AM I ALIASING 'HISTORY' AS 'THIS' (constructor)?

	immutable double a1 =  6.5e-5;
	bool hybrid = false;

	/// By rotor and blade, the roll-up of the outboard sheets.
	SheetHistory[][] sheets;

	this(size_t num_rotors, const(size_t[]) num_blades, const(size_t[]) wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {

		this.hybrid = hybrid;
		a1 = _a1;

		mixin(array_ctor_mixin!(AC, "WakeT!(AC)", "history", "time_history"));

		foreach(ref wake; history) {
			wake = WakeT!AC(num_rotors, num_blades, wake_history, radial_elements, shed_history, shed_release);
		}

		sheets = new SheetHistory[][num_rotors];
		foreach(r_idx, ref rotor_sheets; sheets) rotor_sheets = new SheetHistory[num_blades[r_idx]];
	}

	// The scalar forms give every rotor the same blade count or wake length.
	this(size_t num_rotors, size_t num_blades, size_t wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {
		this(num_rotors, per_rotor(num_rotors, num_blades), per_rotor(num_rotors, wake_history), time_history, radial_elements, shed_history, shed_release, _a1, hybrid);
	}

	/// ditto
	this(size_t num_rotors, size_t num_blades, const(size_t[]) wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {
		this(num_rotors, per_rotor(num_rotors, num_blades), wake_history, time_history, radial_elements, shed_history, shed_release, _a1, hybrid);
	}

	/// ditto
	this(size_t num_rotors, const(size_t[]) num_blades, size_t wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {
		this(num_rotors, num_blades, per_rotor(num_rotors, wake_history), time_history, radial_elements, shed_history, shed_release, _a1, hybrid);
	}

	void push_back_wake() {
		for(size_t i = history.length - 1; i > 0; i--) {
			foreach(rotor_idx, ref rotor_wake; history[i - 1].rotor_wakes) {
				foreach(blade_idx, ref filament; rotor_wake.tip_vortices) {
					foreach(f_idx, ref shed_filament; rotor_wake.shed_vortices[blade_idx].shed_filaments) {
						foreach(chunk_idx, ref chunk; shed_filament.chunks) {
							auto fil = history[i].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments[f_idx];
							fil.chunks[chunk_idx] = chunk;
						// Nitya: AM I ASSIGNING CHUNK BACK TO CHUNK?? 
						//        Remember chunk is from history[i-1]!!
						}
					}
					foreach(chunk_idx, ref chunk; filament.chunks) {
						history[i].rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks[chunk_idx] = chunk;
					}
					foreach(t_idx, ref trailer; rotor_wake.inboard_trailers[blade_idx].trailing_filaments) {
						foreach(chunk_idx, ref chunk; trailer.chunks) {
							history[i].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[t_idx].chunks[chunk_idx] = chunk;
						}
					}
				}
			}
		}
	}
}

double[] get_wake_component(string value, VF)(auto ref VF filament) {
	
	immutable elements = filament.chunks.length * chunk_size;

	double[] d = new double[elements];

	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		immutable remaining = elements - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("d[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
	return d;
}

void get_wake_component(string value, VF)(auto ref VF filament, double[] d) {
	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= d.length) break; // shorter than the blade
		immutable remaining = d.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("d[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
}

void fill_wake_xyz_rotor_frame(RG, VF)(auto ref RG rotor, auto ref VF filament, double[] x, double[] y, double[] z) {
	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		if(out_start_idx >= x.length) break; // shorter than the blade
		immutable remaining = x.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		auto xyz_chunk = Vector!(4, Chunk)(1);
		xyz_chunk.mData[0][] = chunk.x[];
		xyz_chunk.mData[1][] = chunk.y[];
		xyz_chunk.mData[2][] = chunk.z[];

		auto xyz_tpp = rotor.frame.parent.inverse_global_matrix * xyz_chunk; //back corrected!!

		x[out_start_idx..out_end_idx] = xyz_tpp[0][0..in_end_idx];
		y[out_start_idx..out_end_idx] = xyz_tpp[1][0..in_end_idx];
		z[out_start_idx..out_end_idx] = xyz_tpp[2][0..in_end_idx];

		//mixin("d[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
}

import std.algorithm : map, fold, maxElement, minElement;
import std.array;
import std.range;

extern(C++) struct InducedVelocities {
	Chunk v_x;
	Chunk v_y;
	Chunk v_z;
}

import std.math : PI;
immutable Chunk one_over_four_pi = 1.0/(4.0*PI);

import std.parallelism;

InducedVelocities compute_filament_induced_velocities(FC, BWI)(auto ref FC chunks, immutable Chunk x, immutable Chunk y, immutable Chunk z, size_t chunk_offset, auto ref BWI BWIinputs, immutable Chunk x_old, immutable Chunk y_old, immutable Chunk z_old, size_t blade_chunk_idx = 0, bool save_BWIinputs = false, size_t chunk_stop = size_t.max) {

	InducedVelocities ret;
	// Nitya: I think I have to have a tuple or new struct defined for outputting the things I need
	//		  Check if we can store the required values in FC "chunks"
	Chunk[chunk_size] v_x, v_y, v_z;

	foreach(n_idx; 0..Chunk.length) {
		v_x[n_idx][] = 0;
		v_y[n_idx][] = 0;
		v_z[n_idx][] = 0;
	}
	
	foreach(i_c_idx, ref chunk_i; chunks[chunk_offset..(chunk_stop < chunks.length ? chunk_stop : chunks.length)]) {

		i_c_idx += chunk_offset;

		Chunk x_b, y_b, z_b; // Nitya: what are 'a' and 'b' subscripts? end points of vortex-filament you're working at 
		Chunk x_a, y_a, z_a;

		Chunk x_bm1, y_bm1, z_bm1;
		Chunk x_am1, y_am1, z_am1;

		Chunk x_bp1, y_bp1, z_bp1;
		Chunk x_ap1, y_ap1, z_ap1;

		Chunk r_c, r_cm1, r_cp1; // Vortex-core size 
								 // r_c is also used in blade geometry: root_cutout

		x_am1[1..$] = chunk_i.x[0..$-1];
		y_am1[1..$] = chunk_i.y[0..$-1];
		z_am1[1..$] = chunk_i.z[0..$-1];

		r_cm1[1..$] = chunk_i.r_c[0..$-1];

		x_ap1[0..$-1] = chunk_i.x[1..$];
		y_ap1[0..$-1] = chunk_i.y[1..$];
		z_ap1[0..$-1] = chunk_i.z[1..$];

		r_cp1[0..$-1] = chunk_i.r_c[1..$];

		x_bp1[0..$-2] = chunk_i.x[2..$];
		y_bp1[0..$-2] = chunk_i.y[2..$];
		z_bp1[0..$-2] = chunk_i.z[2..$];

		if(i_c_idx == 0) {
			x_am1[0] = x_am1[1];
			y_am1[0] = y_am1[1];
			z_am1[0] = z_am1[1];
			r_cm1[0] = r_cm1[1];
		} else {
			x_am1[0] = chunks[i_c_idx - 1].x[$-1];
			y_am1[0] = chunks[i_c_idx - 1].y[$-1];
			z_am1[0] = chunks[i_c_idx - 1].z[$-1];
			r_cm1[0] = chunks[i_c_idx - 1].r_c[$-1];
		}

		if(i_c_idx == chunks.length - 1) {
			x_ap1[$-1] = x_ap1[$-2];
			y_ap1[$-1] = y_ap1[$-2];
			z_ap1[$-1] = z_ap1[$-2];

			r_cp1[$-1] = r_cp1[$-2];

			x_bp1[$-2..$] = chunk_i.x[$-1];
			y_bp1[$-2..$] = chunk_i.y[$-1];
			z_bp1[$-2..$] = chunk_i.z[$-1];
		} else {
			x_ap1[$-1] = chunks[i_c_idx + 1].x[0];
			y_ap1[$-1] = chunks[i_c_idx + 1].y[0];
			z_ap1[$-1] = chunks[i_c_idx + 1].z[0];

			r_cp1[$-1] = chunks[i_c_idx + 1].r_c[0];

			x_bp1[$-2..$] = chunks[i_c_idx + 1].x[0..2];
			y_bp1[$-2..$] = chunks[i_c_idx + 1].y[0..2];
			z_bp1[$-2..$] = chunks[i_c_idx + 1].z[0..2];
		}

		r_c[] = chunk_i.r_c[];
		x_a[] = chunk_i.x[];
		y_a[] = chunk_i.y[];
		z_a[] = chunk_i.z[];

		x_b[0..$-1] = chunk_i.x[1..$];
		y_b[0..$-1] = chunk_i.y[1..$];
		z_b[0..$-1] = chunk_i.z[1..$];

		Chunk gamma = chunk_i.gamma[];

		if(i_c_idx != chunks.length - 1) {
			x_b[$-1] = chunks[i_c_idx + 1].x[0];
			y_b[$-1] = chunks[i_c_idx + 1].y[0];
			z_b[$-1] = chunks[i_c_idx + 1].z[0];
		} else {
			gamma[$-1] = 0;
			x_b[$-1] = 0;
			y_b[$-1] = 0;
			z_b[$-1] = 0;
		}

		bool all_nan = chunk_i.x[].map!(a => a.isNaN).fold!((res, a) => res && a)(true);

		if(all_nan) {
			break;
		}

		// put some dummy data in values that
		// haven't been populated so we don't
		// NaN infect the below calcs
		foreach(n_idx; 0..Chunk.length) {
			if(x_b[n_idx].isNaN || x_a[n_idx].isNaN) {
				r_c[n_idx] = 0.001;
				r_cm1[n_idx] = 0.001;
				r_cp1[n_idx] = 0.001;

				gamma[n_idx] = 0;
				x_a[n_idx] = 100;
				y_a[n_idx] = 100;
				z_a[n_idx] = 100;

				x_am1[n_idx] = 99;
				y_am1[n_idx] = 99;
				z_am1[n_idx] = 99;

				x_b[n_idx] = 101;
				y_b[n_idx] = 101;
				z_b[n_idx] = 101;
			}

			if(x_bp1[n_idx].isNaN || x_ap1[n_idx].isNaN) {
				gamma[n_idx] = 0;
				r_cp1[n_idx] = 0.001;

				x_ap1[n_idx] = 101;
				y_ap1[n_idx] = 101;
				z_ap1[n_idx] = 101;

				x_bp1[n_idx] = 102;
				y_bp1[n_idx] = 102;
				z_bp1[n_idx] = 102;
			}
		}

		x_bm1[] = x_a[];
		y_bm1[] = y_a[];
		z_bm1[] = z_a[];

		import std.stdio : writeln;

		// Calc vortex segment mid point
		immutable Chunk x_m = 0.5*(x_a[] + x_b[]);
		immutable Chunk y_m = 0.5*(y_a[] + y_b[]);
		immutable Chunk z_m = 0.5*(z_a[] + z_b[]);

		immutable Chunk x_mm1 = 0.5*(x_am1[] + x_bm1[]);
		immutable Chunk y_mm1 = 0.5*(y_am1[] + y_bm1[]);
		immutable Chunk z_mm1 = 0.5*(z_am1[] + z_bm1[]);

		immutable Chunk x_mp1 = 0.5*(x_ap1[] + x_bp1[]);
		immutable Chunk y_mp1 = 0.5*(y_ap1[] + y_bp1[]);
		immutable Chunk z_mp1 = 0.5*(z_ap1[] + z_bp1[]);

		// Calc vortex segment length vec
		immutable Chunk dx = (x_b[] - x_a[]);
		immutable Chunk dy = (y_b[] - y_a[]);
		immutable Chunk dz = (z_b[] - z_a[]);

		immutable Chunk dx_m1 = (x_bm1[] - x_am1[]);
		immutable Chunk dy_m1 = (y_bm1[] - y_am1[]);
		immutable Chunk dz_m1 = (z_bm1[] - z_am1[]);

		immutable Chunk dx_p1 = (x_bp1[] - x_ap1[]);
		immutable Chunk dy_p1 = (y_bp1[] - y_ap1[]);
		immutable Chunk dz_p1 = (z_bp1[] - z_ap1[]);

		// Out here and not in the loop, where LDC 1.43 left the interaction record
		// without it at -O3.
		immutable Chunk r_c_ave = (1.0/3.0)*(r_cm1[] + r_c[] + r_cp1[]);

		// Perform Biot-savart calc for each passed in point.
		foreach(n_idx; 0..Chunk.length) {
			immutable Chunk x_p = x[n_idx];
			immutable Chunk y_p = y[n_idx];
			immutable Chunk z_p = z[n_idx];

			immutable Chunk r_x1 = x_p[] - x_mm1[];
			immutable Chunk r_y1 = y_p[] - y_mm1[];
			immutable Chunk r_z1 = z_p[] - z_mm1[];

			immutable Chunk r_x2 = x_p[] - x_m[];
			immutable Chunk r_y2 = y_p[] - y_m[];
			immutable Chunk r_z2 = z_p[] - z_m[];

			immutable Chunk r_x3 = x_p[] - x_mp1[];
			immutable Chunk r_y3 = y_p[] - y_mp1[];
			immutable Chunk r_z3 = z_p[] - z_mp1[];

			// Nitya: We are doing average over three vortex elements 
			//        that's why we are taking three cross-products
			//        Eq. 54 (except for the averaging part)
			// Vortex interaction angles will need to be calculated 
			// Most likely in this function 

			immutable Chunk x_cross1 = r_z1[]*dy_m1[] - r_y1[]*dz_m1[];
			immutable Chunk y_cross1 = r_x1[]*dz_m1[] - r_z1[]*dx_m1[];
			immutable Chunk z_cross1 = r_y1[]*dx_m1[] - r_x1[]*dy_m1[];

			immutable Chunk x_cross2 = r_z2[]*dy[] - r_y2[]*dz[];
			immutable Chunk y_cross2 = r_x2[]*dz[] - r_z2[]*dx[];
			immutable Chunk z_cross2 = r_y2[]*dx[] - r_x2[]*dy[];

			immutable Chunk x_cross3 = r_z3[]*dy_p1[] - r_y3[]*dz_p1[];
			immutable Chunk y_cross3 = r_x3[]*dz_p1[] - r_z3[]*dx_p1[];
			immutable Chunk z_cross3 = r_y3[]*dx_p1[] - r_x3[]*dy_p1[];

			immutable Chunk x_cross = (1.0/3.0)*(x_cross1[] + x_cross2[] + x_cross3[]);
			immutable Chunk y_cross = (1.0/3.0)*(y_cross1[] + y_cross2[] + y_cross3[]);
			immutable Chunk z_cross = (1.0/3.0)*(z_cross1[] + z_cross2[] + z_cross3[]);
			

			// Nitya: MISS DISTANCES!!!
			// 		  miss distance required is total miss distance!!!
			immutable Chunk miss_dist1 = r_x1[]*r_x1[] + r_y1[]*r_y1[] + r_z1[]*r_z1[];
			immutable Chunk miss_dist2 = r_x2[]*r_x2[] + r_y2[]*r_y2[] + r_z2[]*r_z2[];
			immutable Chunk miss_dist3 = r_x3[]*r_x3[] + r_y3[]*r_y3[] + r_z3[]*r_z3[];

			immutable Chunk miss_dist = (1.0/3.0)*(miss_dist1[] + miss_dist2[] + miss_dist3[]);
			import std.stdio : writeln;

			// Nitya: WHAT IS r_c?? 


			immutable Chunk unorm = 1.0/(miss_dist[] + r_c_ave[]*r_c_ave[]);

			immutable Chunk norm = sqrt(unorm)[]*unorm[];

			immutable Chunk circulation = norm[]*gamma[]*one_over_four_pi[];

			// Well WTF. Keeping in this random 1.0 multiplication factor
			// makes things faster over just remove the multiply.............
			// I uh, i don't even know
			immutable Chunk random_mult_by_one = 1.0;
			
			immutable Chunk tmp_v_x = random_mult_by_one[]*circulation[]*x_cross[];
			immutable Chunk tmp_v_y = random_mult_by_one[]*circulation[]*y_cross[];
			immutable Chunk tmp_v_z = random_mult_by_one[]*circulation[]*z_cross[];

			Chunk dx_p, dy_p, dz_p;

			if(n_idx == 0){
				dx_p = x_p[1] - x_p[0];
				dy_p = y_p[1] - y_p[0];
				dz_p = z_p[1] - z_p[0];
			} else{
				dx_p = x_p[n_idx] - x_p[n_idx-1];
				dy_p = y_p[n_idx] - y_p[n_idx-1];
				dz_p = z_p[n_idx] - z_p[n_idx-1];
			}

			v_x[n_idx][] += tmp_v_x[];
			v_y[n_idx][] += tmp_v_y[];
			v_z[n_idx][] += tmp_v_z[];
			double dl = 0.0;

			if(save_BWIinputs){
				// The blade's first section starts the search for the nearest one,
				// so nothing of an earlier step's is left in the record.
				immutable bool first_section = n_idx == 0 && blade_chunk_idx == 0;
				foreach(bwi_idx;0..Chunk.length){
					if(first_section || BWIinputs[i_c_idx].miss_dist[bwi_idx] > miss_dist[bwi_idx]){
						BWIinputs[i_c_idx].miss_dist[bwi_idx] = miss_dist[bwi_idx];
						BWIinputs[i_c_idx].bladeSec_idx[bwi_idx] = n_idx + chunk_size*blade_chunk_idx;
						BWIinputs[i_c_idx].gamma_w[bwi_idx] = gamma[bwi_idx];
						BWIinputs[i_c_idx].r_c_ave[bwi_idx] = r_c_ave[bwi_idx];
						BWIinputs[i_c_idx].r_vortex[bwi_idx] = Vec3(dx[bwi_idx], dy[bwi_idx], dz[bwi_idx]);
						BWIinputs[i_c_idx].pos_v[bwi_idx] = Vec3(x_a[bwi_idx], y_a[bwi_idx], z_a[bwi_idx]);
					}
				}
				// I am not sure if we need gamma or circulation!
				if(n_idx==0){
					foreach(bwi_idx;0..Chunk.length){
						dl = (dx[bwi_idx]*dx[bwi_idx] + dy[bwi_idx]*dy[bwi_idx] + dz[bwi_idx]*dz[bwi_idx]);
						dl = sqrt(dl);
						BWIinputs[i_c_idx].dl[bwi_idx] = dl;                                            
					}
				}
			}
		}		
	}

	foreach(n_idx; 0..Chunk.length) {
		ret.v_x[n_idx] = v_x[n_idx].sum;
		ret.v_y[n_idx] = v_y[n_idx].sum;
		ret.v_z[n_idx] = v_z[n_idx].sum;
	}

	return ret;
}

/++
 +	Whole chunks of a blade's own trailed filaments, counted from the blade,
 +	that its near-wake model represents instead of the free wake: the
 +	near-wake angle in time steps, rounded to whole chunks.
 +/
size_t near_wake_skip_chunks(double near_wake_angle, double angular_velocity, double dt) {
	import std.math : abs, lround, isFinite;
	immutable double step = abs(angular_velocity)*dt;
	if(!(step > 0.0) || !isFinite(near_wake_angle) || near_wake_angle <= 0.0) return 0;
	return cast(size_t)lround(near_wake_angle/(step*chunk_size));
}

/// Lengths of the segments from each point of a filament's chunk to the next point,
/// the last of them to the first of the chunk after it; zero where there is no point.
private Chunk segment_lengths(C)(auto ref C chunk, auto ref C next) {
	import std.math : isNaN, sqrt;
	Chunk length = void;
	foreach(k; 0..chunk_size) {
		immutable bool last = k == chunk_size - 1;
		immutable double dx = (last ? next.x[0] : chunk.x[k + 1]) - chunk.x[k];
		immutable double dy = (last ? next.y[0] : chunk.y[k + 1]) - chunk.y[k];
		immutable double dz = (last ? next.z[0] : chunk.z[k + 1]) - chunk.z[k];
		immutable double squared = dx*dx + dy*dy + dz*dz;
		length[k] = squared.isNaN ? 0.0 : sqrt(squared);
	}
	return length;
}

/// Records of a filament's first chunks, where no interaction is looked for.
private void skip_records(R, C)(auto ref R records, auto ref C chunks, size_t skip) {
	foreach(c_idx; 0..skip) {
		immutable Chunk length = segment_lengths(chunks[c_idx], chunks[c_idx + 1]);
		foreach(k; 0..chunk_size) {
			records[c_idx].miss_dist[k] = double.infinity;
			records[c_idx].dl[k] = length[k];
		}
	}
}

/++
 +	Record the interactions of chunk blade_chunk_idx of a blade, at (x, y, z),
 +	with every tip vortex, but for the first own_trailer_skip_chunks chunks of
 +	its own. Where the outboard sheet is several filaments, the interaction is
 +	with the whole of it, at its centre.
 +/
void track_blade_vortex_interactions(W, AS)(auto ref W wake, immutable Chunk x, immutable Chunk y, immutable Chunk z, auto ref AS ac_state, size_t rotor_idx, size_t blade_idx, size_t blade_chunk_idx, size_t own_trailer_skip_chunks)
	if(is_aircraft_state!AS)
{
	foreach(i_rotor_idx, ref i_rotor; ac_state.rotor_states) {
		foreach(i_blade_idx; 0..i_rotor.blade_states.length) {
			immutable Chunk x_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].x_old[];
			immutable Chunk y_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].y_old[];
			immutable Chunk z_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].z_old[];
			immutable size_t skip = i_rotor_idx == rotor_idx && i_blade_idx == blade_idx ? own_trailer_skip_chunks : 0;
			void track(C)(auto ref C chunks) {
				if(skip < chunks.length) {
					// The segments the near wake stands for are not searched, but
					// count in the vortex's length to an interaction.
					if(blade_chunk_idx == 0) skip_records(wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].BWI_inputs, chunks, skip);
					compute_filament_induced_velocities(chunks, x, y, z, skip, wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].BWI_inputs, x_old, y_old, z_old, blade_chunk_idx, true);
				}
			}
			auto lumped = wake.rotor_wakes[i_rotor_idx].far_trailers[i_blade_idx].filaments;
			if(lumped.length > 0 && lumped[0].members.length > 1) track(lumped[0].chunks);
			else track(wake.rotor_wakes[i_rotor_idx].tip_vortices[i_blade_idx].chunks);
		}
	}
}

/++
 +	Velocity the free wake induces at (x, y, z).
 +
 +	own_trailer_skip_chunks leaves out that many chunks, counted from the
 +	blade, of the trailed filaments (tip vortex and inboard trailers) of blade
 +	blade_idx of rotor rotor_idx, whose near wake the blade's circulation
 +	model represents.
 +/
InducedVelocities compute_wake_induced_velocities(W, AS)(auto ref W wake, immutable Chunk x, immutable Chunk y, immutable Chunk z, auto ref AS ac_state, size_t rotor_idx, size_t blade_idx, size_t blade_chunk_idx = 0, bool single_rotor = false, bool shed_only = false, bool tip_only = false, bool trackBWIevents = false, size_t own_trailer_skip_chunks = 0)
	if((isInstanceOf!(WakeT, W) || (isPointer!W && isInstanceOf!(WakeT, PointerTarget!W))) && is_aircraft_state!AS)
{
	static import std.math;

	InducedVelocities ret;
	InducedVelocities ret_shed;
	ret.v_x[] = 0;
	ret.v_y[] = 0;
	ret.v_z[] = 0;

	ret_shed.v_x[] = 0;
	ret_shed.v_y[] = 0;
	ret_shed.v_z[] = 0;

	import std.math : isNaN;
	import std.stdio : writeln;

	immutable chunk_offset = 0;
	Chunk x_old = 0.0;
	Chunk y_old = 0.0;
	Chunk z_old = 0.0;

	if(single_rotor) {
		foreach(i_blade_idx; 0..ac_state.rotor_states[rotor_idx].blade_states.length) {
			BWIinputsChunk[] dummy_chunks;
			auto ind_vel = compute_filament_induced_velocities(wake.rotor_wakes[rotor_idx].tip_vortices[i_blade_idx].chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, false);
			ret.v_x[] += ind_vel.v_x[];
			ret.v_y[] += ind_vel.v_y[];
			ret.v_z[] += ind_vel.v_z[];
			foreach(ref trailer; wake.rotor_wakes[rotor_idx].inboard_trailers[i_blade_idx].trailing_filaments) {
				auto ind_vel_in = compute_filament_induced_velocities(trailer.chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, false);
				ret.v_x[] += ind_vel_in.v_x[];
				ret.v_y[] += ind_vel_in.v_y[];
				ret.v_z[] += ind_vel_in.v_z[];
			}

		}
	} else {
		foreach(i_rotor_idx, ref i_rotor; ac_state.rotor_states) {
			foreach(i_blade_idx; 0..ac_state.rotor_states[i_rotor_idx].blade_states.length) {

				BWIinputsChunk[] dummy_chunks;

				// Grouped with the shed wake, so the tip_only/shed_only pair counts them once.
				if(!tip_only && ((i_rotor_idx != rotor_idx) || ((i_rotor_idx == rotor_idx) && (i_blade_idx != blade_idx)))) {
					auto ind_vel = bound_vortex_velocities(wake.rotor_wakes[i_rotor_idx].far_trailers[i_blade_idx], ac_state.rotor_states[i_rotor_idx].blade_states[i_blade_idx].chunks, x, y, z);
					ret_shed.v_x[] += ind_vel.v_x[];
					ret_shed.v_y[] += ind_vel.v_y[];
					ret_shed.v_z[] += ind_vel.v_z[];
				}
				//writeln("in compute_wake_ind_vel_tip_only");
				if(!tip_only) {
					auto ind_vel = shed_wake_velocities(wake.rotor_wakes[i_rotor_idx].far_trailers[i_blade_idx], wake.rotor_wakes[i_rotor_idx].shed_vortices[i_blade_idx].shed_filaments, x, y, z);
					ret_shed.v_x[] += ind_vel.v_x[];
					ret_shed.v_y[] += ind_vel.v_y[];
					ret_shed.v_z[] += ind_vel.v_z[];
				}
			}
		}
		//writeln("in compute_wake_ind_vel_shed_only");
		if(!shed_only) {
			if(trackBWIevents) track_blade_vortex_interactions(wake, x, y, z, ac_state, rotor_idx, blade_idx, blade_chunk_idx, own_trailer_skip_chunks);
			BWIinputsChunk[] dummy_chunks;
			foreach(i_rotor_idx, ref i_rotor; ac_state.rotor_states) {
				foreach(i_blade_idx; 0..i_rotor.blade_states.length) {
					x_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].x_old;
					y_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].y_old;
					z_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].z_old;

					immutable bool own_blade = (i_rotor_idx == rotor_idx) && (i_blade_idx == blade_idx);
					immutable size_t trailer_offset = own_blade ? own_trailer_skip_chunks : chunk_offset;
					immutable size_t num_filament_chunks = wake.rotor_wakes[i_rotor_idx].tip_vortices[i_blade_idx].chunks.length;
					if(trailer_offset < num_filament_chunks) {
						auto ind_vel = compute_filament_induced_velocities(wake.rotor_wakes[i_rotor_idx].tip_vortices[i_blade_idx].chunks, x, y, z, trailer_offset, dummy_chunks, x_old, y_old, z_old, blade_chunk_idx, false);
						ret.v_x[] += ind_vel.v_x[];
						ret.v_y[] += ind_vel.v_y[];
						ret.v_z[] += ind_vel.v_z[];

						// Inboard trailers; blade-vortex interactions are tracked for tip vortices only.
						BWIinputsChunk[] no_bwi;
						foreach(ref trailer; wake.rotor_wakes[i_rotor_idx].inboard_trailers[i_blade_idx].trailing_filaments) {
							auto ind_vel_in = compute_filament_induced_velocities(trailer.chunks, x, y, z, trailer_offset, no_bwi, x_old, y_old, z_old, blade_chunk_idx, false);
							ret.v_x[] += ind_vel_in.v_x[];
							ret.v_y[] += ind_vel_in.v_y[];
							ret.v_z[] += ind_vel_in.v_z[];
						}
					}
				}
			}
		}
	}
	
	ret.v_x[] += ret_shed.v_x[];
	ret.v_y[] += ret_shed.v_y[];
	ret.v_z[] += ret_shed.v_z[];
	
	return ret;
}


/++
 +	Bring a blade's far_trailers up to date with its trailed vortices: the
 +	tip vortex with the outboard sheet's other filaments of its sign lumped at
 +	their centre, and every other filament on its own. A reversed tip's
 +	filament stays apart, since lumping vortices of opposite sign loses the
 +	velocity of the pair.
 +/
void lump_trailers(RW)(ref RW rotor_wake, size_t blade_idx, double reach) {
	auto far = &rotor_wake.far_trailers[blade_idx];
	auto tip = rotor_wake.tip_vortices[blade_idx].chunks;
	auto others = rotor_wake.inboard_trailers[blade_idx].trailing_filaments;
	immutable size_t num_sheet = rotor_wake.inboard_trailers[blade_idx].num_sheet;
	assert(num_sheet <= others.length);
	immutable size_t inboard = others.length - num_sheet;
	immutable size_t same_sign = num_sheet > 0 ? others.length - 1 : others.length;

	far.reach = reach;
	far.filaments.length = 1 + inboard + (num_sheet > 0 ? 1 : 0);
	foreach(f_idx, ref lump; far.filaments) {
		lump.members.length = 0;
		lump.members.assumeSafeAppend;
		if(f_idx == 0) {
			lump.members ~= 0;
			if(num_sheet > 0) foreach(k; inboard..same_sign) lump.members ~= k + 1;
		} else {
			lump.members ~= f_idx <= inboard ? f_idx : others.length;
		}
		lump.chunks.length = tip.length;
		lump.sphere.length = tip.length;
		lump.empty.length = tip.length;

		foreach(c_idx; 0..tip.length) {
			auto chunk = &lump.chunks[c_idx];
			void copy(C)(auto ref C c) {
				chunk.x[] = c.x[];
				chunk.y[] = c.y[];
				chunk.z[] = c.z[];
				chunk.gamma[] = c.gamma[];
				chunk.r_c[] = c.r_c[];
			}
			if(f_idx == 0) copy(tip[c_idx]);
			else copy(others[lump.members[0] - 1].chunks[c_idx]);

			// Squared distance of the member farthest from the centre.
			double[chunk_size] apart = 0;
			if(lump.members.length > 1) foreach(e; 0..chunk_size) {
				if(!isFinite(chunk.x[e])) continue;
				// The |gamma|-weighted centre; the core takes in the spread
				// of the members about it.
				double weight = 0, x = 0, y = 0, z = 0, gamma = 0;
				void sum(C)(auto ref C c) {
					immutable double w = abs(c.gamma[e]);
					if(!(w > 0) || !isFinite(c.x[e])) return;
					weight += w;
					x += w*c.x[e];
					y += w*c.y[e];
					z += w*c.z[e];
					gamma += c.gamma[e];
				}
				sum(tip[c_idx]);
				foreach(m; lump.members[1..$]) sum(others[m - 1].chunks[c_idx]);
				if(!(weight > 0)) continue;
				chunk.x[e] = x/weight;
				chunk.y[e] = y/weight;
				chunk.z[e] = z/weight;
				chunk.gamma[e] = gamma;
				double core = 0;
				void spread(C)(auto ref C c) {
					immutable double w = abs(c.gamma[e]);
					if(!(w > 0) || !isFinite(c.x[e])) return;
					immutable double d = (c.x[e] - chunk.x[e])^^2 + (c.y[e] - chunk.y[e])^^2 + (c.z[e] - chunk.z[e])^^2;
					core += w/weight*(d + c.r_c[e]^^2);
					if(d > apart[e]) apart[e] = d;
				}
				spread(tip[c_idx]);
				foreach(m; lump.members[1..$]) spread(others[m - 1].chunks[c_idx]);
				chunk.r_c[e] = sqrt(core);
			}

			double[4] sphere = 0;
			size_t points = 0;
			foreach(e; 0..chunk_size) if(isFinite(chunk.x[e])) {
				sphere[0] += chunk.x[e];
				sphere[1] += chunk.y[e];
				sphere[2] += chunk.z[e];
				points++;
			}
			if(points > 0) {
				sphere[0..3] /= points;
				foreach(e; 0..chunk_size) if(isFinite(chunk.x[e])) {
					immutable double d = sqrt((chunk.x[e] - sphere[0])^^2 + (chunk.y[e] - sphere[1])^^2 + (chunk.z[e] - sphere[2])^^2) + sqrt(apart[e]);
					if(d > sphere[3]) sphere[3] = d;
				}
				// The chunk's last segment reaches the next one's first point.
				sphere[3] *= (chunk_size + 1.0)/(chunk_size - 1.0);
			} else {
				sphere[3] = -1;
			}
			lump.sphere[c_idx] = sphere;
			lump.empty[c_idx] = !chunk.gamma[].any!(g => abs(g) > 0);
		}
		lump.segments.clear();
		lump.segments.put(lump.chunks);
	}

	far.members.length = 1 + others.length;
	foreach(m, ref member; far.members) {
		member.clear();
		if(m == 0) member.put(tip);
		else member.put(others[m - 1].chunks);
	}
	far.shed.clear();
	foreach(ref filament; rotor_wake.shed_vortices[blade_idx].shed_filaments) far.shed.put(filament.chunks);
}

/++
 +	Take the segments of a blade's bound vortex from its state, or, not held,
 +	drop them. A step holds them from the blades' new positions on, and takes
 +	them again as each blade's circulation is solved; without them the blade's
 +	state is summed as it is.
 +/
void hold_bound_segments(RW, BS)(ref RW rotor_wake, size_t blade_idx, auto ref BS blade_state, bool held = true) {
	auto bound = &rotor_wake.far_trailers[blade_idx].bound;
	bound.clear();
	if(held) bound.put(blade_state.chunks);
}

/// The velocity of a blade's bound vortex.
private InducedVelocities bound_vortex_velocities(BC)(ref const FarTrailers far, auto ref BC blade_chunks, immutable Chunk x, immutable Chunk y, immutable Chunk z) {
	if(far.bound.length > 0) return far.bound.at(x, y, z);
	immutable Chunk zero = 0.0;
	BWIinputsChunk[] no_bwi;
	return compute_filament_induced_velocities(blade_chunks, x, y, z, 0, no_bwi, zero, zero, zero, 0, false);
}

/// The velocity of a blade's shed filaments.
private InducedVelocities shed_wake_velocities(SF)(ref const FarTrailers far, auto ref SF shed_filaments, immutable Chunk x, immutable Chunk y, immutable Chunk z) {
	if(far.shed.length > 0) return far.shed.at(x, y, z);
	InducedVelocities v;
	v.v_x[] = 0;
	v.v_y[] = 0;
	v.v_z[] = 0;
	immutable Chunk zero = 0.0;
	BWIinputsChunk[] no_bwi;
	foreach(ref filament; shed_filaments) {
		auto u = compute_filament_induced_velocities(filament.chunks, x, y, z, 0, no_bwi, zero, zero, zero, 0, false);
		v.v_x[] += u.v_x[];
		v.v_y[] += u.v_y[];
		v.v_z[] += u.v_z[];
	}
	return v;
}

/++
 +	Adds to v[i] the velocity of one blade's trailed vortices at the points
 +	at[i], i < samples, of which each is a chunk of spanwise stations. Chunks
 +	of the wake within its far_trailers' reach act filament by filament at
 +	each point; those past it act lumped, once, at (x, y, z).
 +
 +	skip leaves out that many chunks counted from the blade.
 +/
void add_trailed_velocities(size_t N, RW)(ref RW rotor_wake, size_t blade_idx, size_t skip, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref const Chunk[3][N] at, size_t samples, ref Chunk[3][N] v) {
	immutable Chunk zero = 0.0;
	BWIinputsChunk[] no_bwi;
	auto others = rotor_wake.inboard_trailers[blade_idx].trailing_filaments;
	auto far = &rotor_wake.far_trailers[blade_idx];

	// Chunks first to stop of filament member, at every point.
	void add_near(size_t member, size_t first, size_t stop) {
		foreach(i; 0..samples) {
			void add(C)(auto ref C chunks) {
				if(first >= chunks.length) return;
				auto u = far.members.length > 0 ? far.members[member].at(at[i][0], at[i][1], at[i][2], first, stop)
					: compute_filament_induced_velocities(chunks, at[i][0], at[i][1], at[i][2], first, no_bwi, zero, zero, zero, 0, false, stop);
				v[i][0][] += u.v_x[];
				v[i][1][] += u.v_y[];
				v[i][2][] += u.v_z[];
			}
			if(member == 0) add(rotor_wake.tip_vortices[blade_idx].chunks);
			else add(others[member - 1].chunks);
		}
	}

	if(far.filaments.length == 0) {
		// A wake update_wake has not lumped acts near everywhere.
		foreach(member; 0..1 + others.length) add_near(member, skip, size_t.max);
		return;
	}

	// The sphere around the stations.
	double[3] centre = 0;
	double extent = 0;
	foreach(e; 0..chunk_size) {
		centre[0] += x[e]/chunk_size;
		centre[1] += y[e]/chunk_size;
		centre[2] += z[e]/chunk_size;
	}
	foreach(e; 0..chunk_size) extent = fmax(extent, (x[e] - centre[0])^^2 + (y[e] - centre[1])^^2 + (z[e] - centre[2])^^2);
	extent = sqrt(extent);

	foreach(ref lump; far.filaments) {
		bool ended(size_t c) { return c >= lump.chunks.length || lump.sphere[c][3] < 0; }
		bool is_near(size_t c) {
			immutable double limit = far.reach + extent + lump.sphere[c][3];
			return (lump.sphere[c][0] - centre[0])^^2 + (lump.sphere[c][1] - centre[1])^^2 + (lump.sphere[c][2] - centre[2])^^2 < limit*limit;
		}
		// Runs of near and of far chunks.
		size_t first = skip;
		while(!ended(first)) {
			if(lump.empty[first]) {
				first++;
				continue;
			}
			immutable bool near = is_near(first);
			size_t stop = first + 1;
			while(!ended(stop) && !lump.empty[stop] && is_near(stop) == near) stop++;
			if(near) {
				foreach(member; lump.members) add_near(member, first, stop);
			} else {
				auto u = lump.segments.at(x, y, z, first, stop);
				foreach(i; 0..samples) {
					v[i][0][] += u.v_x[];
					v[i][1][] += u.v_y[];
					v[i][2][] += u.v_z[];
				}
			}
			first = stop;
		}
	}
}

/++
 +	The velocity of every rotor's trailed vortices at chordwise points at[i] of
 +	a chunk of blade blade_idx of rotor rotor_idx, whose own first
 +	own_trailer_skip_chunks are left out (see add_trailed_velocities).
 +/
void compute_trailed_velocities(size_t N, W, AS)(auto ref W wake, auto ref AS ac_state, size_t rotor_idx, size_t blade_idx, size_t own_trailer_skip_chunks, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref const Chunk[3][N] at, size_t samples, ref Chunk[3][N] v)
	if(is_aircraft_state!AS)
{
	foreach(i; 0..samples) foreach(k; 0..3) v[i][k][] = 0;
	foreach(r_idx; 0..ac_state.rotor_states.length) {
		foreach(b_idx; 0..ac_state.rotor_states[r_idx].blade_states.length) {
			immutable size_t skip = r_idx == rotor_idx && b_idx == blade_idx ? own_trailer_skip_chunks : 0;
			static if(is(typeof(wake.rotor_wakes[r_idx]) : U*, U)) {
				add_trailed_velocities(*wake.rotor_wakes[r_idx], b_idx, skip, x, y, z, at, samples, v);
			} else {
				add_trailed_velocities(wake.rotor_wakes[r_idx], b_idx, skip, x, y, z, at, samples, v);
			}
		}
	}
}

InducedVelocities compute_wake_induced_velocities_on_wing(W, AS)(auto ref W wake, auto ref AS ac_state, immutable Chunk x, immutable Chunk y, immutable Chunk z)
	if((isInstanceOf!(WakeT, W) || (isPointer!W && isInstanceOf!(WakeT, PointerTarget!W))) && is_aircraft_state!AS)
{
	static import std.math;

	InducedVelocities ret;
	
	ret.v_x[] = 0;
	ret.v_y[] = 0;
	ret.v_z[] = 0;

	immutable chunk_offset = 0;
	Chunk x_old = 0.0;
	Chunk y_old = 0.0;
	Chunk z_old = 0.0;


	foreach(rotor_idx, ref i_rotor; ac_state.rotor_states) {
		foreach(blade_idx; 0..ac_state.rotor_states[rotor_idx].blade_states.length){
			//writeln("in compute_wake_ind_vel_wing_1");
			BWIinputsChunk[] dummy_chunks;
			auto ind_vel = bound_vortex_velocities(wake.rotor_wakes[rotor_idx].far_trailers[blade_idx], ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks, x, y, z);
			ret.v_x[] += ind_vel.v_x[];
			ret.v_y[] += ind_vel.v_y[];
			ret.v_z[] += ind_vel.v_z[];

			// Its trailed vortices, lumped where they are far.
			if(wake.rotor_wakes[rotor_idx].far_trailers[blade_idx].reach < double.infinity) {
				Chunk[3][1] at = [[x, y, z]], v;
				foreach(k; 0..3) v[0][k][] = 0;
				static if(is(typeof(wake.rotor_wakes[rotor_idx]) : U*, U)) {
					add_trailed_velocities(*wake.rotor_wakes[rotor_idx], blade_idx, 0, x, y, z, at, 1, v);
				} else {
					add_trailed_velocities(wake.rotor_wakes[rotor_idx], blade_idx, 0, x, y, z, at, 1, v);
				}
				ret.v_x[] += v[0][0][];
				ret.v_y[] += v[0][1][];
				ret.v_z[] += v[0][2][];
			} else {
			auto ind_vel_tip = compute_filament_induced_velocities(wake.rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, 0, false);
			ret.v_x[] += ind_vel_tip.v_x[];
			ret.v_y[] += ind_vel_tip.v_y[];
			ret.v_z[] += ind_vel_tip.v_z[];
			foreach(ref trailer; wake.rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments) {
				auto ind_vel_in = compute_filament_induced_velocities(trailer.chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, 0, false);
				ret.v_x[] += ind_vel_in.v_x[];
				ret.v_y[] += ind_vel_in.v_y[];
				ret.v_z[] += ind_vel_in.v_z[];
			}
			}

			//writeln("in compute_wake_ind_vel_wing_3");
			auto ind_vel_shed = shed_wake_velocities(wake.rotor_wakes[rotor_idx].far_trailers[blade_idx], wake.rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments, x, y, z);
			ret.v_x[] += ind_vel_shed.v_x[];
			ret.v_y[] += ind_vel_shed.v_y[];
			ret.v_z[] += ind_vel_shed.v_z[];
		}
	}

	return ret;	
}

/// Release radius (non-dimensional) and circulation of one trailed vortex.
struct TrailerRelease {
	double r;
	double gamma;
}

/++
 +	Lumps the trailed circulation of the inboard vortex sheet, between the
 +	blade root (where the circulation is zero) and the circulation peak, into
 +	num_trailers vortices: equal radial bins, each trailer carrying the
 +	circulation drop across its bin, Gamma(inner edge) - Gamma(outer edge),
 +	and released at the |dGamma|-weighted centroid of the bin. The trailers
 +	sum to -Gamma(peak), so with the tip vortex, which carries Gamma(peak), the
 +	trailed circulation of the blade sums to zero. Root first.
 +
 +	Params:
 +		r = Radii of the blade elements, increasing.
 +		gamma = Bound circulation of the blade elements.
 +		peak = Element of the circulation peak, which the tip vortex carries.
 +		r_root = Radius of the blade root, where the circulation is zero.
 +		num_trailers = Number of inboard trailers.
 +/
TrailerRelease[] inboard_trailer_releases(const double[] r, const double[] gamma, size_t peak, double r_root, size_t num_trailers) {
	import std.math : abs;
	assert(r.length == gamma.length && peak < r.length && num_trailers > 0);

	// Piecewise-linear circulation from the root to the peak.
	auto pr = new double[peak + 2];
	auto pg = new double[peak + 2];
	pr[0] = r_root;
	pg[0] = 0;
	foreach(e; 0..peak + 1) {
		pr[e + 1] = r[e];
		pg[e + 1] = gamma[e];
	}
	double gamma_at(double rq) {
		if(rq <= pr[0]) return pg[0];
		foreach(k; 1..pr.length) {
			if(rq <= pr[k]) {
				immutable double w = pr[k] > pr[k - 1] ? (rq - pr[k - 1])/(pr[k] - pr[k - 1]) : 1.0;
				return pg[k - 1] + w*(pg[k] - pg[k - 1]);
			}
		}
		return pg[$ - 1];
	}

	auto releases = new TrailerRelease[num_trailers];
	immutable double r_peak = pr[$ - 1];
	immutable double width = (r_peak - r_root)/num_trailers;
	foreach(t; 0..num_trailers) {
		immutable double lo = r_root + t*width;
		immutable double hi = t == num_trailers - 1 ? r_peak : r_root + (t + 1)*width;
		releases[t].gamma = gamma_at(lo) - gamma_at(hi);

		// |dGamma|-weighted centroid of the piecewise-linear segments in the bin.
		double weight = 0, moment = 0;
		foreach(k; 1..pr.length) {
			immutable double a = pr[k - 1] > lo ? pr[k - 1] : lo;
			immutable double b = pr[k] < hi ? pr[k] : hi;
			if(b <= a) continue;
			immutable double dg = abs(gamma_at(b) - gamma_at(a));
			weight += dg;
			moment += dg*0.5*(a + b);
		}
		releases[t].r = weight > 0 ? moment/weight : 0.5*(lo + hi);
	}
	return releases;
}

unittest {
	import std.math : isClose, abs;
	// An elliptic-like circulation peaking at 0.8R.
	double[] r, g;
	foreach(i; 0..24) {
		r ~= 0.25 + 0.75*(i + 0.5)/24;
		g ~= r[$ - 1] < 0.8 ? 10.0*(r[$ - 1] - 0.22) : 10.0*(0.8 - 0.22)*(1.0 - (r[$ - 1] - 0.8)/0.2);
	}
	size_t peak = 0;
	foreach(i; 0..g.length) if(abs(g[i]) > abs(g[peak])) peak = i;
	foreach(n; [1, 2, 3, 7]) {
		auto releases = inboard_trailer_releases(r, g, peak, 0.22, n);
		double total = 0;
		foreach(ref rel; releases) {
			total += rel.gamma;
			assert(rel.r >= 0.22 && rel.r <= r[peak]);
		}
		// The inboard trailers return the tip vortex's circulation exactly.
		assert(isClose(total, -g[peak], 1.0e-12));
	}
	// A linear rise sheds uniformly: one trailer sits mid-way to the peak.
	auto one = inboard_trailer_releases(r, g, peak, 0.22, 1);
	assert(isClose(one[0].r, 0.5*(0.22 + r[peak]), 1.0e-9));
}

/++
 +	|dGamma|-weighted centroid of the circulation drop from element peak to
 +	the tip, where the circulation is zero: the release radius of a tip
 +	vortex carrying the peak circulation that keeps the first moment of the
 +	outboard loading. The tip (1) when there is no drop.
 +/
double outboard_release_radius(const double[] r, const double[] gamma, size_t peak) {
	import std.math : abs;
	assert(r.length == gamma.length && peak < r.length);
	immutable size_t ne = r.length;
	double weight = 0, moment = 0;
	foreach(e; peak..ne) {
		immutable double r1 = e + 1 < ne ? r[e + 1] : 1.0;
		immutable double g1 = e + 1 < ne ? gamma[e + 1] : 0.0;
		immutable double dg = abs(g1 - gamma[e]);
		weight += dg;
		moment += dg*0.5*(r[e] + r1);
	}
	return weight > 0 ? moment/weight : 1.0;
}

unittest {
	import std.math : isClose;
	// Circulation falling linearly from a peak at element 15 to zero at the
	// tip: the drop is uniform, so the centroid is mid-way to the tip.
	enum size_t ne = 4*chunk_size;
	auto r = new double[ne];
	auto g = new double[ne];
	foreach(e; 0..ne) {
		r[e] = 0.2 + 0.8*e/cast(double)ne;
		g[e] = e <= 15 ? 1.0 : 1.0 - (r[e] - r[15])/(1.0 - r[15]);
	}
	assert(isClose(outboard_release_radius(r, g, 15), 0.5*(r[15] + 1.0), 1.0e-9));
	// No circulation: release at the tip.
	g[] = 0;
	assert(outboard_release_radius(r, g, 15) == 1.0);
}

/// The bound-circulation peak, which the tip vortex carries.
struct CirculationPeak {
	/// Element of the peak, counted from the root over the whole blade.
	size_t index;
	/// Signed circulation at the peak; zero for an unloaded blade.
	double gamma = 0;
	/// True when no element carries circulation. index is then the tip element.
	bool unloaded = true;
}

/++
 +	The element of largest |circulation| over the whole span, at element
 +	resolution; the most inboard one on a tie. The span is not restricted:
 +	an earlier search started at chunk num_chunks/3 and stopped before the
 +	last chunk, which depended on the grid, missed tip-loaded peaks and, with
 +	8 elements, searched nothing at all.
 +/
CirculationPeak find_circulation_peak(const double[] gamma) {
	import std.math : abs;
	assert(gamma.length > 0);
	CirculationPeak peak;
	peak.index = gamma.length - 1;
	double largest = 0;
	foreach(e, g; gamma) {
		if(abs(g) > largest) {
			largest = abs(g);
			peak.index = e;
			peak.unloaded = false;
		}
	}
	peak.gamma = peak.unloaded ? 0.0 : gamma[peak.index];
	return peak;
}

/// Whether the circulation outboard of the peak changes sign, by more than 2%
/// of the peak: the blade then trails a pair of opposite vortices, the
/// peak's inboard and a weaker reversed one at the tip.
bool tip_reversed(const double[] gamma, CirculationPeak peak) {
	foreach(g; gamma[peak.index..$]) {
		if(g*peak.gamma < -0.02*peak.gamma*peak.gamma) return true;
	}
	return false;
}

unittest {
	// Loaded one way out to the tip, of either sign; reversed at the tip; and
	// reversed by less than the threshold.
	foreach(sign; [1.0, -1.0]) {
		double[] one = [0.5*sign, 1.0*sign, 0.6*sign, 0.1*sign];
		assert(!tip_reversed(one, find_circulation_peak(one)));
		one[3] = -0.1*sign;
		assert(tip_reversed(one, find_circulation_peak(one)));
		one[3] = -0.01*sign;
		assert(!tip_reversed(one, find_circulation_peak(one)));
	}
	double[] none = [0.0, 0.0];
	assert(!tip_reversed(none, find_circulation_peak(none)));
}

/// Element outboard of the peak with the most circulation the other way.
size_t reversed_extreme(const double[] gamma, CirculationPeak peak) {
	size_t extreme = peak.index;
	foreach(e; peak.index..gamma.length) {
		if(gamma[e]*peak.gamma < gamma[extreme]*peak.gamma) extreme = e;
	}
	return extreme;
}

/// |dGamma|-weighted centroid of the circulation change from element first to last.
double drop_centroid(const double[] r, const double[] gamma, size_t first, size_t last) {
	import std.math : abs;
	double weight = 0, moment = 0;
	foreach(e; first..last) {
		immutable double dg = abs(gamma[e + 1] - gamma[e]);
		weight += dg;
		moment += dg*0.5*(r[e] + r[e + 1]);
	}
	return weight > 0 ? moment/weight : r[last];
}

unittest {
	import std.math : abs, isClose;
	// A tip loaded the other way: up to a peak of 1 at 0.6, down to -0.4 at
	// 0.9, and back to zero at the tip, of either sign.
	enum size_t ne = 200;
	auto r = new double[ne];
	auto g = new double[ne];
	foreach(sign; [1.0, -1.0]) {
		foreach(e; 0..ne) {
			r[e] = 0.2 + 0.8*(e + 0.5)/ne;
			g[e] = sign*(r[e] < 0.6 ? (r[e] - 0.2)/0.4 : r[e] < 0.9 ? 1.0 - 1.4*(r[e] - 0.6)/0.3 : -0.4*(1.0 - r[e])/0.1);
		}
		auto pair = trailed_wake_release(r, g, 0.2, 1, true);
		assert(isClose(pair.tip_gamma, 1.4*sign, 0.02) && isClose(pair.tip_r, 0.75, 0.005));
		assert(isClose(pair.reversed.gamma, -0.4*sign, 0.03) && isClose(pair.reversed.r, 0.95, 0.005));
		// The vortices still return the whole circulation, and the pair has
		// the outboard loading's first moment.
		assert(abs(pair.tip_gamma + pair.reversed.gamma + pair.inboard[0].gamma) < 1.0e-12);
		double moment = 0;
		foreach(e; pair.peak.index..ne) {
			immutable double r1 = e + 1 < ne ? r[e + 1] : 1.0, g1 = e + 1 < ne ? g[e + 1] : 0.0;
			moment += (g[e] - g1)*0.5*(r[e] + r1);
		}
		assert(abs(pair.tip_gamma*pair.tip_r + pair.reversed.gamma*pair.reversed.r - moment) < 1.0e-12);
		// Without the setting, one vortex of the peak's circulation.
		auto single = trailed_wake_release(r, g, 0.2, 1);
		assert(single.tip_gamma == single.peak.gamma && single.reversed.gamma == 0);
		// With it, but the tip loaded like the peak: the same single vortex.
		foreach(ref v; g) if(v*sign < 0) v = 0;
		auto one = trailed_wake_release(r, g, 0.2, 1, true), same = trailed_wake_release(r, g, 0.2, 1);
		assert(one.tip_gamma == same.tip_gamma && one.tip_r == same.tip_r && one.reversed.gamma == 0);
	}
}

/// Where a blade's trailed vortices leave it and what they carry.
struct TrailedWakeRelease {
	/// The circulation peak.
	CirculationPeak peak;
	/// What the tip vortex carries: peak.gamma, or with the reversed tip
	/// vortex the whole drop from the peak to the reversed extreme.
	double tip_gamma = 0;
	/// Release radius of the tip vortex, over the rotor radius.
	double tip_r = 1.0;
	/// Inboard trailers, root first. They sum to -peak.gamma.
	TrailerRelease[] inboard;
	/// The reversed tip vortex, with the reversed extreme's circulation: zero
	/// where the tip is not reversed. tip_gamma + reversed.gamma = peak.gamma.
	TrailerRelease reversed = TrailerRelease(1.0, 0.0);
}

/++
 +	The trailed-wake release of a blade with element radii r (increasing)
 +	and bound circulation gamma: the tip vortex carries the signed peak
 +	circulation, and num_inboard trailers return it between the root r_root
 +	and the same peak element. The tip vortex leaves from the centroid of
 +	the outboard circulation drop.
 +
 +	With reversed_tip_vortex, a tip loaded the other way from the peak
 +	(tip_reversed) trails a pair instead: the sheet between the peak and the
 +	reversed extreme rolls up into the tip vortex, and that from the extreme
 +	to the tip into a second one of the opposite sign, each leaving from the
 +	centroid of its own part.
 +/
TrailedWakeRelease trailed_wake_release(const double[] r, const double[] gamma, double r_root, size_t num_inboard, bool reversed_tip_vortex = false) {
	assert(r.length == gamma.length && r.length > 0);
	TrailedWakeRelease release;
	release.peak = find_circulation_peak(gamma);
	release.tip_gamma = release.peak.gamma;
	release.tip_r = outboard_release_radius(r, gamma, release.peak.index);
	if(reversed_tip_vortex) {
		// Where there is none it has no circulation, and starts at the tip.
		release.reversed = TrailerRelease(outboard_release_radius(r, gamma, r.length - 1), 0.0);
		if(tip_reversed(gamma, release.peak)) {
			immutable size_t extreme = reversed_extreme(gamma, release.peak);
			release.reversed = TrailerRelease(outboard_release_radius(r, gamma, extreme), gamma[extreme]);
			release.tip_gamma = release.peak.gamma - gamma[extreme];
			release.tip_r = drop_centroid(r, gamma, release.peak.index, extreme);
		}
	}
	if(num_inboard > 0) {
		release.inboard = inboard_trailer_releases(r, gamma, release.peak.index, r_root, num_inboard);
	}
	return release;
}

unittest {
	// The release path on the grids in use, with the peak in the last chunk,
	// on a chunk boundary, of either sign, and with no loading.
	import std.math : abs, isClose, sin, PI;
	immutable double r_root = 0.22;
	foreach(ne; [8UL, 16, 24, 48, 96]) {
		auto r = new double[ne];
		foreach(e; 0..ne) r[e] = r_root + (1.0 - r_root)*(e + 0.5)/ne;
		size_t[] peaks = [ne - 1, ne - 2];
		if(ne > chunk_size) peaks ~= [ne - chunk_size, ne - chunk_size - 1];
		foreach(pk; peaks) {
			foreach(sign; [1.0, -1.0]) {
				// Triangular loading, peaking at element pk.
				auto g = new double[ne];
				foreach(e; 0..ne) {
					g[e] = sign*(e <= pk ? (r[e] - r_root)/(r[pk] - r_root) : 1.0 - 0.5*(r[e] - r[pk])/(1.0 - r[pk]));
				}
				foreach(n_in; [0UL, 1, 2, 4]) {
					auto rel = trailed_wake_release(r, g, r_root, n_in);
					assert(rel.peak.index == pk && !rel.peak.unloaded);
					assert(rel.peak.gamma == g[pk], "signed peak");
					assert(rel.tip_r >= r[pk] && rel.tip_r <= 1.0);
					double total = rel.peak.gamma;
					foreach(t; rel.inboard) {
						assert(t.r >= r_root && t.r <= r[pk]);
						total += t.gamma;
					}
					if(n_in > 0) assert(abs(total) < 1.0e-12, "zero net trailed circulation");
				}
			}
		}
		// No loading: no circulation anywhere, the tip vortex at the tip.
		auto zero = new double[ne];
		zero[] = 0;
		auto rel0 = trailed_wake_release(r, zero, r_root, 2);
		assert(rel0.peak.unloaded && rel0.peak.gamma == 0 && rel0.tip_r == 1.0);
		foreach(t; rel0.inboard) assert(t.gamma == 0 && t.r >= r_root && t.r <= 1.0);
	}

	// Grid refinement on a smooth loading: the release radii and strengths
	// converge to the continuous values (peak at 0.8, centroids by quadrature).
	double[] tip_r, tip_g, in_r;
	foreach(ne; [24UL, 48, 96, 192]) {
		auto r = new double[ne];
		auto g = new double[ne];
		foreach(e; 0..ne) {
			r[e] = r_root + (1.0 - r_root)*(e + 0.5)/ne;
			immutable double x = (r[e] - r_root)/(1.0 - r_root);
			g[e] = sin(PI*x)*(1.0 + 1.5*x);
		}
		auto rel = trailed_wake_release(r, g, r_root, 1);
		tip_r ~= rel.tip_r;
		tip_g ~= rel.peak.gamma;
		in_r ~= rel.inboard[0].r;
	}
	// The two finest grids agree closely, and better than the two coarsest.
	assert(abs(tip_r[$ - 1] - tip_r[$ - 2]) < 2.0e-3 && abs(in_r[$ - 1] - in_r[$ - 2]) < 2.0e-3);
	assert(abs(tip_g[$ - 1] - tip_g[$ - 2]) < 1.0e-3*abs(tip_g[$ - 1]));
	assert(abs(tip_r[$ - 1] - tip_r[$ - 2]) <= abs(tip_r[1] - tip_r[0]));
}

/++
 +	Global position of the blade state at radius r_query, linear between
 +	elements. Outboard of the last element the position is extrapolated
 +	along the last two, so a release near the tip stays at its radius on
 +	grids whose last element lies further inboard; on a straight blade this is the blade-frame point. Inboard of
 +	the first element the first element's position is returned.
 +/
double[3] blade_state_position_at(BS)(auto ref BS blade_state, const double[] r_elements, double r_query) {
	size_t hi = 0;
	while(hi < r_elements.length && r_elements[hi] < r_query) hi++;
	double[3] point(size_t e) {
		return [blade_state.chunks[e/chunk_size].x[e%chunk_size], blade_state.chunks[e/chunk_size].y[e%chunk_size], blade_state.chunks[e/chunk_size].z[e%chunk_size]];
	}
	if(hi == 0) return point(0);
	if(hi == r_elements.length) {
		if(r_elements.length < 2) return point(r_elements.length - 1);
		hi = r_elements.length - 1;
	}
	immutable double w = (r_query - r_elements[hi - 1])/(r_elements[hi] - r_elements[hi - 1]);
	immutable a = point(hi - 1), b = point(hi);
	return [a[0] + w*(b[0] - a[0]), a[1] + w*(b[1] - a[1]), a[2] + w*(b[2] - a[2])];
}

/++
 +	Give every stored wake of the history num_trailers inboard trailers for
 +	the blade, keeping the tip vortex's length. Does nothing when they
 +	already have that many. The last num_sheet of them carry the outboard
 +	sheet with the tip vortex.
 +/
void size_inboard_trailers(WH)(auto ref WH wake_history, size_t rotor_idx, size_t blade_idx, size_t num_trailers, size_t num_sheet = 0) {
	foreach(ref wake; wake_history.history) wake.rotor_wakes[rotor_idx].inboard_trailers[blade_idx].num_sheet = num_sheet;
	if(wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments.length == num_trailers) return;
	foreach(ref wake; wake_history.history) {
		immutable size_t points = wake.rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks.length*chunk_size;
		wake.rotor_wakes[rotor_idx].inboard_trailers[blade_idx] = TipVortexT!(TemplateArgsOf!(typeof(wake))[0])(num_trailers, points);
		wake.rotor_wakes[rotor_idx].inboard_trailers[blade_idx].num_sheet = num_sheet;
	}
}

immutable double alpha_l = 1.25643;

import core.thread;
import core.sync.barrier;

void update_wake(ArrayContainer AC = ArrayContainer.None)(ref AircraftT!AC ac, ref AircraftStateT!AC ac_state, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t time_step, double dt) {

	static import std.math;
	import std.stdio : writeln;
	import std.traits : ForeachType;
	
	wake_history.push_back_wake;

	// Every velocity source acts on the wake through this field. Where a
	// rotor's filaments convect the wake (the hybrid wake), they are those of
	// the previous step.
	auto field = velocity_field(ac_state, wake_history.history[1], wake_history.hybrid);

	foreach(rotor_idx, ref rotor; ac_state.rotor_states) {

		immutable double r_c = ac.rotors[rotor_idx].blades[0].r_c;

		
		foreach(blade_idx, ref blade; rotor.blade_states) {

			// Initial tip-vortex core radius, non-dimensional; a blade input
			// overrides the rotor's value for its blade.
			immutable double r_0_nd = ac_input_state.rotor_inputs[rotor_idx].effective_r_0(blade_idx);
			immutable double release_r0 = r_0_nd*ac.rotors[rotor_idx].radius;
			
			// tip vortex is accessed here
			static if(AC == ArrayContainer.none) {
				auto current_tip_filament = &wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx];
				auto blade_geo = &ac.rotors[rotor_idx].blades[blade_idx];
				auto blade_state = &ac_state.rotor_states[rotor_idx].blade_states[blade_idx];
				auto current_shed_filament = &wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments[0];
			} else {
				auto current_tip_filament = wake_history.history[0].rotor_wakes[rotor_idx].tip_vortices[blade_idx];
				auto blade_geo = ac.rotors[rotor_idx].blades[blade_idx];
				auto blade_state = ac_state.rotor_states[rotor_idx].blade_states[blade_idx];
				auto current_shed_filament = wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments[0];
			}

			immutable omega = std.math.abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity);

			// shed vortex is accessed here
			if (time_step % wake_history.history[0].rotor_wakes[rotor_idx].shed_update_rate == 0) {

				foreach(c_idx, ref chunk; current_shed_filament.chunks) {

					chunk.x[] = blade_state.chunks[c_idx].x[];
					chunk.y[] = blade_state.chunks[c_idx].y[];
					chunk.z[] = blade_state.chunks[c_idx].z[];

					chunk.gamma[] = wake_history.history[0].rotor_wakes[rotor_idx].last_gammas[blade_idx][c_idx][] - blade_state.chunks[c_idx].gamma[];
					//writeln("wake_last_gamma = ", wake_history.history[0].rotor_wakes[rotor_idx].last_gammas[blade_idx][c_idx][]);
					//writeln("current blade gamma = ", blade_state.chunks[c_idx].gamma[]);
					//writeln("chunk gamma = ", chunk.gamma);
					// Nitya: Gamma_w - circulation strength of the filament 
					// wake_history is passed as a reference, therefore should get modified   
					
					chunk.l_0[] = 0;
					chunk.r_0[] = blade_geo.near_wake.shed_core*blade_geo.average_chord;
					chunk.r_c[] = blade_geo.near_wake.shed_core*blade_geo.average_chord;
					chunk.x_e[] = 0;
					chunk.phi[] = 0;

					chunk.dx[0..$-1] = chunk.x[1..$] - chunk.x[0..$-1];
					chunk.dy[0..$-1] = chunk.y[1..$] - chunk.y[0..$-1];
					chunk.dz[0..$-1] = chunk.z[1..$] - chunk.z[0..$-1];

					chunk.dx[$ - 1] = 0;
					chunk.dy[$ - 1] = 0;
					chunk.dz[$ - 1] = 0;

					if(c_idx > 0) {
						current_shed_filament.chunks[c_idx - 1].dx[$-1] = chunk.x[0] - current_shed_filament.chunks[c_idx - 1].x[$-1];
						current_shed_filament.chunks[c_idx - 1].dy[$-1] = chunk.y[0] - current_shed_filament.chunks[c_idx - 1].y[$-1];
						current_shed_filament.chunks[c_idx - 1].dz[$-1] = chunk.z[0] - current_shed_filament.chunks[c_idx - 1].z[$-1];
					}

					wake_history.history[0].rotor_wakes[rotor_idx].last_gammas[blade_idx][c_idx][] = blade_state.chunks[c_idx].gamma[];
				}

			}

			// Convect the shed filaments. On a release step each moves one place
			// down the history, from where the previous step left it, and the
			// oldest is dropped; otherwise they move in place.
			immutable bool released = time_step % wake_history.history[0].rotor_wakes[rotor_idx].shed_update_rate == 0;
			auto shed_filaments = wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments[released ? 1 : 0..$];
			foreach(shed_idx, ref shed_filament; shed_filaments) {

				auto source_filament = released
					? wake_history.history[1].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments.ptr_at_idx(shed_idx)
					: wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments.ptr_at_idx(shed_idx);

				foreach(c_idx, ref chunk; source_filament.chunks) {

					VelocityQuery query = { receiver: Receiver.shed, rotor_idx: rotor_idx, blade_idx: blade_idx };
					immutable velocity = field.velocity_at(query, chunk.x, chunk.y, chunk.z);
					immutable Chunk v_x = velocity[0][];
					immutable Chunk v_y = velocity[1][];
					immutable Chunk v_z = velocity[2][];

					if(released) {
						shed_filament.chunks[c_idx].gamma[] = chunk.gamma[];
						shed_filament.chunks[c_idx].l_0[] = chunk.l_0[];
						shed_filament.chunks[c_idx].phi[] = chunk.phi[];
						shed_filament.chunks[c_idx].r_0[] = chunk.r_0[];
						shed_filament.chunks[c_idx].r_c[] = chunk.r_c[];
					}
					shed_filament.chunks[c_idx].x[] = chunk.x[] + dt*v_x[];
					shed_filament.chunks[c_idx].y[] = chunk.y[] + dt*v_y[];
					shed_filament.chunks[c_idx].z[] = chunk.z[] + dt*v_z[];
					shed_filament.chunks[c_idx].v_z[] = v_z[];

					shed_filament.chunks[c_idx].dx[0..$-1] = shed_filament.chunks[c_idx].x[1..$] - shed_filament.chunks[c_idx].x[0..$-1];
					shed_filament.chunks[c_idx].dy[0..$-1] = shed_filament.chunks[c_idx].y[1..$] - shed_filament.chunks[c_idx].y[0..$-1];
					shed_filament.chunks[c_idx].dz[0..$-1] = shed_filament.chunks[c_idx].z[1..$] - shed_filament.chunks[c_idx].z[0..$-1];

					if(c_idx > 0) {
						shed_filament.chunks[c_idx - 1].dx[$-1] = shed_filament.chunks[c_idx].x[0] - shed_filament.chunks[c_idx - 1].x[$-1];
						shed_filament.chunks[c_idx - 1].dy[$-1] = shed_filament.chunks[c_idx].y[0] - shed_filament.chunks[c_idx - 1].y[$-1];
						shed_filament.chunks[c_idx - 1].dz[$-1] = shed_filament.chunks[c_idx].z[0] - shed_filament.chunks[c_idx - 1].z[$-1];
					}
				}

				if(released) {
					shed_filament.chunks[$-1].r_c[$-1] = blade_geo.near_wake.shed_core*blade_geo.average_chord;
					shed_filament.chunks[$-1].phi[$-1] = 0;
				}
			}


			// The trailed wake is empty when the wake history length is zero.
			if(current_tip_filament.chunks.length == 0) {
				continue;
			}

			// Element radii and bound circulation of the blade, root to tip.
			immutable size_t num_chunks = blade_state.chunks.length;
			immutable size_t num_elements = num_chunks*chunk_size;
			auto r_elements = new double[num_elements];
			auto gamma_elements = new double[num_elements];
			foreach(e; 0..num_elements) {
				r_elements[e] = blade_geo.chunks[e/chunk_size].r[e%chunk_size];
				gamma_elements[e] = blade_state.chunks[e/chunk_size].gamma[e%chunk_size];
			}
			immutable size_t num_inboard = blade_geo.near_wake.trailers() > 1 ? blade_geo.near_wake.trailers() - 1 : 0;
			immutable bool reversed_vortex = blade_geo.near_wake.reversed_tip_vortex;
			auto release = trailed_wake_release(r_elements, gamma_elements, r_c, num_inboard, reversed_vortex);
			// The filaments besides the tip vortex: the inboard trailers and,
			// last, the reversed tip vortex, which is stored with them.
			immutable size_t num_groups = blade_geo.near_wake.sheet;
			immutable bool has_sheet = num_groups > 1;
			// The outboard sheet is the tip vortex, its outermost group, and
			// num_sheet more: the other groups and the reversed tip's.
			immutable size_t num_sheet = has_sheet ? num_groups : 0;
			immutable size_t num_other = num_inboard + (has_sheet ? num_sheet : reversed_vortex ? 1 : 0);

			// Roll up the sheet released now.
			immutable double radius = ac.rotors[rotor_idx].radius;
			auto sheet = &wake_history.sheets[rotor_idx][blade_idx];
			if(has_sheet) {
				// A stopped rotor's sheet has no revolution to be resolved by.
				immutable double turn = abs(omega*dt);
				immutable double steps_per_rev = turn > 2.0*PI/3600.0 ? 2.0*PI/turn : 3600.0;
				auto newest = &sheet.push(current_tip_filament.chunks.length*chunk_size, steps_per_rev, num_groups + 1, release.tip_r);
				if(!release.peak.unloaded) {
					// In time steps, and with the sign that is positive for lift.
					immutable double unit = dt/(radius*radius)*(ac_input_state.rotor_inputs[rotor_idx].angular_velocity < 0 ? -1.0 : 1.0);
					auto gamma_steps = gamma_elements.dup;
					gamma_steps[] *= unit;
					immutable size_t extreme = tip_reversed(gamma_elements, release.peak) ? reversed_extreme(gamma_elements, release.peak) : num_elements;
					newest.roll = roll_up(sheet.grid, r_elements, gamma_steps, release.peak.index, extreme, r_0_nd, num_groups);
					newest.roll.gamma[] /= unit;
				}
				// The plane it rolls up in: outboard along the blade, and up
				// along the shaft.
				auto shaft = ac.rotors[rotor_idx].frame.parent;
				immutable double[3] tip = blade_state_position_at(blade_state, r_elements, 1.0);
				immutable tip_shaft = shaft.inverse_global_matrix*Vec4(tip[0], tip[1], tip[2], 1);
				immutable double tip_distance = sqrt(tip_shaft[0]*tip_shaft[0] + tip_shaft[1]*tip_shaft[1]);
				immutable outboard = shaft.global_matrix*Vec4(tip_shaft[0]/tip_distance, tip_shaft[1]/tip_distance, 0, 0);
				immutable up = shaft.global_matrix*Vec4(0, 0, 1, 0);
				foreach(k; 0..3) {
					newest.outboard[k] = outboard[k];
					newest.up[k] = up[k];
				}
				release.tip_gamma = newest.roll.gamma[0];
				release.tip_r = newest.roll.r_release[0];
			}
			// The group of the sheet a trailed filament carries (filament 0 is
			// the tip vortex), or -1.
			ptrdiff_t group_of(size_t trailer) {
				if(!has_sheet) return -1;
				if(trailer == 0) return 0;
				return trailer > num_inboard ? cast(ptrdiff_t)(trailer - num_inboard) : -1;
			}

			// Trail the tip vortex from the (possibly deformed) blade,
			// interpolating the blade state's positions. With an outboard
			// sheet its outermost filament replaces this below. A single tip
			// vortex leaves from the
			// |dGamma|-weighted centroid of the outboard circulation drop, from
			// the peak to the tip, the rule the inboard trailers follow: its
			// first moment, and so the far-wake impulse, then matches the
			// outboard loading; releasing the peak circulation at the tip
			// overstates it.
			immutable double[3] tip_pos = blade_state_position_at(blade_state, r_elements, release.tip_r);
			current_tip_filament.chunks[0].x[0] = tip_pos[0];
			current_tip_filament.chunks[0].y[0] = tip_pos[1];
			current_tip_filament.chunks[0].z[0] = tip_pos[2];
			current_tip_filament.chunks[0].gamma[0] = release.tip_gamma;
			current_tip_filament.chunks[0].l_0[0] = 0;
			current_tip_filament.chunks[0].r_0[0] = release_r0;
			current_tip_filament.chunks[0].r_c[0] = current_tip_filament.chunks[0].r_0[0];
			current_tip_filament.chunks[0].x_e[0] = 0;
			current_tip_filament.chunks[0].phi[0] = 0;

			// Trailers of the inboard vortex sheet: the trailed circulation
			// between the root and the circulation peak, which returns the tip
			// vortex's circulation. Their newest points are set here, like the
			// tip vortex's above, and all trailers convect together below.
			size_inboard_trailers(wake_history, rotor_idx, blade_idx, num_other, num_sheet);
			if(num_other > 0) {
				auto releases = release.inboard;
				if(has_sheet) {
					foreach(k; 1..num_groups + 1) releases ~= TrailerRelease(sheet.releases[0].roll.r_release[k], sheet.releases[0].roll.gamma[k]);
				} else if(reversed_vortex) {
					releases ~= release.reversed;
				}

				immutable double tip_core = current_tip_filament.chunks[0].r_0[0];
				immutable double sheet_core = blade_geo.near_wake.inboard_core_radius*blade_geo.average_chord;

				foreach(t_idx; 0..num_other) {
					// The reversed tip vortex has the tip vortex's core.
					immutable double core = t_idx < num_inboard && sheet_core > 0 ? sheet_core : tip_core;
					// Start the trailer from the blade state's (possibly
					// deformed) position at its release radius.
					immutable double[3] pos = blade_state_position_at(blade_state, r_elements, releases[t_idx].r);
					static if(AC == ArrayContainer.none) {
						auto trailer = &wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[t_idx];
					} else {
						// Array indexing already yields a pointer.
						auto trailer = wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[t_idx];
					}
					trailer.chunks[0].x[0] = pos[0];
					trailer.chunks[0].y[0] = pos[1];
					trailer.chunks[0].z[0] = pos[2];
					trailer.chunks[0].gamma[0] = releases[t_idx].gamma;
					trailer.chunks[0].l_0[0] = 0;
					trailer.chunks[0].r_0[0] = core;
					trailer.chunks[0].r_c[0] = core;
					trailer.chunks[0].x_e[0] = 0;
					trailer.chunks[0].phi[0] = 0;
				}
			}

			// Convect the trailed filaments one step, the tip vortex first: the
			// previous step's points move with the freestream and the inflow,
			// age by one point and grow their cores.
			foreach(trailer_idx; 0..1 + num_other) {
				auto current_chunks = trailer_idx == 0
					? &current_tip_filament.chunks
					: &wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[trailer_idx - 1].chunks;
				auto previous_chunks = trailer_idx == 0
					? &wake_history.history[1].rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks
					: &wake_history.history[1].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[trailer_idx - 1].chunks;
				foreach(c_idx, ref chunk; (*previous_chunks)) {

					auto global_infow = Vector!(4, Chunk)(0);
					VelocityQuery query = { receiver: Receiver.trailed, rotor_idx: rotor_idx, blade_idx: blade_idx };
					field.add(query, Sources.unsteady, chunk.x, chunk.y, chunk.z, global_infow);
					field.add(query, Sources.steady, chunk.x, chunk.y, chunk.z, global_infow);

					immutable Chunk v_x = global_infow[0][];
					immutable Chunk v_y = global_infow[1][];
					immutable Chunk v_z = global_infow[2][];

					Chunk tmp_x = chunk.x[] + dt*v_x[];
					Chunk tmp_y = chunk.y[] + dt*v_y[];
					Chunk tmp_z = chunk.z[] + dt*v_z[];

					// The sheet's groups also move as they roll up.
					immutable ptrdiff_t group = group_of(trailer_idx);
					if(group >= 0) foreach(e; 0..chunk_size) {
						immutable size_t age = c_idx*chunk_size + e + 1;
						if(age >= sheet.releases.length) break;
						auto leaving = &sheet.releases[age];
						if(leaving.roll.table.length == 0 || age >= leaving.grid.node.length) continue;
						immutable now = leaving.roll.at(leaving.grid, group, age), before = leaving.roll.at(leaving.grid, group, age - 1);
						immutable double outboard = radius*(now[0] - before[0]), up = radius*(now[1] - before[1]);
						tmp_x[e] += outboard*leaving.outboard[0] + up*leaving.up[0];
						tmp_y[e] += outboard*leaving.outboard[1] + up*leaving.up[1];
						tmp_z[e] += outboard*leaving.outboard[2] + up*leaving.up[2];
					}

					(*current_chunks)[c_idx].x[1..$] = tmp_x[0..$-1];
					(*current_chunks)[c_idx].y[1..$] = tmp_y[0..$-1];
					(*current_chunks)[c_idx].z[1..$] = tmp_z[0..$-1];
					(*current_chunks)[c_idx].v_z[1..$] = v_z[0..$-1];
					(*current_chunks)[c_idx].x_e[1..$] = chunk.x_e[0..$-1];
					(*current_chunks)[c_idx].gamma[1..$] = chunk.gamma[0..$-1];

					(*current_chunks)[c_idx].dx[0..$-1] = (*current_chunks)[c_idx].x[0..$-1] - (*current_chunks)[c_idx].x[1..$];
					(*current_chunks)[c_idx].dy[0..$-1] = (*current_chunks)[c_idx].y[0..$-1] - (*current_chunks)[c_idx].y[1..$];
					(*current_chunks)[c_idx].dz[0..$-1] = (*current_chunks)[c_idx].z[0..$-1] - (*current_chunks)[c_idx].z[1..$];

					(*current_chunks)[c_idx].dx[$-1] = (*current_chunks)[c_idx].x[$-1] - tmp_x[$-1];
					(*current_chunks)[c_idx].dy[$-1] = (*current_chunks)[c_idx].y[$-1] - tmp_y[$-1];
					(*current_chunks)[c_idx].dz[$-1] = (*current_chunks)[c_idx].z[$-1] - tmp_z[$-1];

					immutable Chunk l2 = (*current_chunks)[c_idx].dx[]*(*current_chunks)[c_idx].dx[] + (*current_chunks)[c_idx].dy[]*(*current_chunks)[c_idx].dy[] + (*current_chunks)[c_idx].dz[]*(*current_chunks)[c_idx].dz[];
					immutable Chunk l = sqrt(l2);

					immutable Chunk Rev = (*current_chunks)[c_idx].gamma[]/atmo.kinematic_viscosity;

					immutable Chunk tmp_phi = chunk.phi[] + dt*((*current_chunks)[c_idx].l_0[]/l[])*abs(omega);
					// Nitya: eq. 62

					(*current_chunks)[c_idx].l_0[1..$] = l[0..$-1];

					immutable Chunk r_0 = (*current_chunks)[c_idx].r_0[];
					immutable Chunk delta = 1 + wake_history.a1*abs(Rev)[];

					Chunk r_c_rad = r_0[]*r_0[];
					r_c_rad[] += 4.0*alpha_l*atmo.kinematic_viscosity*delta[]*tmp_phi[]/abs(omega);
					(*current_chunks)[c_idx].r_c = sqrt(r_c_rad)[];
					(*current_chunks)[c_idx].volume = (*current_chunks)[c_idx].r_c[]*(*current_chunks)[c_idx].r_c[]*l[];
					(*current_chunks)[c_idx].d_volume[1..$] = chunk.volume[0..$-1] - (*current_chunks)[c_idx].volume[1..$];
					(*current_chunks)[c_idx].phi[1..$] = tmp_phi[0..$-1];
					(*current_chunks)[c_idx].r_0[1..$] = chunk.r_0[0..$-1];

					if(c_idx > 0) {
						(*current_chunks)[c_idx].d_volume[0] = (*previous_chunks)[c_idx - 1].volume[$ - 1] - (*current_chunks)[c_idx].volume[0];
					}

					// Only update index 0 if this is not the last chunk. Index 0 of the first chunk is
					// the most recent and is updated later.
					if(c_idx != (*previous_chunks).length - 1) {
						(*current_chunks)[c_idx + 1].x[0] = tmp_x[$-1];
						(*current_chunks)[c_idx + 1].y[0] = tmp_y[$-1];
						(*current_chunks)[c_idx + 1].z[0] = tmp_z[$-1];
						(*current_chunks)[c_idx + 1].v_z[0] = v_z[$-1];
						(*current_chunks)[c_idx + 1].x_e[0] = chunk.x_e[$-1];
						(*current_chunks)[c_idx + 1].gamma[0] = chunk.gamma[$-1];
						(*current_chunks)[c_idx + 1].l_0[0] = l[$-1];
						(*current_chunks)[c_idx + 1].r_0[0] = chunk.r_0[$-1];
						(*current_chunks)[c_idx + 1].phi[0] = tmp_phi[$-1];
					} else {
						(*current_chunks)[c_idx].phi[$-1] = (*current_chunks)[c_idx].phi[$-2];
						(*current_chunks)[c_idx].r_c[$-1] = (*current_chunks)[c_idx].r_c[$-2];
					}
				}

				double dx = (*current_chunks)[0].dx[0];
				double dy = (*current_chunks)[0].dy[0];
				double dz = (*current_chunks)[0].dz[0];
				double l = sqrt(dx*dx + dy*dy + dz*dz);

				(*current_chunks)[0].l_0[0] = l;

				// A group's core takes in its spread about its centre.
				immutable ptrdiff_t group = group_of(trailer_idx);
				if(group >= 0) foreach(age, ref leaving; sheet.releases) {
					if(leaving.roll.table.length == 0) continue;
					immutable double spread = radius*leaving.roll.at(leaving.grid, group, age)[2];
					immutable double core = sqrt(release_r0*release_r0 + spread*spread);
					(*current_chunks)[age/chunk_size].r_0[age%chunk_size] = core;
					if(age == 0) (*current_chunks)[0].r_c[0] = core;
				}
			}

			static if(AC == ArrayContainer.none) {
				lump_trailers(wake_history.history[0].rotor_wakes[rotor_idx], blade_idx, blade_geo.near_wake.far_distance*blade_geo.average_chord);
			} else {
				lump_trailers(*wake_history.history[0].rotor_wakes[rotor_idx], blade_idx, blade_geo.near_wake.far_distance*blade_geo.average_chord);
			}
		}

		if(wake_history.history[0].rotor_wakes[rotor_idx].current_shed_idx < wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[0].shed_wake_length) {
			wake_history.history[0].rotor_wakes[rotor_idx].current_shed_idx++;
		}
	}
}

version(unittest) private {
	enum test_filament_points = 16;

	FilamentChunk[] test_helix(double y_0, double z_0) {
		auto chunks = new FilamentChunk[test_filament_points/chunk_size];
		foreach(i; 0..test_filament_points) {
			immutable double t = 0.15*i;
			chunks[i/chunk_size].x[i%chunk_size] = cos(t);
			chunks[i/chunk_size].y[i%chunk_size] = sin(t) + y_0;
			chunks[i/chunk_size].z[i%chunk_size] = -0.05*i + z_0;
			chunks[i/chunk_size].gamma[i%chunk_size] = 1.0;
			chunks[i/chunk_size].r_c[i%chunk_size] = 1.0e-3;
		}
		return chunks;
	}

	InducedVelocities test_velocity_near(FilamentChunk[] filament, double x_0, double y_0, double z_0) {
		Chunk x, y, z;
		foreach(k; 0..chunk_size) {
			x[k] = x_0 + 0.05*k;
			y[k] = 0.2 + y_0;
			z[k] = 0.1 + z_0;
		}
		immutable Chunk zero = 0;
		BWIinputsChunk[] no_bwi;
		return compute_filament_induced_velocities(filament, x, y, z, 0, no_bwi, zero, zero, zero, 0, false);
	}

	double test_relative_change(InducedVelocities a, InducedVelocities b) {
		double change = 0;
		double size = 0;
		foreach(k; 0..chunk_size) {
			change = fmax(change, abs(a.v_x[k] - b.v_x[k]) + abs(a.v_y[k] - b.v_y[k]) + abs(a.v_z[k] - b.v_z[k]));
			size = fmax(size, abs(a.v_x[k]) + abs(a.v_y[k]) + abs(a.v_z[k]));
		}
		return change/size;
	}
}

unittest {
	// The induced velocity of a filament does not depend on where it sits
	// (the first segment's virtual neighbour had y and z swapped).
	auto reference = test_velocity_near(test_helix(0, 0), 0.9, 0, 0);
	foreach(offset; [[5.0, 0.0], [0.0, -3.0], [-7.0, 4.0]]) {
		auto moved = test_velocity_near(test_helix(offset[0], offset[1]), 0.9, offset[0], offset[1]);
		assert(test_relative_change(reference, moved) < 1.0e-12);
	}
}

unittest {
	// The last segment of a filament counts, and evaluating the filament does
	// not change its circulation.
	auto filament = test_helix(0, 0);
	immutable double x_last = filament[$-1].x[$-2];
	auto before = test_velocity_near(filament, x_last, 0, 0);
	assert(filament[$-1].gamma[$-1] == 1.0);
	filament[$-1].gamma[$-2] = 2.0;
	assert(test_relative_change(before, test_velocity_near(filament, x_last, 0, 0)) > 1.0e-3);
}

unittest {
	// Inboard-trailer binning of a non-monotonic sheet: the circulation dips
	// between the root and the peak, so a bin can hold opposite gradients
	// that cancel in its net strength. Net circulation is exact for any
	// trailer count; the signed first moment and the induced velocity of
	// the lumped trailers converge to the resolved sheet's as trailers are
	// added.
	import std.math : abs, sin, PI, sqrt;
	import std.stdio : stderr;
	immutable double r_root = 0.22, r_peak = 0.85, dz = 0.05;
	foreach(amplitude; [0.0, 0.6]) {
	// amplitude 0: a monotonic rise to the peak, for reference.
	double gamma_of(double rr) {
		immutable double x = (rr - r_root)/(1.0 - r_root);
		return x*(1.0 + amplitude*sin(3.0*PI*x));
	}
	enum size_t ne = 192;
	auto r = new double[ne], g = new double[ne];
	foreach(e; 0..ne) { r[e] = r_root + (1.0 - r_root)*(e + 0.5)/ne; g[e] = gamma_of(r[e]); }
	size_t peak = 0;
	foreach(e; 0..ne) if(r[e] <= r_peak && abs(g[e]) > abs(g[peak])) peak = e;

	// The resolved inboard sheet: the piecewise-linear drops between the
	// root and the peak, as inboard_trailer_releases sees them.
	double[] sheet_r, sheet_g;
	sheet_r ~= 0.5*(r_root + r[0]); sheet_g ~= 0.0 - g[0];
	foreach(e; 1..peak + 1) { sheet_r ~= 0.5*(r[e - 1] + r[e]); sheet_g ~= g[e - 1] - g[e]; }
	double moment(const double[] rs, const double[] gs) { double m = 0; foreach(i; 0..rs.length) m += gs[i]*rs[i]; return m; }
	double w_at(const double[] rs, const double[] gs, double y) {
		double w = 0;
		foreach(i; 0..rs.length) w += gs[i]*(y - rs[i])/(2.0*PI*((y - rs[i])^^2 + dz*dz));
		return w;
	}
	immutable double m_ref = moment(sheet_r, sheet_g);
	double[] ys;
	foreach(i; 0..161) ys ~= 0.2 + 0.8*i/160.0;
	double w_scale = 0;
	foreach(y; ys) w_scale = fmax(w_scale, abs(w_at(sheet_r, sheet_g, y)));

	double[] moment_error, w_error;
	foreach(n; [1UL, 2, 3, 4, 6, 8, 12, 16, 32]) {
		auto rel = inboard_trailer_releases(r, g, peak, r_root, n);
		double[] tr, tg;
		foreach(t; rel) { tr ~= t.r; tg ~= t.gamma; }
		double rms = 0;
		foreach(y; ys) rms += (w_at(tr, tg, y) - w_at(sheet_r, sheet_g, y))^^2;
		rms = sqrt(rms/ys.length)/w_scale;
		moment_error ~= abs(moment(tr, tg) - m_ref)/abs(m_ref);
		w_error ~= rms;
		stderr.writefln("trailer binning, %s sheet: %2s trailers, first-moment error %.2e, induced-velocity RMS error %.3f of peak", amplitude > 0 ? "non-monotonic" : "monotonic", n, moment_error[$ - 1], rms);
	}
	// Net circulation alone cannot see the binning error; the first moment
	// and the induced velocity do, and they fall as trailers are added.
	// A monotonic bin keeps the first moment exactly (the centroid rule);
	// with opposite gradients in a bin it is lost.
	if(amplitude == 0) foreach(err; moment_error) assert(err < 1.0e-12);
	else assert(moment_error[0] > 1.0e-2 && moment_error[$ - 1] < 1.0e-3);
	assert(w_error[$ - 1] < 0.01*w_error[0]);
	}
}


unittest {
	// Trailed vortices lumped far from a blade against every filament acting
	// at every point: a rolled-up sheet of four filaments, a reversed tip's
	// and a root vortex, on helices below a chunk of stations. With an
	// infinite reach the two are the same sum.
	import std.stdio : stderr;
	enum size_t points = 128;
	auto wake = RotorWake(1, chunk_size, 1, 1);
	wake.tip_vortices[0] = VortexFilament(points);
	wake.inboard_trailers[0] = TipVortexT!(ArrayContainer.none)(5, points);
	wake.inboard_trailers[0].num_sheet = 4;
	immutable double chord = 0.06;
	void helix(ref VortexFilament filament, double radius, double gamma, double swirl) {
		foreach(i; 0..points) {
			immutable double t = 0.1*i;
			auto chunk = &filament.chunks[i/chunk_size];
			// The groups turn about their common centre as they age.
			chunk.x[i%chunk_size] = (radius + 0.02*cos(t + swirl))*cos(t);
			chunk.y[i%chunk_size] = (radius + 0.02*cos(t + swirl))*sin(t);
			chunk.z[i%chunk_size] = -0.03*t + 0.02*sin(t + swirl);
			chunk.gamma[i%chunk_size] = gamma;
			chunk.r_c[i%chunk_size] = 0.2*chord;
		}
	}
	helix(wake.tip_vortices[0], 0.95, 0.25, 0);
	auto others = wake.inboard_trailers[0].trailing_filaments;
	helix(others[0], 0.25, -0.9, 0);
	foreach(k; 1..4) helix(others[k], 0.95, 0.25, 0.5*PI*k);
	helix(others[4], 0.98, -0.1, 1.0);

	Chunk[3][2] at, exact, split;
	Chunk x, y, z;
	foreach(e; 0..chunk_size) {
		x[e] = 0.6 + 0.05*e;
		y[e] = 0;
		z[e] = 0.03;
	}
	foreach(i; 0..2) {
		at[i][0] = x;
		at[i][1][] = y[] - 0.5*chord*i;
		at[i][2] = z;
	}
	immutable Chunk x_mean = x[], y_mean = y[] - 0.25*chord, z_mean = z[];
	void evaluate(ref Chunk[3][2] v) {
		foreach(i; 0..2) foreach(k; 0..3) v[i][k][] = 0;
		add_trailed_velocities(wake, 0, 1, x_mean, y_mean, z_mean, at, 2, v);
	}
	double difference() {
		double change = 0, size = 0;
		foreach(i; 0..2) foreach(k; 0..3) foreach(e; 0..chunk_size) {
			change = fmax(change, abs(split[i][k][e] - exact[i][k][e]));
			size = fmax(size, abs(exact[i][k][e]));
		}
		return change/size;
	}
	evaluate(exact);
	lump_trailers(wake, 0, double.infinity);
	assert(wake.far_trailers[0].filaments.length == 3 && wake.far_trailers[0].filaments[0].members == [0, 2, 3, 4]);
	// The sheet at its centre, with its circulation and spread.
	auto sheet = wake.far_trailers[0].filaments[0].chunks[1];
	assert(isClose(sheet.gamma[0], 1.0) && isClose(sheet.r_c[0], sqrt((0.2*chord)^^2 + 0.02^^2), 1.0e-3));
	evaluate(split);
	assert(difference() < 1.0e-6);
	double[] errors;
	foreach(reach; [2.0, 6.0, 12.0]) {
		lump_trailers(wake, 0, reach*chord);
		evaluate(split);
		errors ~= difference();
	}
	stderr.writefln("far wake lumped past 2, 6 and 12 chords: largest velocity error %(%.4f %) of the largest", errors);
	assert(errors[1] < 0.01 && errors[2] <= errors[1] && errors[1] < errors[0]);
}

unittest {
	// Positions on a straight blade are reproduced at any radius, including
	// outboard of the last element and are held at the first element inboard.
	import std.math : isClose;
	static struct PositionChunk { Chunk x, y, z; }
	static struct PositionState { PositionChunk[] chunks; }
	enum size_t n = 2*chunk_size;
	PositionState state;
	state.chunks = new PositionChunk[n/chunk_size];
	auto r = new double[n];
	double[3] line(double rr) { return [2.0*rr, 0.1 - 0.5*rr, 0.03*rr]; }
	foreach(e; 0..n) {
		r[e] = 0.22 + (1.0 - 0.22)*(e + 0.5)/(n + 0.5);
		immutable p = line(r[e]);
		state.chunks[e/chunk_size].x[e%chunk_size] = p[0];
		state.chunks[e/chunk_size].y[e%chunk_size] = p[1];
		state.chunks[e/chunk_size].z[e%chunk_size] = p[2];
	}
	foreach(rq; [0.5, r[$ - 1], 0.997, 1.0]) {
		immutable got = blade_state_position_at(state, r, rq);
		immutable want = line(rq);
		foreach(k; 0..3) assert(isClose(got[k], want[k], 1.0e-12, 1.0e-14));
	}
	assert(r[$ - 1] < 0.997);
	immutable root = blade_state_position_at(state, r, 0.1);
	foreach(k; 0..3) assert(root[k] == line(r[0])[k]);
}

unittest {
	// The interaction record of a segment is this step's alone, also where the
	// blade's first section is the nearest.
	import std.math : isClose;
	auto filament = VortexFilament(2*chunk_size);
	foreach(c_idx, ref chunk; filament.chunks) foreach(k; 0..chunk_size) {
		chunk.x[k] = 0.1*(c_idx*chunk_size + k);
		chunk.y[k] = 0;
		chunk.z[k] = 0;
		chunk.gamma[k] = 0.02;
		chunk.r_c[k] = 0.01;
	}
	BWIinputsChunk[2] fresh, stale;
	foreach(ref record; stale) {
		record.gamma_w[] = 7;
		record.r_c_ave[] = 7;
		foreach(k; 0..chunk_size) record.r_vortex[k] = record.pos_v[k] = Vec3(7, 7, 7);
	}
	// Sections leading away from the filament.
	Chunk x = 0.35, y, z = 0.1, zero = 0.0;
	foreach(k; 0..chunk_size) y[k] = 0.2 + 0.1*k;
	auto a = fresh[], b = stale[];
	compute_filament_induced_velocities(filament.chunks, x, y, z, 0, a, zero, zero, zero, 0, true);
	compute_filament_induced_velocities(filament.chunks, x, y, z, 0, b, zero, zero, zero, 0, true);
	foreach(c_idx; 0..2) foreach(k; 0..chunk_size) {
		if(c_idx == 1 && k == chunk_size - 1) continue; // no segment after the last point
		assert(b[c_idx].bladeSec_idx[k] == 0);
		assert(isClose(b[c_idx].gamma_w[k], 0.02) && isClose(b[c_idx].r_c_ave[k], a[c_idx].r_c_ave[k]));
		foreach(d; 0..3) assert(b[c_idx].r_vortex[k][d] == a[c_idx].r_vortex[k][d] && b[c_idx].pos_v[k][d] == a[c_idx].pos_v[k][d]);
	}
}

unittest {
	// The lengths of a filament's segments, across chunks and up to its end.
	import std.math : isClose;
	auto filament = VortexFilament(2*chunk_size);
	foreach(c_idx, ref chunk; filament.chunks) foreach(k; 0..chunk_size) {
		immutable double s = c_idx*chunk_size + k;
		chunk.x[k] = 0.3*s;
		chunk.y[k] = c_idx == 1 && k > 4 ? double.nan : 0.4*s;
		chunk.z[k] = 2;
	}
	immutable Chunk first = segment_lengths(filament.chunks[0], filament.chunks[1]);
	immutable Chunk second = segment_lengths(filament.chunks[1], filament.chunks[1]);
	foreach(k; 0..chunk_size) assert(isClose(first[k], 0.5));
	foreach(k; 0..4) assert(isClose(second[k], 0.5));
	assert(second[4] == 0.0 && second[6] == 0.0);
}

unittest {
	// A zero length wake history leaves the tip wake empty, and the blades still
	// shed. This used to write past the end of the empty tip wake.
	enum elements = 2*chunk_size;
	auto ac = AircraftT!(ArrayContainer.none)(1, 0);
	ac.rotors[0] = RotorGeometryT!(ArrayContainer.none)(1, Vec3(0, 0, 0), 2.0, 0.1);
	ac.rotors[0].frame = new Frame(Vec3(0, 0, 1), 0.0, Vec3(0, 0, 0), ac.root_frame, "rotor", FrameType.rotor);
	ac.rotors[0].blades[0].frame = ac.rotors[0].frame;
	ac.rotors[0].blades[0].average_chord = 0.1;
	ac.rotors[0].blades[0].chunks = new BladeGeometryChunk[elements/chunk_size];
	foreach(ref chunk; ac.rotors[0].blades[0].chunks) {
		chunk.xi[] = 0;
	}

	AircraftStateT!(ArrayContainer.none) ac_state;
	ac_state.freestream = Vec4(30, 0, 0, 0);
	ac_state.rotor_states = new RotorStateT!(ArrayContainer.none)[1];
	ac_state.rotor_states[0].blade_states = new BladeStateT!(ArrayContainer.none)[1];
	ac_state.rotor_states[0].blade_states[0].chunks = new BladeStateChunk[elements/chunk_size];
	foreach(ref chunk; ac_state.rotor_states[0].blade_states[0].chunks) {
		chunk.x[] = 1;
		chunk.y[] = 2;
		chunk.z[] = 3;
		chunk.gamma[] = 0.5;
	}

	auto input = AircraftInputStateT!(ArrayContainer.none)(1, 1, 0);
	input.rotor_inputs[0].angular_velocity = 100;
	input.rotor_inputs[0].r_0[0] = 0.1;

	ac_state.rotor_states[0].inflow_model = new NullInflow!(ArrayContainer.none)(&ac.rotors[0], &input.rotor_inputs[0]);

	auto history = WakeHistoryT!(ArrayContainer.none)(1, [size_t(1)], [size_t(0)], 2, elements, [size_t(2)], [size_t(1)]);
	update_wake(ac, ac_state, input, history, Atmosphere(1.2, 18.0e-6, 340), 0, 1.0e-4);

	auto rotor_wake = &history.history[0].rotor_wakes[0];
	assert(rotor_wake.shed_vortices[0].shed_filaments[0].chunks[0].x[0] == 1);
	assert(rotor_wake.tip_vortices[0].chunks.length == 0);

	// The next step also reads the empty wake.
	update_wake(ac, ac_state, input, history, Atmosphere(1.2, 18.0e-6, 340), 1, 1.0e-4);
}
