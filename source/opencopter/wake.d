module opencopter.wake;

import opencopter.aircraft;
import opencopter.atmosphere;
import opencopter.config;
import opencopter.inflow;
import opencopter.math;
import opencopter.memory;
import opencopter.bwi;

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
	Chunk release_x; // Where the point left the blade, in the frame of the rotor's inflow model, over the radius.
	Chunk release_y;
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
			chunk.r_c = 0.00001;
		}

		length = 0;
	}

	this(FilamentChunk* slice, size_t slice_length) {
		mixin(array_ctor_mixin_slice!(AC, "FilamentChunk", "chunks", "cast(FilamentChunk[])slice[0..slice_length]"));

		foreach(ref chunk; chunks) {
			chunk.gamma[] = 0;
			chunk.phi[] = 0;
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
 +	the tip vortex in tip_vortices and the trailers that represent the
 +	inboard vortex sheet here, root first.
 +/
extern(C++) struct TipVortexT(ArrayContainer AC) {
	mixin ArrayDeclMixin!(AC, VortexFilamentT!(AC), "trailing_filaments");

	this(size_t num_trailers, size_t wake_history) {
		mixin(array_ctor_mixin!(AC, "VortexFilamentT!(AC)", "trailing_filaments", "num_trailers"));
		foreach(ref filament; trailing_filaments) {
			filament = VortexFilamentT!AC(wake_history);
		}
	}
}

alias VortexFilament = VortexFilamentT!(ArrayContainer.none);

alias RotorWake = RotorWakeT!(ArrayContainer.none);

extern(C++) struct RotorWakeT(ArrayContainer AC) {
		
	mixin ArrayDeclMixin!(AC, VortexFilamentT!(AC), "tip_vortices");
	mixin ArrayDeclMixin!(AC, ShedVortexT!(AC), "shed_vortices");
	/++
	 +	Per blade, the trailers of the inboard vortex sheet, root first. Empty
	 +	unless the blade's NearWakeSettings ask for more than the tip vortex;
	 +	update_wake sizes them.
	 +/
	mixin ArrayDeclMixin!(AC, TipVortexT!(AC), "inboard_trailers");
	// 09/02: Nitya
	mixin ArrayDeclMixin!(AC, VortexInteraction_multiRotorT!(AC), "interaction_perRotor");

	Chunk[][] last_gammas;

	/++
	 +	Per blade and trailed vortex (tip vortex first, then the inboard
	 +	trailers), the release radii given by the circulation, over the
	 +	radius, newest first, over the last three half-widths of
	 +	NearWakeSettings.release_smoothing; empty when it is off. Kept in the
	 +	newest wake of the history only.
	 +/
	double[][][] release_history;

	/// Per blade, the smoothing half-width, in points, that release_history
	/// was kept for; the history starts again when it changes.
	size_t[] release_history_points;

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

		last_gammas = new Chunk[][num_blades];
		release_history = new double[][][num_blades];
		release_history_points = new size_t[num_blades];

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

/++
 +	Holds the wake data for the specified number of rotors. This represents a single timestep
 +/
struct WakeT(ArrayContainer AC) {

	mixin ArrayDeclMixin!(AC, RotorWakeT!(AC), "rotor_wakes");

	double[][] smoothing_buffer;
	double[][] raw_buffer;
	// Nitya: WHAT ARE THESE BUFFERS FOR?

	this(size_t num_rotors, size_t num_blades, size_t wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {

		immutable actual_wake_history = wake_history%chunk_size == 0 ? wake_history : wake_history + (chunk_size - wake_history%chunk_size);
		immutable actual_radial_elements = radial_elements%chunk_size == 0 ? radial_elements : radial_elements + (chunk_size - radial_elements%chunk_size);

		mixin(array_ctor_mixin!(AC, "RotorWakeT!(AC)", "rotor_wakes", "num_rotors"));
		foreach(r_idx, ref rotor_wake; rotor_wakes) {
			rotor_wake = RotorWakeT!AC(num_blades, actual_radial_elements, shed_release[r_idx], num_rotors);
			foreach(ref filament; rotor_wake.tip_vortices) {
				filament = VortexFilamentT!AC(actual_wake_history);
			}

			foreach(ref shed_vortex; rotor_wake.shed_vortices) {
				shed_vortex = ShedVortexT!AC(actual_radial_elements, shed_history[r_idx]);
			}
			// 09/02: Nitya
			
			foreach(ref interaction; rotor_wake.interaction_perRotor) {
			 	interaction = VortexInteraction_multiRotorT!AC(num_blades, num_blades, actual_wake_history, actual_radial_elements);
			}

			smoothing_buffer ~= new double[actual_wake_history];
			raw_buffer ~= new double[actual_wake_history];
		}
	}

	this(size_t num_rotors, size_t num_blades, const(size_t[]) wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {

		auto actual_wake_history = wake_history.map!(w => w%chunk_size == 0 ? w : w + (chunk_size - w%chunk_size)).array;
		// Nitya: WHAT IS wake_history.map??

		immutable actual_radial_elements = radial_elements%chunk_size == 0 ? radial_elements : radial_elements + (chunk_size - radial_elements%chunk_size);

		mixin(array_ctor_mixin!(AC, "RotorWakeT!(AC)", "rotor_wakes", "num_rotors"));
		foreach(r_idx, ref rotor_wake; rotor_wakes) {

			rotor_wake = RotorWakeT!AC(num_blades, actual_radial_elements, shed_release[r_idx], num_rotors);
			foreach(ref filament; rotor_wake.tip_vortices) {
				filament = VortexFilamentT!AC(actual_wake_history[r_idx]);
			}

			foreach(ref shed_vortex; rotor_wake.shed_vortices) {
				shed_vortex = ShedVortexT!AC(actual_radial_elements, shed_history[r_idx]);
			}
			// 09/02: Nitya
			foreach(ref interaction; rotor_wake.interaction_perRotor) {
			 	interaction = VortexInteraction_multiRotorT!AC(num_blades, num_blades, actual_wake_history[r_idx], actual_radial_elements);
			}

			smoothing_buffer ~= new double[actual_wake_history[r_idx]];
			raw_buffer ~= new double[actual_wake_history[r_idx]];
		}
	}

	this(size_t num_rotors, const(size_t[]) num_blades, size_t wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {

		immutable actual_wake_history = wake_history%chunk_size == 0 ? wake_history : wake_history + (chunk_size - wake_history%chunk_size);
		immutable actual_radial_elements = radial_elements%chunk_size == 0 ? radial_elements : radial_elements + (chunk_size - radial_elements%chunk_size);

		mixin(array_ctor_mixin!(AC, "RotorWakeT!(AC)", "rotor_wakes", "num_rotors"));
		foreach(r_idx, ref rotor_wake; rotor_wakes) {
			rotor_wake = RotorWakeT!AC(num_blades[r_idx], actual_radial_elements, shed_release[r_idx], num_rotors);
			foreach(ref filament; rotor_wake.tip_vortices) {
				filament = VortexFilamentT!AC(actual_wake_history);
			}

			foreach(ref shed_vortex; rotor_wake.shed_vortices) {
				shed_vortex = ShedVortexT!AC(actual_radial_elements, shed_history[r_idx]);
			}
			// 09/02: Nitya
			foreach(r_idx2, ref interaction; rotor_wake.interaction_perRotor) {
			 	interaction = VortexInteraction_multiRotorT!AC(num_blades[r_idx], num_blades[r_idx2], actual_wake_history, actual_radial_elements);
			}

			smoothing_buffer ~= new double[actual_wake_history];
			raw_buffer ~= new double[actual_wake_history];
		}
	}

	this(size_t num_rotors, const(size_t[]) num_blades, const(size_t[]) wake_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release) {

		auto actual_wake_history = wake_history.map!(w => w%chunk_size == 0 ? w : w + (chunk_size - w%chunk_size)).array;

		immutable actual_radial_elements = radial_elements%chunk_size == 0 ? radial_elements : radial_elements + (chunk_size - radial_elements%chunk_size);

		mixin(array_ctor_mixin!(AC, "RotorWakeT!(AC)", "rotor_wakes", "num_rotors"));
		foreach(r_idx, ref rotor_wake; rotor_wakes) {

			rotor_wake = RotorWakeT!AC(num_blades[r_idx], actual_radial_elements, shed_release[r_idx], num_rotors);
			foreach(ref filament; rotor_wake.tip_vortices) {
				debug writeln("filament:", filament);
				filament = VortexFilamentT!AC(actual_wake_history[r_idx]);
			}

			foreach(ref shed_vortex; rotor_wake.shed_vortices) {
				shed_vortex = ShedVortexT!AC(actual_radial_elements, shed_history[r_idx]);
			}
			
			// 09/02: Nitya
			foreach(r_idx2, ref interaction; rotor_wake.interaction_perRotor) {
			 	interaction = VortexInteraction_multiRotorT!AC(num_blades[r_idx], num_blades[r_idx2], actual_wake_history[r_idx], actual_radial_elements);
			}

			smoothing_buffer ~= new double[actual_wake_history[r_idx]];
			raw_buffer ~= new double[actual_wake_history[r_idx]];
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

	this(size_t num_rotors, size_t num_blades, size_t wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {

		this.hybrid = hybrid;
		a1 = _a1;

		mixin(array_ctor_mixin!(AC, "WakeT!(AC)", "history", "time_history"));

		foreach(ref wake; history) {
			wake = WakeT!AC(num_rotors, num_blades, wake_history, radial_elements, shed_history, shed_release);
		}
	}

	this(size_t num_rotors, size_t num_blades, const(size_t[]) wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {

		this.hybrid = hybrid;
		a1 = _a1;

		mixin(array_ctor_mixin!(AC, "WakeT!(AC)", "history", "time_history"));

		foreach(ref wake; history) {
			wake = WakeT!AC(num_rotors, num_blades, wake_history, radial_elements, shed_history, shed_release);
		}
	}

	this(size_t num_rotors, const(size_t[]) num_blades, size_t wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {

		this.hybrid = hybrid;
		a1 = _a1;

		mixin(array_ctor_mixin!(AC, "WakeT!(AC)", "history", "time_history"));

		foreach(ref wake; history) {
			wake = WakeT!AC(num_rotors, num_blades, wake_history, radial_elements, shed_history, shed_release);
		}
	}

	this(size_t num_rotors, const(size_t[]) num_blades, const(size_t[]) wake_history, size_t time_history, size_t radial_elements, const(size_t[]) shed_history, const(size_t[]) shed_release, double _a1 = 6.5e-5, bool hybrid = false) {

		this.hybrid = hybrid;
		a1 = _a1;

		mixin(array_ctor_mixin!(AC, "WakeT!(AC)", "history", "time_history"));

		foreach(ref wake; history) {
			wake = WakeT!AC(num_rotors, num_blades, wake_history, radial_elements, shed_history, shed_release);
		}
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

void set_wake_component(string value, VF)(auto ref VF filament, double[] data) {
	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		immutable remaining = data.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("chunk."~value~"[0..in_end_idx] = data[out_start_idx..out_end_idx];");
	}
}

void get_wake_component(string value, VF)(auto ref VF filament, double[] d) {
	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

		immutable remaining = d.length - out_start_idx;
		
		immutable out_end_idx = remaining > chunk_size ? (c_idx + 1)*chunk_size : out_start_idx + remaining;
		immutable in_end_idx = remaining > chunk_size ? chunk_size : remaining;

		mixin("d[out_start_idx..out_end_idx] = chunk."~value~"[0..in_end_idx];");
	}
}

void fill_wake_xyz_rotor_frame(RG, VF)(auto ref RG rotor, auto ref VF filament, double[] x, double[] y, double[] z) {
	foreach(c_idx, ref chunk; filament.chunks) {
		immutable out_start_idx = c_idx*chunk_size;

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

InducedVelocities compute_filament_induced_velocities(FC, BWI)(auto ref FC chunks, immutable Chunk x, immutable Chunk y, immutable Chunk z, size_t chunk_offset, auto ref BWI BWIinputs, immutable Chunk x_old, immutable Chunk y_old, immutable Chunk z_old, size_t blade_chunk_idx = 0, bool save_BWIinputs = false) {

	InducedVelocities ret;
	// Nitya: I think I have to have a tuple or new struct defined for outputting the things I need
	//		  Check if we can store the required values in FC "chunks"
	Chunk[chunk_size] v_x, v_y, v_z;

	foreach(n_idx; 0..Chunk.length) {
		v_x[n_idx][] = 0;
		v_y[n_idx][] = 0;
		v_z[n_idx][] = 0;
	}
	
	foreach(i_c_idx, ref chunk_i; chunks[chunk_offset..$]) {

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
			immutable Chunk r_c_ave = (1.0/3.0)*(r_cm1[] + r_c[] + r_cp1[]);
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
			double dx_b, dy_b, dz_b;

			if(save_BWIinputs){
				if((n_idx == 0) && (blade_chunk_idx == 0)) {
					BWIinputs[i_c_idx].miss_dist = miss_dist;
					BWIinputs[i_c_idx].bladeSec_idx = 0;
				} else{
					foreach(bwi_idx;0..Chunk.length){
						if(BWIinputs[i_c_idx].miss_dist[bwi_idx] > miss_dist[bwi_idx]){
							BWIinputs[i_c_idx].miss_dist[bwi_idx] = miss_dist[bwi_idx];
							BWIinputs[i_c_idx].bladeSec_idx[bwi_idx] = n_idx + chunk_size*blade_chunk_idx;
							BWIinputs[i_c_idx].gamma_w[bwi_idx] = gamma[bwi_idx];
							BWIinputs[i_c_idx].r_c_ave[bwi_idx] = r_c_ave[bwi_idx];
							BWIinputs[i_c_idx].r_vortex[bwi_idx] = Vec3(dx[bwi_idx], dy[bwi_idx], dz[bwi_idx]);
							dx_b = x[n_idx] - x_old[n_idx];
							dy_b = y[n_idx] - y_old[n_idx];
							dz_b = z[n_idx] - z_old[n_idx];
							BWIinputs[i_c_idx].pos_v[bwi_idx] = Vec3(x_a[bwi_idx], y_a[bwi_idx], z_a[bwi_idx]);
						}
					}
					
				} // I am not sure if we need gamma or circulation!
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
					auto ind_vel = compute_filament_induced_velocities(ac_state.rotor_states[i_rotor_idx].blade_states[i_blade_idx].chunks, x, y, z, 0, dummy_chunks, x_old, y_old, z_old, false);
					ret_shed.v_x[] += ind_vel.v_x[];
					ret_shed.v_y[] += ind_vel.v_y[];
					ret_shed.v_z[] += ind_vel.v_z[];
				}
				//writeln("in compute_wake_ind_vel_tip_only");
				if(!tip_only) {
					foreach(fil_idx, ref shed_filament; wake.rotor_wakes[i_rotor_idx].shed_vortices[i_blade_idx].shed_filaments) {
						
						auto ind_vel = compute_filament_induced_velocities(shed_filament.chunks, x, y, z, 0, dummy_chunks, x_old, y_old, z_old, false);
						ret_shed.v_x[] += ind_vel.v_x[];
						ret_shed.v_y[] += ind_vel.v_y[];
						ret_shed.v_z[] += ind_vel.v_z[];
					}
				}
			}
		}
		//writeln("in compute_wake_ind_vel_shed_only");
		if(!shed_only) {
			foreach(i_rotor_idx, ref i_rotor; ac_state.rotor_states) {
				foreach(i_blade_idx; 0..i_rotor.blade_states.length) {
					x_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].x_old;
					y_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].y_old;
					z_old = i_rotor.blade_states[i_blade_idx].chunks[blade_chunk_idx].z_old;

					immutable bool own_blade = (i_rotor_idx == rotor_idx) && (i_blade_idx == blade_idx);
					immutable size_t trailer_offset = own_blade ? own_trailer_skip_chunks : chunk_offset;
					immutable size_t num_filament_chunks = wake.rotor_wakes[i_rotor_idx].tip_vortices[i_blade_idx].chunks.length;
					if(trailer_offset < num_filament_chunks) {
						auto ind_vel = compute_filament_induced_velocities(wake.rotor_wakes[i_rotor_idx].tip_vortices[i_blade_idx].chunks, x, y, z, trailer_offset, wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].BWI_inputs, x_old, y_old, z_old, blade_chunk_idx, trackBWIevents);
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
			auto ind_vel = compute_filament_induced_velocities(ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, 0, false);
			ret.v_x[] += ind_vel.v_x[];
			ret.v_y[] += ind_vel.v_y[];
			ret.v_z[] += ind_vel.v_z[];

			//writeln("in compute_wake_ind_vel_wing_2");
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

			//writeln("in compute_wake_ind_vel_wing_3");
			foreach(fil_idx, ref shed_filament; wake.rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments){
				auto ind_vel_shed = compute_filament_induced_velocities(shed_filament.chunks, x, y, z, chunk_offset, dummy_chunks, x_old, y_old, z_old, 0, false);
				ret.v_x[] += ind_vel_shed.v_x[];
				ret.v_y[] += ind_vel_shed.v_y[];
				ret.v_z[] += ind_vel_shed.v_z[];
			}			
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

/// Where a blade's trailed vortices leave it and what they carry.
struct TrailedWakeRelease {
	/// The circulation peak; the tip vortex carries peak.gamma.
	CirculationPeak peak;
	/// Release radius of the tip vortex, over the rotor radius.
	double tip_r = 1.0;
	/// Inboard trailers, root first. They sum to -peak.gamma.
	TrailerRelease[] inboard;
}

/++
 +	The trailed-wake release of a blade with element radii r (increasing)
 +	and bound circulation gamma: the tip vortex carries the signed peak
 +	circulation, and num_inboard trailers return it between the root r_root
 +	and the same peak element. With centroid_release the tip vortex leaves
 +	from the centroid of the outboard circulation drop, otherwise from the
 +	tip.
 +/
TrailedWakeRelease trailed_wake_release(const double[] r, const double[] gamma, double r_root, size_t num_inboard, bool centroid_release) {
	assert(r.length == gamma.length && r.length > 0);
	TrailedWakeRelease release;
	release.peak = find_circulation_peak(gamma);
	release.tip_r = centroid_release ? outboard_release_radius(r, gamma, release.peak.index) : 1.0;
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
					auto rel = trailed_wake_release(r, g, r_root, n_in, true);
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
				// Legacy releases the tip vortex at the tip, with the same peak.
				auto legacy = trailed_wake_release(r, g, r_root, 0, false);
				assert(legacy.tip_r == 1.0 && legacy.peak.gamma == g[pk]);
			}
		}
		// No loading: no circulation anywhere, the tip vortex at the tip.
		auto zero = new double[ne];
		zero[] = 0;
		auto rel0 = trailed_wake_release(r, zero, r_root, 2, true);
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
		auto rel = trailed_wake_release(r, g, r_root, 1, true);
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
 +	Raised-cosine weight of a point offset points from the centre of a
 +	window of half_width points on either side: 1 at the centre, falling
 +	to (but not reaching) 0 just outside the window.
 +/
double raised_cosine_weight(double offset, size_t half_width) {
	import std.math : cos, PI;
	return 0.5 + 0.5*cos(PI*offset/(half_width + 1.0));
}

/++
 +	Radial moves, this step, of the trailed-vortex points released age
 +	steps ago, for age = half_width..2*half_width, with the release radii
 +	history (newest first, at least 3*half_width + 1 long). Each point's
 +	whole move is the raised-cosine average of the release radii from
 +	half_width steps before to half_width steps after its own, less its
 +	own: a centred average, with no phase lag. It is known once the point is
 +	half_width steps old and is applied in a raised-cosine ramp over the
 +	next half_width + 1 steps, so the filament gets no step where the
 +	moves start. moves[a - half_width] is the move of the point aged a.
 +/
void release_smoothing_moves(const double[] history, size_t half_width, double[] moves) {
	import std.math : cos, PI;
	immutable size_t h = half_width;
	assert(history.length >= 3*h + 1 && moves.length == h + 1);
	// Ramp k of h + 1: the cumulative share of the move applied by then.
	double ramp(long k) { return k <= 0 ? 0.0 : k > h ? 1.0 : 0.5 - 0.5*cos(PI*k/(h + 1.0)); }
	foreach(a; h..2*h + 1) {
		double sum = 0, weight = 0;
		foreach(j; a - h..a + h + 1) {
			immutable double w = raised_cosine_weight(cast(long)j - cast(long)a, h);
			sum += w*history[j];
			weight += w;
		}
		immutable long k = cast(long)(a - h) + 1;
		moves[a - h] = (sum/weight - history[a])*(ramp(k) - ramp(k - 1));
	}
}

unittest {
	import std.math : isClose, abs;
	enum size_t h = 4;
	auto moves = new double[h + 1];
	// A linear history is its own centred average: nothing moves.
	auto linear = new double[3*h + 1];
	foreach(i, ref v; linear) v = 0.9 - 0.001*i;
	release_smoothing_moves(linear, h, moves);
	foreach(m; moves) assert(abs(m) < 1e-14);
	// A point stepped out from its neighbours ends at their centred average
	// (filament_average's), the moves over its ages adding up to the whole
	// move.
	double total = 0;
	auto shifted = new double[3*h + 1];
	foreach(step; 0..h + 1) {
		// the point is aged h + step after h + step more releases
		shifted[] = 0.9;
		shifted[h + step] = 0.8;
		release_smoothing_moves(shifted, h, moves);
		total += moves[step];
		assert(moves[step] > 0);
	}
	auto centred = new double[2*h + 1];
	auto averaged = new double[2*h + 1];
	centred[] = 0.9;
	centred[h] = 0.8;
	filament_average(centred, averaged, h);
	assert(isClose(total, averaged[h] - 0.8));
}

/++
 +	Averages values along a filament, point i over its neighbours within
 +	half_width points on both sides, with raised-cosine weights. The window
 +	is symmetric, so it narrows to keep inside the filament: the newest point
 +	(0) keeps its own value, and a linear variation along the filament is
 +	kept exactly. NaN values (points not yet released) are left out, and
 +	stay NaN.
 +/
void filament_average(const double[] values, double[] averaged, size_t half_width) {
	import std.math : isNaN;
	import std.algorithm : min;
	assert(values.length == averaged.length);
	immutable size_t n = values.length;
	// weights[h][h + offset]: the windows of every width the ends narrow to.
	auto weights = new double[][half_width + 1];
	foreach(h, ref w; weights) {
		w = new double[2*h + 1];
		foreach(o; 0..2*h + 1) w[o] = raised_cosine_weight(cast(double)o - cast(double)h, h);
	}
	foreach(i; 0..n) {
		if(isNaN(values[i])) {
			averaged[i] = values[i];
			continue;
		}
		immutable size_t h = min(half_width, i, n - 1 - i);
		const double[] w = weights[h];
		double sum = 0, weight = 0;
		foreach(j; i - h..i + h + 1) {
			if(isNaN(values[j])) continue;
			sum += w[j + h - i]*values[j];
			weight += w[j + h - i];
		}
		averaged[i] = sum/weight;
	}
}

unittest {
	import std.math : isClose, isNaN, sin, abs;
	enum size_t n = 200;
	auto v = new double[n];
	auto a = new double[n];
	// A linear variation is kept.
	foreach(i; 0..n) v[i] = 3.0 - 0.25*i;
	filament_average(v, a, 15);
	foreach(i; 0..n) assert(isClose(a[i], v[i], 1.0e-12, 1.0e-12));
	// A wiggle a few points long is damped, a long wave is not; the ends keep
	// their own values.
	foreach(i; 0..n) v[i] = sin(2.0*3.14159265358979*i/4.0) + sin(2.0*3.14159265358979*i/150.0);
	filament_average(v, a, 15);
	assert(a[0] == v[0] && a[n - 1] == v[n - 1]);
	double short_wave = 0;
	foreach(i; 40..160) short_wave = fmax(short_wave, abs(a[i] - sin(2.0*3.14159265358979*i/150.0)));
	assert(short_wave < 0.05);
	// Points not yet released stay NaN and do not spoil their neighbours.
	v[] = 1.0;
	v[150..$] = double.nan;
	filament_average(v, a, 15);
	foreach(i; 0..150) assert(a[i] == 1.0);
	foreach(i; 150..n) assert(isNaN(a[i]));
	// No averaging with a zero width.
	foreach(i; 0..n) v[i] = i*i;
	filament_average(v, a, 0);
	assert(a == v);
}

/++
 +	Global position of the blade state at radius r_query, linear between
 +	elements. Outboard of the last element the position is extrapolated
 +	along the last two, so a release near the tip (the legacy tip vortex at
 +	1 - r_0/16) stays at its radius on grids whose last element lies further
 +	inboard; on a straight blade this is the blade-frame point. Inboard of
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
 +	already have that many.
 +/
void size_inboard_trailers(WH)(auto ref WH wake_history, size_t rotor_idx, size_t blade_idx, size_t num_trailers) {
	if(wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments.length == num_trailers) return;
	foreach(ref wake; wake_history.history) {
		immutable size_t points = wake.rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks.length*chunk_size;
		wake.rotor_wakes[rotor_idx].inboard_trailers[blade_idx] = TipVortexT!(TemplateArgsOf!(typeof(wake))[0])(num_trailers, points);
	}
}

immutable double alpha_l = 1.25643;

import core.thread;
import core.sync.barrier;

void smooth_wake_component(string component, VF)(auto ref VF filament, double[] raw_buffer, double[] smooth_buffer, long window_size) {
	get_wake_component!component(filament, raw_buffer);

	foreach(idx; 0..window_size/2) {
		smooth_buffer[idx] = raw_buffer[idx];
	}

	foreach(idx; window_size/2..raw_buffer.length - window_size/2) {
		double ave = 0;
		foreach(sub_idx; -window_size/2..window_size/2) {
			if(!raw_buffer[idx + sub_idx].isNaN) {
				ave += raw_buffer[idx + sub_idx];
			}
		}
		smooth_buffer[idx] = ave/window_size.to!double;
	}

	foreach(idx; raw_buffer.length - window_size/2..raw_buffer.length) {
		smooth_buffer[idx] = raw_buffer[idx];
	}

	set_wake_component!component(filament, smooth_buffer);
}

void update_wake(ArrayContainer AC = ArrayContainer.None)(ref AircraftT!AC ac, ref AircraftStateT!AC ac_state, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t time_step, double dt) {

	static import std.math;
	import std.stdio : writeln;
	import std.traits : ForeachType;
	
	wake_history.push_back_wake;

	foreach(rotor_idx, ref rotor; ac_state.rotor_states) {

		immutable double r_c = ac.rotors[rotor_idx].blades[0].r_c;

		immutable Vec4 freestream = ac_state.freestream;
		
		foreach(blade_idx, ref blade; rotor.blade_states) {

			// Initial tip-vortex core radius, non-dimensional; a blade input
			// overrides the rotor's value for its blade.
			immutable double r_0_nd = ac_input_state.rotor_inputs[rotor_idx].effective_r_0(blade_idx);
			immutable double release_r0 = r_0_nd*ac.rotors[rotor_idx].radius;
			// Release radius of the tip vortex (non-dimensional), as before:
			// r_0/16 inboard of the tip.
			immutable double release_r = 1.0 - r_0_nd/16.0;
			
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
					chunk.r_0[] = 1.5*ac.rotors[rotor_idx].blades[blade_idx].average_chord;
					chunk.r_c[] = 1.5*ac.rotors[rotor_idx].blades[blade_idx].average_chord;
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

				foreach(shed_idx, ref shed_filament; wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments[1..$]) {

					auto last_shed_filament = wake_history.history[1].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments.ptr_at_idx(shed_idx);

					foreach(c_idx, ref chunk; last_shed_filament.chunks) {

						auto global_infow = Vector!(4, Chunk)(0);

						foreach(i_rotor_idx, ref interacting_rotor; ac_state.rotor_states) {
							auto xyz_chunk = Vector!(4, Chunk)(1);

							xyz_chunk.mData[0][] = chunk.x[];
							xyz_chunk.mData[1][] = chunk.y[];
							xyz_chunk.mData[2][] = chunk.z[];

							auto xyz_tpp = interacting_rotor.inflow_model.frame.inverse_global_matrix * xyz_chunk;  //back corrected!!

							immutable local_inflow = interacting_rotor.inflow_model.induced_velocity_at(xyz_tpp);

							global_infow += interacting_rotor.inflow_model.frame.global_matrix * local_inflow;  //back corrected!!
						}

						if(ac_state.fuselage !is null) {
							global_infow += ac_state.fuselage.velocity_at(chunk.x, chunk.y, chunk.z);
						}

						immutable Chunk v_x = freestream[0] + global_infow[0][];
						immutable Chunk v_y = freestream[1] + global_infow[1][];
						immutable Chunk v_z = freestream[2] + global_infow[2][];

						shed_filament.chunks[c_idx].gamma[] = chunk.gamma[];
						shed_filament.chunks[c_idx].l_0[] = chunk.l_0[];
						shed_filament.chunks[c_idx].phi[] = chunk.phi[];
						shed_filament.chunks[c_idx].r_0[] = chunk.r_0[];
						shed_filament.chunks[c_idx].r_c[] = chunk.r_c[];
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

					shed_filament.chunks[$-1].r_c[$-1] = 1.5*ac.rotors[rotor_idx].blades[blade_idx].average_chord;
					shed_filament.chunks[$-1].phi[$-1] = 0;
				}

			} else {
				foreach(shed_idx, ref shed_filament; wake_history.history[0].rotor_wakes[rotor_idx].shed_vortices[blade_idx].shed_filaments) {

					foreach(c_idx, ref chunk; shed_filament.chunks) {

						auto global_infow = Vector!(4, Chunk)(0);

						foreach(i_rotor_idx, ref interacting_rotor; ac_state.rotor_states) {
							auto xyz_chunk = Vector!(4, Chunk)(1);
							xyz_chunk.mData[0][] = chunk.x[];
							xyz_chunk.mData[1][] = chunk.y[];
							xyz_chunk.mData[2][] = chunk.z[];

							auto xyz_tpp = interacting_rotor.inflow_model.frame.inverse_global_matrix * xyz_chunk; //back corrected!!

							immutable local_inflow = interacting_rotor.inflow_model.induced_velocity_at(xyz_tpp);

							global_infow += interacting_rotor.inflow_model.frame.global_matrix * local_inflow; //back corrected!!
						}

						if(ac_state.fuselage !is null) {
							global_infow += ac_state.fuselage.velocity_at(chunk.x, chunk.y, chunk.z);
						}

						immutable Chunk v_x = freestream[0] + global_infow[0][];
						immutable Chunk v_y = freestream[1] + global_infow[1][];
						immutable Chunk v_z = freestream[2] + global_infow[2][];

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
				}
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
			immutable bool centroid_release = blade_geo.near_wake.model == BoundCirculationModel.near_wake;
			auto release = trailed_wake_release(r_elements, gamma_elements, r_c, num_inboard, centroid_release);
			immutable double max_gamma = release.peak.gamma;

			// With release smoothing keep the release radii the circulation
			// gives, newest first, so that each point can later be moved to
			// their centred average (after the convection below).
			// Both angles become whole steps of the rotation, at most the
			// filament's length; a rotor that does not turn has neither.
			immutable double step_angle = abs(omega*dt);
			immutable bool turning = step_angle > 0 && std.math.isFinite(step_angle);
			immutable double filament_points = current_tip_filament.chunks.length*chunk_size;
			immutable double release_smoothing = blade_geo.near_wake.release_smoothing;
			immutable double coherence_angle = blade_geo.near_wake.coherence_angle;
			immutable size_t smoothing_points = turning && centroid_release && release_smoothing > 0
				? cast(size_t)std.math.fmin(release_smoothing/step_angle + 0.5, filament_points) : 0;
			// Half-length, in points, of the convection-velocity average below.
			immutable size_t coherence_points = turning && coherence_angle > 0
				? cast(size_t)std.math.fmin(coherence_angle/step_angle + 0.5, filament_points) : 0;
			immutable bool coherent = coherence_points > 0;
			// The history holds the radii of the steps just before this one at
			// this window, or nothing: it starts again whenever smoothing is
			// switched off or its window changes.
			auto stored = &wake_history.history[0].rotor_wakes[rotor_idx].release_history[blade_idx];
			auto stored_points = &wake_history.history[0].rotor_wakes[rotor_idx].release_history_points[blade_idx];
			if(*stored_points != smoothing_points) {
				*stored = null;
				*stored_points = smoothing_points;
			}
			if(smoothing_points > 0) {
				if((*stored).length != 1 + num_inboard) *stored = new double[][1 + num_inboard];
				foreach(k; 0..1 + num_inboard) {
					immutable double raw = k == 0 ? release.tip_r : release.inboard[k - 1].r;
					auto radii = &(*stored)[k];
					if((*radii).length < 3*smoothing_points + 1) {
						*radii = raw ~ *radii;
					} else {
						// Full: drop the oldest, in place.
						*radii = (*radii)[0..3*smoothing_points + 1];
						foreach_reverse(i; 1..(*radii).length) (*radii)[i] = (*radii)[i - 1];
						(*radii)[0] = raw;
					}
				}
			}

			// Trail the tip vortex from the (possibly deformed) blade,
			// interpolating the blade state's positions. With the near_wake
			// model it leaves from the |dGamma|-weighted centroid of the
			// outboard circulation drop, from the peak to the tip, the rule the
			// inboard trailers follow: its first moment, and so the far-wake
			// impulse, then matches the outboard loading; releasing the peak
			// circulation at the tip overstates it. The legacy model releases
			// it at 1 - r_0/16, which on an undeformed blade is the point the
			// blade frame gave before.
			immutable double[3] tip_pos = blade_state_position_at(blade_state, r_elements, centroid_release ? release.tip_r : release_r);
			current_tip_filament.chunks[0].x[0] = tip_pos[0];
			current_tip_filament.chunks[0].y[0] = tip_pos[1];
			current_tip_filament.chunks[0].z[0] = tip_pos[2];
			current_tip_filament.chunks[0].gamma[0] = max_gamma;
			current_tip_filament.chunks[0].l_0[0] = 0;
			current_tip_filament.chunks[0].r_0[0] = release_r0;
			current_tip_filament.chunks[0].r_c[0] = current_tip_filament.chunks[0].r_0[0];
			current_tip_filament.chunks[0].x_e[0] = 0;
			current_tip_filament.chunks[0].phi[0] = 0;

			// Trailers of the inboard vortex sheet: the trailed circulation
			// between the root and the circulation peak, which returns the tip
			// vortex's circulation. Their newest points are set here, like the
			// tip vortex's above, and all trailers convect together below.
			size_inboard_trailers(wake_history, rotor_idx, blade_idx, num_inboard);
			if(num_inboard > 0) {
				auto releases = release.inboard;

				double core = blade_geo.near_wake.inboard_core_radius*blade_geo.average_chord;
				if(!(core > 0)) core = current_tip_filament.chunks[0].r_0[0];

				foreach(t_idx; 0..num_inboard) {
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

			// Record where this step's points left the blade, for inflow models
			// that convect the wake by it (see InflowT.trailed_velocity_at).
			void record_release(FC)(auto ref FC chunk) {
				auto position = Vector!(4, Chunk)(1);
				position[0][] = chunk.x[0];
				position[1][] = chunk.y[0];
				position[2][] = chunk.z[0];
				immutable local = rotor.inflow_model.frame.inverse_global_matrix * position;
				chunk.release_x[0] = local[0][0]/ac.rotors[rotor_idx].radius;
				chunk.release_y[0] = local[1][0]/ac.rotors[rotor_idx].radius;
			}
			record_release(current_tip_filament.chunks[0]);
			foreach(t_idx; 0..num_inboard) {
				record_release(wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[t_idx].chunks[0]);
			}

			// Convect the trailed filaments one step, the tip vortex first: the
			// previous step's points move with the freestream and the inflow,
			// age by one point and grow their cores.
			foreach(trailer_idx; 0..1 + num_inboard) {
				auto current_chunks = trailer_idx == 0
					? &current_tip_filament.chunks
					: &wake_history.history[0].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[trailer_idx - 1].chunks;
				auto previous_chunks = trailer_idx == 0
					? &wake_history.history[1].rotor_wakes[rotor_idx].tip_vortices[blade_idx].chunks
					: &wake_history.history[1].rotor_wakes[rotor_idx].inboard_trailers[blade_idx].trailing_filaments[trailer_idx - 1].chunks;
				// With a coherence angle the velocities of the whole filament are
				// found first (pass 0) and averaged along it before any point moves
				// (pass 1); without one there is a single pass, as before. The
				// buffers are kept from step to step.
				static double[][3] raw_velocity, filament_velocity;
				if(coherent) foreach(k; 0..3) {
					raw_velocity[k].length = (*previous_chunks).length*chunk_size;
					filament_velocity[k].length = (*previous_chunks).length*chunk_size;
				}
				foreach(pass; 0..(coherent ? 2 : 1))
				foreach(c_idx, ref chunk; (*previous_chunks)) {

					auto global_infow = Vector!(4, Chunk)(0);

					if(coherent && pass == 1) {
						foreach(k; 0..3) global_infow[k][] = filament_velocity[k][c_idx*chunk_size..(c_idx + 1)*chunk_size];
					} else {
					foreach(i_rotor_idx, ref interacting_rotor; ac_state.rotor_states) {
						if((i_rotor_idx == 0) && (rotor_idx == 1) && wake_history.hybrid) {
						 	auto wake_velocities = wake_history.history[1].compute_wake_induced_velocities(chunk.x, chunk.y, chunk.z, ac_state, i_rotor_idx, blade_idx, 0, true, false, false, false);
							global_infow[0][] += wake_velocities.v_x[];
							global_infow[1][] += wake_velocities.v_y[];
							global_infow[2][] += wake_velocities.v_z[];
						} else {
							auto xyz_chunk = Vector!(4, Chunk)(1);

							xyz_chunk.mData[0][] = chunk.x[];
							xyz_chunk.mData[1][] = chunk.y[];
							xyz_chunk.mData[2][] = chunk.z[];

							auto xyz_tpp = interacting_rotor.inflow_model.frame.inverse_global_matrix * xyz_chunk; //back corrected!!

							Vector!(4, Chunk) local_inflow;
							if(i_rotor_idx == rotor_idx) {
								TrailedPoints points = { x: chunk.release_x, y: chunk.release_y, tip_vortex: trailer_idx == 0 };
								foreach(p_idx; 0..chunk_size) {
									points.age[p_idx] = (c_idx*chunk_size + p_idx)*dt*omega;
								}
								local_inflow = interacting_rotor.inflow_model.trailed_velocity_at(xyz_tpp, points);
							} else {
								local_inflow = interacting_rotor.inflow_model.induced_velocity_at(xyz_tpp);
							}

							global_infow += interacting_rotor.inflow_model.frame.global_matrix * local_inflow; //back corrected!!
						}
					}

					foreach(wing_idx, ref wing_state; ac_state.wing_states) {
						auto xyz_chunk = Vector!(4, Chunk)(1.0);

						xyz_chunk.mData[0][] = chunk.x[];
						xyz_chunk.mData[1][] = chunk.y[];
						xyz_chunk.mData[2][] = chunk.z[];

						//writeln("chunk.x = ", chunk.x[]);
						//writeln("chunk.y = ", chunk.y[]);
						//writeln("chunk.z = ", chunk.z[]);

						auto xyz_tpp = wing_state.inflow_model.frame.inverse_global_matrix * xyz_chunk; //back corrected!!

						auto wing_ind_vel = wing_state.inflow_model.compute_wing_induced_vel_on_blade(xyz_tpp[0], xyz_tpp[1], xyz_tpp[2]);

						auto local_wing_inflow = Vector!(4, Chunk)(0);

						local_wing_inflow[0][] = wing_ind_vel.v_x[];
						local_wing_inflow[1][] = wing_ind_vel.v_y[];
						local_wing_inflow[2][] = wing_ind_vel.v_z[];

						//writeln("\nwing inflow on wake x = ", local_wing_inflow[0][]);
						//writeln("wing inflow on wake y = ", local_wing_inflow[1][]);
						//writeln("wing inflow on wake z = ", local_wing_inflow[2][]);

						global_infow += wing_state.inflow_model.frame.global_matrix * local_wing_inflow; //back corrected!!
					}

					if(coherent) {
						// Pass 0: keep the velocities; average them once all are in.
						foreach(k; 0..3) raw_velocity[k][c_idx*chunk_size..(c_idx + 1)*chunk_size] = global_infow[k][];
						if(c_idx + 1 == (*previous_chunks).length) {
							foreach(k; 0..3) filament_average(raw_velocity[k], filament_velocity[k], coherence_points);
						}
						continue;
					}
					}

					// The fuselage's velocity is steady and smooth: added point by
					// point, never averaged, so the filament keeps its path around
					// the body.
					if(ac_state.fuselage !is null) {
						global_infow += ac_state.fuselage.velocity_at(chunk.x, chunk.y, chunk.z);
					}

					immutable Chunk v_x = freestream[0] + global_infow[0][];
					immutable Chunk v_y = freestream[1] + global_infow[1][];
					immutable Chunk v_z = freestream[2] + global_infow[2][];

					immutable Chunk tmp_x = chunk.x[] + dt*v_x[];
					immutable Chunk tmp_y = chunk.y[] + dt*v_y[];
					immutable Chunk tmp_z = chunk.z[] + dt*v_z[];

					(*current_chunks)[c_idx].x[1..$] = tmp_x[0..$-1];
					(*current_chunks)[c_idx].y[1..$] = tmp_y[0..$-1];
					(*current_chunks)[c_idx].z[1..$] = tmp_z[0..$-1];
					(*current_chunks)[c_idx].v_z[1..$] = v_z[0..$-1];
					(*current_chunks)[c_idx].x_e[1..$] = chunk.x_e[0..$-1];
					(*current_chunks)[c_idx].gamma[1..$] = chunk.gamma[0..$-1];
					(*current_chunks)[c_idx].release_x[1..$] = chunk.release_x[0..$-1];
					(*current_chunks)[c_idx].release_y[1..$] = chunk.release_y[0..$-1];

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
						(*current_chunks)[c_idx + 1].release_x[0] = chunk.release_x[$-1];
						(*current_chunks)[c_idx + 1].release_y[0] = chunk.release_y[$-1];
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

				// Release smoothing: move the points aged smoothing_points to
				// twice that radially, in the rotor plane, a share of the way to
				// the centred average of the release radii about their own; their
				// release points move with them.
				const double[] radii_history = smoothing_points > 0
					? wake_history.history[0].rotor_wakes[rotor_idx].release_history[blade_idx][trailer_idx] : null;
				if(smoothing_points > 0 && 2*smoothing_points + 1 < (*current_chunks).length*chunk_size
					&& radii_history.length == 3*smoothing_points + 1) {
					static double[] moves;
					moves.length = smoothing_points + 1;
					release_smoothing_moves(radii_history, smoothing_points, moves);
					immutable Mat4 to_global = rotor.inflow_model.frame.global_matrix;
					foreach(a; smoothing_points..2*smoothing_points + 1) {
						static if(AC == ArrayContainer.none) auto pc = &(*current_chunks)[a/chunk_size];
						else auto pc = (*current_chunks)[a/chunk_size];
						immutable size_t lane = a%chunk_size;
						immutable double ex = pc.release_x[lane], ey = pc.release_y[lane];
						immutable double en = sqrt(ex*ex + ey*ey);
						if(!(en > 1.0e-3)) continue;
						immutable double move = moves[a - smoothing_points];
						immutable double dr = move*ac.rotors[rotor_idx].radius;
						immutable Vec4 g = to_global*Vec4(ex/en, ey/en, 0, 0);
						pc.x[lane] += dr*g[0];
						pc.y[lane] += dr*g[1];
						pc.z[lane] += dr*g[2];
						pc.release_x[lane] = ex*(en + move)/en;
						pc.release_y[lane] = ey*(en + move)/en;
					}
					// The segments on either side of the moved points take their
					// new vectors, lengths (next step's l_0) and volumes, as the
					// convection above gave the others, so the move is not taken
					// for stretching.
					foreach(i; smoothing_points - 1..2*smoothing_points + 1) {
						static if(AC == ArrayContainer.none) {
							auto seg = &(*current_chunks)[i/chunk_size];
							auto next = &(*current_chunks)[(i + 1)/chunk_size];
						} else {
							auto seg = (*current_chunks)[i/chunk_size];
							auto next = (*current_chunks)[(i + 1)/chunk_size];
						}
						immutable size_t lane = i%chunk_size, next_lane = (i + 1)%chunk_size;
						seg.dx[lane] = seg.x[lane] - next.x[next_lane];
						seg.dy[lane] = seg.y[lane] - next.y[next_lane];
						seg.dz[lane] = seg.z[lane] - next.z[next_lane];
						immutable double length = sqrt(seg.dx[lane]*seg.dx[lane] + seg.dy[lane]*seg.dy[lane] + seg.dz[lane]*seg.dz[lane]);
						next.l_0[next_lane] = length;
						seg.volume[lane] = seg.r_c[lane]*seg.r_c[lane]*length;
						if(i > 0) seg.d_volume[lane] = (*previous_chunks)[(i - 1)/chunk_size].volume[(i - 1)%chunk_size] - seg.volume[lane];
					}
				}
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
	// Positions on a straight blade are reproduced at any radius, including
	// outboard of the last element (the legacy tip-vortex release at
	// 1 - r_0/16 on a coarse grid) and are held at the first element inboard.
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
