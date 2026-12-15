module opencopter.airfoilmodels;

public import opencopter.airfoilmodels.aerodas;
public import opencopter.airfoilmodels.c81;
public import opencopter.airfoilmodels.compressibility;
public import opencopter.airfoilmodels.neuralfoil;
public import opencopter.airfoilmodels.thinaf;

import opencopter.config;
import opencopter.memory;

import std.exception;

/++
 +	Section flow conditions besides the angle of attack, for one element.
 +
 +	A NaN Reynolds number means "unknown": models that depend on it fall back to
 +	their own reference Reynolds number.
 +/
struct FlowConditions {
	double mach = 0.0;
	double reynolds = double.nan;
	/// Effective-Mach decrement from transonic tip relief. It acts on drag
	/// only: the compressible drag-divergence model and a C81 deck's drag
	/// lookup read it.
	double tip_relief_dmach = 0.0;
}

/++
 +	Chunked form of FlowConditions.
 +/
struct ChunkFlowConditions {
	Chunk mach = 0.0;
	Chunk reynolds = double.nan;
	Chunk tip_relief_dmach = 0.0;

	FlowConditions opIndex(size_t i) const {
		return FlowConditions(mach[i], reynolds[i], tip_relief_dmach[i]);
	}
}

class AirfoilModel {
    Chunk get_Cl(Chunk alpha_query, Chunk mach_query) { assert(0); }
    Chunk get_Cd(Chunk alpha_query, Chunk mach_query) { assert(0); }
    double get_Cl(double alpha_query, double mach_query) { assert(0); }
    double get_Cd(double alpha_query, double mach_query) { assert(0); }

    // Quarter-chord moment coefficient. Models without moment data give zero.
    Chunk get_Cm(Chunk alpha_query, Chunk mach_query) { Chunk C_m = 0.0; return C_m; }
    double get_Cm(double alpha_query, double mach_query) { return 0.0; }
    double lift_curve_slope() { assert(0); }
    double zero_lift_aoa() { assert(0); }

	// Queries with the full section conditions. The defaults forward to the
	// (alpha, Mach) overloads, so models that ignore Reynolds number and tip
	// relief need not override them. They carry distinct names so that a
	// subclass overriding only the overloads above does not hide them.

	Chunk get_Cl_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		return get_Cl(alpha_query, conditions.mach);
	}

	Chunk get_Cd_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		return get_Cd(alpha_query, conditions.mach);
	}

	double get_Cl_at(double alpha_query, FlowConditions conditions) {
		return get_Cl(alpha_query, conditions.mach);
	}

	double get_Cd_at(double alpha_query, FlowConditions conditions) {
		return get_Cd(alpha_query, conditions.mach);
	}

	Chunk get_Cm_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		return get_Cm(alpha_query, conditions.mach);
	}

	double get_Cm_at(double alpha_query, FlowConditions conditions) {
		return get_Cm(alpha_query, conditions.mach);
	}

	/++
	 +	Lift, drag and moment together under the section conditions. The
	 +	default asks for each in turn; a model that computes all three at
	 +	once (NeuralFoil's table) overrides it to look them up once.
	 +/
	AirfoilState get_coefficients_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		AirfoilState state;
		state.C_l = get_Cl_at(alpha_query, conditions);
		state.C_d = get_Cd_at(alpha_query, conditions);
		state.C_m = get_Cm_at(alpha_query, conditions);
		return state;
	}

	/++
	 +	The section's linear lift-curve slope at a given Mach number. The default
	 +	is Mach-independent; CompressibleAirfoil includes the Prandtl-Glauert
	 +	factor. Note that the blade-element solution does not use it: the
	 +	Weissinger-L circulation carries its own 2 pi, and lift_curve_slope()
	 +	converts the circulation back to an effective angle.
	 +/
	double lift_curve_slope_at(double mach) {
		return lift_curve_slope();
	}

	/++
	 +	True when the model's data already carries its Mach dependence (a C81
	 +	deck), so a Prandtl-Glauert correction must not be layered on top.
	 +/
	bool embeds_compressibility() {
		return false;
	}
    //Chunk get_Cl(Chunk alpha_query, Chunk mach_query);
    //Chunk get_Cd(Chunk alpha_query, Chunk mach_query);
    //Chunk get_Cm(Chunk alpha_query, Chunk mach_query);
    //double get_Cl(double alpha_query, double mach_query);
    //double get_Cd(double alpha_query, double mach_query);
    //double get_Cm(double alpha_query, double mach_query);
}

struct AirfoilState {
    Chunk C_l;
    Chunk C_d;
    Chunk C_m;
}

unittest {
    import std.conv : to;
    import std.stdio : writeln;
    import std.math : PI;

    writeln("hello");
    class DummyAF: AirfoilModel {
        string name;
        this(string _name) {
            name = _name;
        }

        override double lift_curve_slope() {
            return 2.0*PI;
        }

        override double zero_lift_aoa() {
            return 0;
        }

        override Chunk get_Cl(Chunk alpha_query, Chunk mach_query) {
            Chunk c;
            return c;
        }

        override Chunk get_Cd(Chunk alpha_query, Chunk mach_query) {
            Chunk c;
            return c;
        }


        override double get_Cl(double alpha_query, double mach_query) {
            return 0.0;
        }

        override double get_Cd(double alpha_query, double mach_query) {
            return 0.0;
        }

    }

    AirfoilModel af1 = new DummyAF("af1");
    AirfoilModel af2 = new DummyAF("af2");
    AirfoilModel af3 = new DummyAF("af3");
    AirfoilModel af4 = new DummyAF("af4");

    auto af_models = [af1, af2, af3, af4];

    size_t[2][] extents = [
        [0, 6],
        [7, 22],
        [23, 26],
        [27,31]
    ];

    auto blade_af = new BladeAirfoil(af_models, extents);

    writeln("blade_af.airfoil_models.length: ", blade_af.airfoil_models.length);
    foreach(blade_af_models; blade_af.airfoil_models) {
        writeln("blade_af_models.length: ", blade_af_models.length);
        foreach(af_model; blade_af_models) {
            writeln("af_model.name: ", af_model.to!DummyAF.name);
        }
        writeln;
    }
}

/// How the flow along the span acts on a blade section (see BladeAirfoil.yawed_flow).
enum YawedFlow { off, friction, full }

class BladeAirfoil {
    alias AirfoilModels = AirfoilModel[];
    AirfoilModels[] airfoil_models;

    this(AirfoilModel[] af_models, size_t[2][] extents) {
        import std.stdio : writeln;
        import std.conv : to;
        enforce(af_models.length == extents.length, "The supplied number of airfoil models should be the same number of supplied extents.");
        enforce(extents.length > 0, "At least one airfoil extent is required.");

        // The loop below indexes airfoil_models by an absolute element index
        // divided by chunk_size, while the array is sized from the total span.
        // That only lines up if the extents start at 0 and cover whole chunks;
        // otherwise the array comes out too short and the appends run past its
        // end, which is silent memory corruption in a release build.
        enforce(extents[0][0] == 0,
            "Airfoil extents must start at element 0, not "~extents[0][0].to!string~".");

       /// writeln("extents[$-1][1]: ",extents[$-1][1]);
        //writeln("extents[0][0] + 1: ", extents[0][0] + 1);
        immutable size_t num_elements = extents[$-1][1] - extents[0][0] + 1;
        enforce(num_elements > 0 && num_elements%chunk_size == 0,
            "Airfoil extents must cover a whole number of chunks (a multiple of "~chunk_size.to!string
            ~" elements), but ["~extents[0][0].to!string~", "~extents[$-1][1].to!string~"] covers "
            ~num_elements.to!string~".");

        immutable size_t num_chunks = num_elements/chunk_size;

        airfoil_models = new AirfoilModels[num_chunks];

        //debug writeln("num_chunks: ", num_chunks);

        foreach(e_idx, extent; extents) {
            //debug writeln("extent: ", extent);
            foreach(c_idx; (e_idx != 0 ? extent[0] - 1 : extent[0])..(e_idx != extents.length - 1 ? extent[1] : extent[1] + 1)) {
                //debug writeln("c_idx: ", c_idx);
                immutable chunk_idx = c_idx/chunk_size;

                //debug writeln("chunk_idx: ", chunk_idx);

                airfoil_models[chunk_idx] ~= af_models[e_idx];

            }
        }
    }

    /++
     +	One coefficient query over a chunk: a single model for the whole chunk,
     +	or the model of each element where a chunk spans an airfoil boundary.
     +/
    private Chunk query(string method)(size_t chunk_idx, Chunk aoa, ref const ChunkFlowConditions conditions) {
        Chunk result;
        auto chunk_models = airfoil_models[chunk_idx];
        if(chunk_models.length == 1) {
            result[] = mixin("chunk_models[0]."~method~"(aoa, conditions)")[];
        } else {
            foreach(c_idx; 0..chunk_size) {
                result[c_idx] = mixin("chunk_models[c_idx]."~method~"(aoa[c_idx], conditions[c_idx])");
            }
        }
        return result;
    }

    /// Coefficients at the given Mach number alone: reference Reynolds number, no tip relief.
    AirfoilState compute_coeffiecients(size_t chunk_idx, Chunk aoa, Chunk mach) {
        ChunkFlowConditions conditions;
        conditions.mach = mach;
        return compute_coefficients(chunk_idx, aoa, conditions);
    }

    /++
     +	Coefficients under the full section conditions (Mach, Reynolds number,
     +	tip relief). For models that ignore Reynolds number and tip relief this
     +	gives the same values as the (aoa, mach) overload.
     +/
    AirfoilState compute_coefficients(size_t chunk_idx, Chunk aoa, ref const ChunkFlowConditions conditions) {
        auto chunk_models = airfoil_models[chunk_idx];
        if(chunk_models.length == 1) {
            return chunk_models[0].get_coefficients_at(aoa, conditions);
        }
        AirfoilState state;
        state.C_l = query!"get_Cl_at"(chunk_idx, aoa, conditions);
        state.C_d = query!"get_Cd_at"(chunk_idx, aoa, conditions);
        state.C_m = query!"get_Cm_at"(chunk_idx, aoa, conditions);
        return state;
    }

    /// Lift coefficient alone under the section conditions.
    Chunk compute_lift(size_t chunk_idx, Chunk aoa, ref const ChunkFlowConditions conditions) {
        return query!"get_Cl_at"(chunk_idx, aoa, conditions);
    }

    /++
     +	Drag coefficient at the zero-lift angle under the section conditions:
     +	the friction coefficient of yawed flow. Only drag is evaluated.
     +/
    Chunk zero_lift_drag(size_t chunk_idx, ref const ChunkFlowConditions conditions) {
        return query!"get_Cd_at"(chunk_idx, zero_lift_aoa(chunk_idx), conditions);
    }

    Chunk lift_curve_slope(size_t chunk_idx) {
        Chunk Cl_alpha;
        auto chunk_models = airfoil_models[chunk_idx];
        if(chunk_models.length == 1) {
            Cl_alpha[] = chunk_models[0].lift_curve_slope();
        } else {
            foreach(c_idx; 0..chunk_size) {
                Cl_alpha[c_idx] = chunk_models[c_idx].lift_curve_slope();
            }
        }

        return Cl_alpha;
    }

    /++
     +	Transonic tip relief: an effective-Mach decrement for drag that ramps
     +	linearly from zero, `chords` local chords inboard of the tip, to `dmach`
     +	at the tip. The drag-divergence correction and a C81 deck's drag lookup
     +	use it; lift is unaffected. Zero dmach (the default) disables it.
     +/
    TipRelief tip_relief;

    /++
     +	Yawed flow: how the flow along the span acts on the section, which the
     +	tables, for flow normal to the span, leave out. Lift and the table drag
     +	come from the flow normal to the span (the independence principle) in
     +	all of them.
     +
     +	off: no spanwise force.
     +	friction: skin friction acts along the whole in-plane velocity, with
     +	the zero-lift drag coefficient as its friction coefficient. It adds a
     +	spanwise drag and raises the chordwise drag to the whole speed.
     +	full: the whole section drag acts along the whole in-plane velocity,
     +	the chordwise part unchanged, which adds a spanwise drag D u_r/U_n.
     +/
    YawedFlow yawed_flow = YawedFlow.off;


    /++
     +	Tip-relief Mach decrement for each element of a chunk.
     +
     +	Params:
     +		r = Radial station over rotor radius.
     +		chord = Local chord over rotor radius.
     +/
    Chunk tip_relief_dmach(Chunk r, Chunk chord) const {
        Chunk dmach;
        foreach(c_idx; 0..chunk_size) {
            dmach[c_idx] = tip_relief.dmach_at(r[c_idx], chord[c_idx]);
        }
        return dmach;
    }

    Chunk zero_lift_aoa(size_t chunk_idx) {
        Chunk Cl_alpha;
        auto chunk_models = airfoil_models[chunk_idx];
        if(chunk_models.length == 1) {
            Cl_alpha[] = chunk_models[0].zero_lift_aoa();
        } else {
            foreach(c_idx; 0..chunk_size) {
                Cl_alpha[c_idx] = chunk_models[c_idx].zero_lift_aoa();
            }
        }

        return Cl_alpha;
    }
}
