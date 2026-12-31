module opencopter.airfoilmodels.thinaf;

import opencopter.airfoilmodels;
import opencopter.config : chunk_size;
import opencopter.math : wrap_angle;
import opencopter.memory;


import std.math;

/// A thin airfoil's lift, 2 pi (alpha - alpha_0), and no drag. Past 90 deg the
/// air meets the trailing edge first: the angle is then from the reversed chord,
/// and the zero-lift angle changes sign.
class ThinAirfoil: AirfoilModel {

	double C_l_alpha_0;

	this(double _C_l_alpha_0) {
		C_l_alpha_0 = _C_l_alpha_0;
	}

    override double lift_curve_slope() {
        return 2.0*PI;
    }

    override double zero_lift_aoa() {
        return C_l_alpha_0;
    }

    override Chunk get_Cl(Chunk alpha_query, Chunk mach_query) {
        Chunk C_l;
        foreach(i; 0..chunk_size) C_l[i] = get_Cl(alpha_query[i], mach_query[i]);
        return C_l;
    }

    override Chunk get_Cd(Chunk alpha_query, Chunk mach_query) {
        Chunk C_d = 0.0;
        return C_d;
    }

    override double get_Cl(double alpha_query, double mach_query) {
        immutable double alpha = wrap_angle(alpha_query);
        if(abs(alpha) > 0.5*PI) return 2.0*PI*(alpha - copysign(PI, alpha) + C_l_alpha_0);
        return 2.0*PI*(alpha - C_l_alpha_0);
    }

    override double get_Cd(double alpha_query, double mach_query) {
        return 0.0;
    }
}

unittest {
	// The scalar overload, which BladeAirfoil's per-element path calls, gives
	// Cl = 2 pi (alpha - alpha_0) like the chunk overload.
	auto airfoil = new ThinAirfoil(0.0401);
	assert(isClose(airfoil.get_Cl(0.1, 0.3), 2.0*PI*(0.1 - 0.0401)));
	// Reversed, 0.1 rad off the chord either way.
	assert(isClose(airfoil.get_Cl(PI + 0.1, 0.3), 2.0*PI*(0.1 + 0.0401)));
	assert(isClose(airfoil.get_Cl(PI - 0.1, 0.3), 2.0*PI*(-0.1 + 0.0401)));
}
