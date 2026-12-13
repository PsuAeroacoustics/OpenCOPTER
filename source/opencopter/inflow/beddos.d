module opencopter.inflow.beddos;

import opencopter.aircraft;
import opencopter.inflow;
import opencopter.math;
import opencopter.memory;
import opencopter.wake;

import std.array;
import std.algorithm;
import std.math;
import std.range;

private auto inflow_at_impl(BI, C)(BI bi, auto ref C x, auto ref C y) {
	version(LDC) pragma(inline, true);
	static import std.math;
	import std.math : PI;

	Chunk inflow;
	
	immutable Chunk y_abs = abs(y);

	immutable Chunk x_minus_y_cube = -x[] - y_abs[]*y_abs[]*y_abs[];

	inflow[] = bi.k0 + bi.kx*x_minus_y_cube[] + bi.ky*y[];
	inflow[] *= bi.ffi;

	return inflow;
}

class BeddosInflow(ArrayContainer AC = ArrayContainer.none) {

	double ffi;
	private double kx;
	private double ky;
	private double k0;
	private double xi;

	this() {
	}

	@nogc double get_average_inflow() {
		return ffi;
	}

	void update(double C_T, ref RotorInputStateT!AC rotor, ref RotorStateT!AC rotor_state, double advance_ratio, double axial_advance_ratio, double dt) {
		update_impl(C_T, rotor, rotor_state, advance_ratio, axial_advance_ratio, dt);
	}

	void update(double C_T, RotorInputStateT!AC* rotor, RotorStateT!AC* rotor_state, double advance_ratio, double axial_advance_ratio, double dt) {
		update_impl(C_T, rotor, rotor_state, advance_ratio, axial_advance_ratio, dt);
	}

	private void update_impl(RIS, RS)(double C_T, auto ref RIS rotor, auto ref RS rotor_state, double advance_ratio, double axial_advance_ratio, double dt)
		if(is_rotor_input_state!RIS)
	{
		import std.stdio : writeln;

		static import std.math;
		import std.math : sqrt, PI;
		import std.numeric : findRoot;

		// Momentum theory, lambda_i = C_T/(2 sqrt(mu^2 + (lambda_c + lambda_i)^2)),
		// with the thrust's sign: a rotor with negative thrust (a shaft
		// tilted aft at high advance ratio, or the first step of a run)
		// drives its inflow up through the disk.
		immutable double half_C_T = 0.5*C_T;

		double forward_flight_inflow(double _ffi) {
			
			auto axial_plus_ffi = axial_advance_ratio + _ffi;
			auto ret = _ffi - half_C_T/(sqrt(advance_ratio*advance_ratio + axial_plus_ffi*axial_plus_ffi));
			
			return ret;
		}

		ffi = findRoot(&forward_flight_inflow, -0.7, 0.7);

		xi = atan2(advance_ratio, (axial_advance_ratio + ffi));

		kx = xi/2;
		k0 = 1.0 + 8.0*kx/(PI*15.0);
		ky = 0;
	}

	@nogc double wake_skew() {
		return xi;
	}
	
	@nogc Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z, immutable Chunk x_e, double angle_of_attack) {

		Chunk inflow = this.inflow_at_impl(x, y)[];
		
		foreach(c_idx; 0..Chunk.length) {
			if(abs(y[c_idx]) > 1.01 || x[c_idx] > 1.0) {
				inflow[c_idx] = 0;
			} else if((abs(x[c_idx]) > x_e[c_idx])) {
				immutable y_abs = abs(y[c_idx]);

				immutable y_cube = y_abs*y_abs*y_abs;

				inflow[c_idx] = k0 - kx*y_cube + ky*y[c_idx];
				inflow[c_idx] *= ffi;
			}
		}

		return inflow;		
	}

	@nogc Chunk inflow_at(immutable Chunk r, immutable double cos_azimuth, immutable double sin_azimuth) {
		static import std.math;
		import std.math : PI;
	
		immutable Chunk x = r[]*cos_azimuth;
		immutable Chunk y = r[]*sin_azimuth;
		return this.inflow_at_impl(x, y);
	}
}

unittest {
	import std.math : isFinite, abs, sqrt, sgn;
	// Momentum inflow with the thrust's sign: a negative thrust gives an
	// up-going inflow of the same size as the down-going one of the same
	// positive thrust, where it was NaN (the square root of C_T/2).
	RotorInputStateT!(ArrayContainer.none) input;
	RotorStateT!(ArrayContainer.none) state;
	immutable double mu = 0.455, mu_z = 0.0;
	double[2] ffi;
	foreach(i, C_T; [0.004, -0.004]) {
		auto inflow = new BeddosInflow!(ArrayContainer.none)();
		inflow.update(C_T, input, state, mu, mu_z, 1.0e-3);
		assert(isFinite(inflow.get_average_inflow()));
		assert(sgn(inflow.get_average_inflow()) == sgn(C_T));
		// It satisfies lambda_i = C_T/(2 sqrt(mu^2 + (mu_z + lambda_i)^2)).
		immutable double l = inflow.get_average_inflow();
		assert(abs(l - 0.5*C_T/sqrt(mu*mu + (mu_z + l)^^2)) < 1.0e-9);
		ffi[i] = l;
	}
	assert(abs(ffi[0] + ffi[1]) < 1.0e-9);
}
