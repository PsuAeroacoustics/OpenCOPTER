module opencopter.weissingerl;

import opencopter.aircraft;
import opencopter.config;
import opencopter.math;
import opencopter.math.blas;
import opencopter.math.inverse;
import opencopter.math.lapacke;
import opencopter.memory;
import opencopter.io;

import numd.utility;

import std.algorithm;
import std.conv;
import std.math;
import std.range;

// Nitya: CIRCULATION MODEL

/++
 +	Trailed-vortex kernel of the Weissinger-L downwash. The constant -2 pairs
 +	with the singular part of the kernel, which the "first" term of the
 +	influence matrix integrates analytically, so P is the trailer's downwash
 +	less that of a two-dimensional section.
 +
 +	trailer_length is the length of the trailer behind the bound vortex, in
 +	chords of the collocation section. The default, infinity, gives the usual
 +	semi-infinite trailer, num/den - 1. A finite trailer ending trailer_length
 +	behind the bound vortex adds the downwash of its far end,
 +	(L - num)/sqrt((L - num)^2 + A^2 (y - eta)^2) - 1, and a zero-length
 +	trailer leaves the two-dimensional section.
 +/
private auto P(double xi_y, double xi_eta, double y, double eta, double local_aspect, double trailer_length = double.infinity) {
	immutable global_divisor = 1.0/(y - eta);
	immutable numerator = xi_y - xi_eta + 0.5;
	immutable denominator = sqrt(
		(xi_y - xi_eta + 0.5)^^2.0
		+ local_aspect*local_aspect*(y - eta)^^2.0
	);
	double arg = numerator/denominator - 1;
	if(trailer_length < double.infinity) {
		immutable remaining = trailer_length - numerator;
		arg += remaining/sqrt(remaining*remaining + local_aspect*local_aspect*(y - eta)^^2.0) - 1.0;
	}

	if(abs(arg) < 1.0e-14) {
		return 0;
	} else {
		return global_divisor*arg;
	}
}

private auto R(double xi_y, double xi_eta, double xi_p_eta, double y, double eta, double local_aspect) {
	immutable numerator = xi_y - xi_eta + 0.5 + xi_p_eta*(eta - y);
	immutable denominator = (
		(xi_y - xi_eta + 0.5)^^2.0
		+ local_aspect*local_aspect*(y - eta)^^2.0
	)^^1.5;

	return numerator/denominator;
}

private double h_n(size_t m, double psi_n, double psi_v) {
	import std.algorithm : map, sum;
	import std.range : iota;
	return 2.0/(m.to!double + 1.0)*iota(1.0, m.to!double + 1).map!(mu => mu*sin(mu*psi_n)*cos(mu*psi_v)).sum;
}

private double f_n(size_t m, double psi_n, double psi_v) {
	import std.algorithm : map, sum;
	import std.range : iota;
	return 2.0/(m.to!double + 1.0)*iota(1.0, m.to!double + 1).map!(mu => sin(mu*psi_n)*sin(mu*psi_v)).sum;
}

struct WeissingerL(ArrayContainer AC) {

	private Chunk[][] influence_inv;
	/// The same inverse, row-major and unchunked, for solve().
	private double[][] influence_inv_dense;
	private size_t elements;
	private double radius;
	private double direction;

	/// Dimensional bound circulation from the last near_wake solve, root to tip.
	double[] solved_gamma;
	/// Largest |cl_table - cl_KJ| and iterations of the last near_wake solve.
	double last_residual = 0;
	/// ditto
	size_t last_iterations = 0;
	/// Scratch for the near_wake solve.
	double[] scratch_rhs, scratch_g;

	/// The model the matrix was built for.
	BoundCirculationModel model;
	/// Near-wake trailer length, as rotation in radians, the matrix was built for (near_wake model).
	double near_wake_angle;

	this(size_t _elements, ref BladeGeometryT!AC blade, double _radius, double _direction) {
		import std.stdio : writeln;
		
		elements = _elements;
		radius = _radius;
		direction = _direction;
		writeln("elements going in WL model: ", elements);
		writeln("num_chunks going in WL model: ", elements/chunk_size);

		solved_gamma = new double[elements];
		solved_gamma[] = 0;
		scratch_rhs = new double[elements];
		scratch_g = new double[elements];

		build(blade, blade.near_wake.model, blade.near_wake.angle);
	}

	/++
	 +	Rebuild the influence matrix when the model or the near-wake angle
	 +	differs from the ones it was built for. The free wake can only hand
	 +	over at whole chunks of time steps, so the blade-element solve calls
	 +	this with the angle it actually uses, which keeps the near wake
	 +	counted exactly once.
	 +/
	void ensure(BG)(auto ref BG blade, BoundCirculationModel _model, double angle) {
		if(_model != model || (_model == BoundCirculationModel.near_wake && abs(angle - near_wake_angle) > 1.0e-12)) {
			static if(is(BG : BladeGeometryT!AC*)) {
				build(*blade, _model, angle);
			} else {
				build(blade, _model, angle);
			}
		}
	}

	/// out = A^-1 rhs, where A is the influence matrix.
	void solve(const double[] rhs, double[] result) const {
		assert(rhs.length == elements && result.length == elements);
		foreach(row; 0..elements) {
			double acc = 0;
			foreach(col; 0..elements) acc += influence_inv_dense[row][col]*rhs[col];
			result[row] = acc;
		}
	}

	private void build(ref BladeGeometryT!AC blade, BoundCirculationModel _model, double angle) {
		model = _model;
		near_wake_angle = angle;
		immutable bool legacy = model == BoundCirculationModel.legacy;

		immutable chunks = elements/chunk_size;
		immutable integration_elements = elements;

		auto influence = allocate_dense(elements, elements);
		//writeln("influence matrix initialized");
		double[][] _influence_inv = allocate_dense(elements, elements);

		//writeln("defined influence_inv");

		immutable m = integration_elements;
		// The collocation stations are psi_v = v*PI/(m + 1) for v = 1 .. m, which
		// is exactly m points. Build them by integer index: a floating-point iota
		// with an upper bound of m*PI/(m + 1) excludes the last station, and its
		// element count is rounding-sensitive across architectures. On AArch64 that
		// left psi_vs/y_array one element short, so y_array[m - 1] read out of
		// bounds (NaN) and poisoned the whole influence matrix.
		immutable psi_vs = iota(1, cast(int)m + 1).map!(v => v*PI/(m + 1.0)).retro.array;
		immutable y_array = psi_vs.map!(psi_mu => cos(psi_mu)).array;
		immutable M = integration_elements.to!double - 1.0;

		// Interior stations psi_mu = k*PI/(M + 1), k = 1 .. M (the end points are
		// P0 and Pend), built by integer index as psi_vs is.
		immutable psi_mu_step = 1.0*PI/(M + 1.0);
		immutable size_t num_mu = integration_elements - 1;
		auto psi_mus = iota(0, num_mu).map!(i => psi_mu_step + psi_mu_step*i).array;

		// Quantities that depend only on the station psi_mu, evaluated once here
		// rather than for every (v, n) pair below. PI is a real, so psi_mu,
		// sin(psi_mu) and psi_n are real too; they are kept at that precision
		// rather than rounded to double.
		auto eta_mus = new double[num_mu];
		auto xi_etas = new double[num_mu];
		auto xi_p_etas = new double[num_mu];
		auto sin_psi_mus = new real[num_mu];
		foreach(mu_idx, psi_mu; psi_mus) {
			immutable eta_mu = cos(psi_mu);

			immutable eta_idx2 = y_array.countUntil!("a > b")(eta_mu);
			immutable eta_idx1 = eta_idx2 - 1;

			immutable eta_ch_idx1 = eta_idx1/chunk_size;
			immutable eta_c_idx1 = eta_idx1%chunk_size;

			immutable eta_ch_idx2 = eta_idx2/chunk_size;
			immutable eta_c_idx2 = eta_idx2%chunk_size;

			immutable true_chord_eta1 = blade.chunks[eta_ch_idx1].chord[eta_c_idx1]*radius;
			immutable x_eta1 = direction*blade.chunks[eta_ch_idx1].xi[eta_c_idx1]*radius;
			immutable xp_eta1 = blade.chunks[eta_ch_idx1].xi_p[eta_c_idx1]*radius;

			immutable true_chord_eta2 = blade.chunks[eta_ch_idx2].chord[eta_c_idx2]*radius;
			immutable x_eta2 = direction*blade.chunks[eta_ch_idx2].xi[eta_c_idx2]*radius;
			immutable xp_eta2 = blade.chunks[eta_ch_idx2].xi_p[eta_c_idx2]*radius;

			immutable d = y_array[eta_idx2] - y_array[eta_idx1];

			immutable w2 = abs(y_array[eta_idx2] - eta_mu)/d;
			immutable w1 = abs(y_array[eta_idx1] - eta_mu)/d;

			immutable x = w2*x_eta1 + w1*x_eta2;
			immutable true_chord_eta = w2*true_chord_eta1 + w1*true_chord_eta2;
			immutable xi_p_eta = w2*xp_eta1 + w1*xp_eta2;

			eta_mus[mu_idx] = eta_mu;
			xi_etas[mu_idx] = x/true_chord_eta;
			xi_p_etas[mu_idx] = xi_p_eta;
			sin_psi_mus[mu_idx] = sin(psi_mu);
		}

		// Quantities that depend only on the circulation mode n.
		auto h_n_first = new double[elements];
		auto h_n_last = new double[elements];
		auto h_n_mu = allocate_dense(elements, num_mu);
		auto f_n_mu = allocate_dense(elements, num_mu);
		foreach(n; 0..elements) {
			immutable psi_n = ((elements - n).to!double)*PI/(elements.to!double + 1.0);
			h_n_first[n] = h_n(elements, psi_n, 0);
			h_n_last[n] = h_n(elements, psi_n, PI);
			foreach(mu_idx, psi_mu; psi_mus) {
				h_n_mu[n][mu_idx] = h_n(elements, psi_n, psi_mu);
				f_n_mu[n][mu_idx] = f_n(elements, psi_n, psi_mu);
			}
		}

		auto Ps = new double[num_mu];
		auto Rs = new double[num_mu];

		foreach(ch1; 0..chunks) {
			foreach(c1; 0..chunk_size) {
				immutable v = ch1*chunk_size + c1;

				immutable y = y_array[v];

				immutable true_chord = blade.chunks[ch1].chord[c1]*radius;
				immutable xi_y = direction*blade.chunks[ch1].xi[c1]*radius/true_chord;

				immutable psi_v = psi_vs[v];

				immutable local_aspect = blade.blade_length/(2.0*true_chord);

				// Near-wake trailer length from station eta, in chords of this
				// collocation section: the arc the station sweeps in
				// near_wake_angle of rotation. Semi-infinite for legacy.
				double trailer_length(double eta) {
					if(legacy) return double.infinity;
					immutable r_eta = blade.r_c*radius + 0.5*(eta + 1.0)*blade.blade_length;
					return r_eta*near_wake_angle/true_chord;
				}

				// P and R depend on the collocation point and station, not on n.
				immutable P0_v = P(xi_y, -direction*blade.chunks[0].xi[0], y, -1.0, local_aspect, trailer_length(-1.0));
				immutable Pend_v = P(xi_y, -direction*blade.chunks[$-1].xi[$-1], y, 1.0, local_aspect, trailer_length(1.0));
				foreach(mu_idx; 0..num_mu) {
					Ps[mu_idx] = P(xi_y, xi_etas[mu_idx], y, eta_mus[mu_idx], local_aspect, trailer_length(eta_mus[mu_idx]));
					Rs[mu_idx] = R(xi_y, xi_etas[mu_idx], xi_p_etas[mu_idx], y, eta_mus[mu_idx], local_aspect);
				}

				foreach(ch2; 0..chunks) {
					foreach(c2; 0..chunk_size) {
						immutable n = ch2*chunk_size + c2;

						immutable psi_n = ((elements - n).to!double)*PI/(elements.to!double + 1.0);

						immutable first = 1.0/(elements.to!double + 1.0)*iota(1.0, elements.to!double + 1.0).map!(mu => mu*sin(mu*psi_n)*sin(mu*psi_v)/sin(psi_v)).sum;

						immutable P0 = P0_v*h_n_first[n];
						immutable Pend = Pend_v*h_n_last[n];

						immutable Psum = iota(num_mu).map!(i => Ps[i]*h_n_mu[n][i]).sum;
						immutable second = 1.0/(4.0*(M + 1.0))*(
							0.5*(P0 + Pend) + Psum //tehehehehehe
						);

						immutable Rsum = iota(num_mu).map!(i => Rs[i]*f_n_mu[n][i]*sin_psi_mus[i]).sum;
						immutable third = 1.0/(4.0*(M + 1.0))*local_aspect*local_aspect*Rsum;

						// The bracket is the downwash angle per unit
						// circulation normalised by (blade_length/2)*U, so a
						// long blade tends to the 2 pi section. The legacy
						// model's 0.5 doubles the circulation; it is kept only
						// to reproduce earlier results.
						influence[v][n] = (legacy ? 0.5 : 1.0)*(first - second + third);
					}
				}
			}
		}

		invert_checked(_influence_inv, influence, "Weissinger-L influence matrix");

		influence_inv = allocate_dense_chunk_aliased(elements, elements);
		influence_inv_dense = new double[][](elements, elements);
		foreach(r; 0..elements) {
			influence_inv_dense[r][] = _influence_inv[r][0..elements];
		}

		foreach(r; 0..elements) {
			foreach(ch; 0..chunks) {
				influence_inv[r][ch][] = _influence_inv[r][ch*chunk_size..ch*chunk_size+chunk_size];
			}
		}
		
		//writeln("calculated influence_inv matrix");
	}

	Chunk compute_bound_circulation_band(BS)(auto ref BS blade_state, size_t chunk_idx, double direction_multiplier, Chunk Cl_alpha, Chunk alpha_zero) {
		Chunk gamma = 0;
		import std.stdio : writeln;


		foreach(c1; 0..chunk_size) {
			immutable r = chunk_idx*chunk_size + c1;
			foreach(ch, ref inf; influence_inv[r]) {
				Chunk tmp = inf[]*sin(blade_state.chunks[ch].aoa)[];
				
				gamma[c1] += tmp.sum;
			}

			gamma[c1] *= sgn(direction_multiplier);
		}
		return gamma;
	}
}

version(unittest) {
	// Mid-span and near-tip cl/(2 pi alpha) of a straight blade at a uniform
	// angle, for a given aspect ratio blade_length/chord and model.
	private double[2] wl_uniform_alpha(double aspect_ratio, BoundCirculationModel model, double angle) {
		import std.math : PI;
		enum size_t N = 48;
		immutable double R = 2.0, r_c = 0.22;
		immutable double c = R*(1.0 - r_c)/aspect_ratio/R;
		auto blade = BladeGeometryT!(ArrayContainer.none)(N, 0.0, c, null, r_c);
		blade.blade_length = R*(1.0 - r_c);
		blade.near_wake.model = model;
		blade.near_wake.angle = angle;
		foreach(ref ch; blade.chunks) { ch.chord[] = c; ch.xi[] = 0; ch.xi_p[] = 0; ch.twist[] = 0; }
		auto wl = WeissingerL!(ArrayContainer.none)(N, blade, R, 1.0);
		immutable alpha = 0.05;
		auto rhs = new double[N];
		auto g = new double[N];
		rhs[] = alpha;
		wl.solve(rhs, g);
		immutable scale = blade.blade_length/(c*R)/(2.0*PI*alpha);
		return [g[N/2]*scale, g[N - 3]*scale];
	}
}

unittest {
	import std.math : PI, isClose;

	// The legacy model reproduces the original matrix, twice the lifting-line value.
	immutable legacy = wl_uniform_alpha(12.87, BoundCirculationModel.legacy, double.infinity);
	assert(isClose(legacy[0], 1.8075, 1.0e-3), "legacy mid-span");

	// With semi-infinite trailers the near_wake matrix is the textbook
	// Weissinger-L: below the 2D value, tending to it as the blade gets long.
	immutable ar13 = wl_uniform_alpha(12.87, BoundCirculationModel.near_wake, double.infinity);
	// (48 elements resolve the bound vortex for aspect ratios up to about 15.)
	immutable ar6 = wl_uniform_alpha(6.0, BoundCirculationModel.near_wake, double.infinity);
	assert(isClose(ar13[0], 0.9037, 1.0e-3), "near_wake mid-span, AR 12.9");
	assert(ar6[0] < ar13[0] && ar13[0] < 1.0, "approaches 2D from below as the blade gets longer");
	assert(ar13[1] < ar13[0], "lift falls off toward the tip");

	// Shorter trailers induce less, so lift rises toward the 2D value.
	immutable nw40 = wl_uniform_alpha(12.87, BoundCirculationModel.near_wake, 40.0*PI/180.0);
	immutable nw0 = wl_uniform_alpha(12.87, BoundCirculationModel.near_wake, 1.0e-9);
	assert(nw40[0] > ar13[0] && nw40[1] > ar13[1], "a truncated near wake induces less");
	// A vanishing near wake recovers the 2D section away from the ends. The
	// Multhopp sine series always takes the circulation to zero at the blade
	// ends, so the tip stays loaded only as much as its trailers allow.
	assert(isClose(nw0[0], 1.0, 2.0e-2), "no near wake is two-dimensional at mid-span");
	assert(isClose(nw40[1], ar13[1], 5.0e-2), "the tip is set by the trailers nearest the blade");
}
