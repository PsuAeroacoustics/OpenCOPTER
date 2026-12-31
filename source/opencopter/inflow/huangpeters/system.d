module opencopter.inflow.huangpeters.system;

import opencopter.aircraft;
import opencopter.config;
import opencopter.inflow;
import opencopter.inflow.huangpeters;
import opencopter.inflow.huangpeters.iteration;
import opencopter.inflow.huangpeters.linearfield;
import opencopter.inflow.huangpeters.math;
import opencopter.inflow.huangpeters.streamtube;
import opencopter.inflow.huangpeters.velocities;
import opencopter.math;
import opencopter.math.blas;
import opencopter.math.lapacke;
import opencopter.memory;
import opencopter.wake;

import numd.linearalgebra.matrix;
import numd.utility : linspace;

import std.array;
import std.algorithm;
import std.complex;
import std.conv;
import std.math;
import std.range;
import std.stdio;
import std.typecons;

/// The mass flow parameters (Peters and He, J. AHS 36(3), 1991, eqs. 33-35) from the in-plane advance
/// ratio mu, the freestream's through-flow lambda_f (positive down through the
/// disk, as the wake skew angle takes it) and the mean inflow lambda_m:
/// V_T = sqrt(mu^2 + (lambda_f + lambda_m)^2) for the mean state and
/// V = (mu^2 + (lambda_f + lambda_m)(lambda_f + 2 lambda_m))/V_T for the
/// others. They keep the sign of the flow through the disk: the momentum
/// relation they come from holds in the windmill state as written.
@nogc Tuple!(double, "V_T", double, "V") mass_flow_parameters(double mu, double lambda_f, double lambda_m) {
	immutable double through_flow = lambda_f + lambda_m;
	immutable double V_T = sqrt(mu*mu + through_flow*through_flow);
	// No flow at all; hover's limit.
	if(V_T == 0) return typeof(return)(0.0, abs(lambda_m));
	return typeof(return)(V_T, (mu*mu + through_flow*(lambda_f + 2.0*lambda_m))/V_T);
}

unittest {
	// Edgewise flight with no freestream through-flow: V_T is the resultant,
	// and V tends to 2 lambda_m in hover.
	auto mf = mass_flow_parameters(0.3, 0.0, 0.02);
	assert(isClose(mf.V_T, sqrt(0.09 + 0.0004)));
	assert(isClose(mf.V, (0.09 + 0.02*0.04)/sqrt(0.09 + 0.0004)));
	mf = mass_flow_parameters(0.0, 0.0, 0.05);
	assert(isClose(mf.V_T, 0.05) && isClose(mf.V, 0.1));
	// Axial climb enters both, with no in-plane flow: momentum theory's
	// lambda_c + lambda_m and lambda_c + 2 lambda_m.
	mf = mass_flow_parameters(0.0, 0.05, 0.03);
	assert(isClose(mf.V_T, 0.08) && isClose(mf.V, 0.11));
	// The in-plane advance ratio enters as itself, whatever the through-flow
	// (it used to be scaled by the sine of the wake skew).
	mf = mass_flow_parameters(0.0, -0.05, 0.05);
	assert(mf.V_T == 0 && mf.V == 0.05);
	mf = mass_flow_parameters(0.4, -0.1, 0.01);
	assert(isClose(mf.V_T, sqrt(0.16 + 0.0081)));
	assert(isClose(mf.V, (0.16 + (-0.09)*(-0.08))/sqrt(0.16 + 0.0081)));
}

/// The floor of the wake's convection speed, in tip speeds. It only matters
/// in the first steps from rest and near the vortex ring state.
private immutable double min_convection_speed = 1.0e-3;
/// A state of the model, or of its adjoint, is of the order of the inflow
/// ratio; one as large as this has diverged.
private immutable double diverged_state = 1.0e3;

void build_vlm_matrix(ArrayContainer AC)(HuangPetersInflowT!AC infl, double advance_ratio, double axial_advance_ratio) {
	
	// No flow at all has no direction.
	if(advance_ratio != 0 || infl.average_inflow + axial_advance_ratio != 0) {
		infl.chi = atan2(advance_ratio, (infl.average_inflow + axial_advance_ratio));
		//debug writeln("advance_ratio: ", advance_ratio, " infl.average_inflow: ", infl.average_inflow, " axial_advance_ratio: ", axial_advance_ratio, " infl.chi: ", infl.chi*(180.0/PI));
	}

	// The closed-form influence coefficients (Peters and He, 1991) are for a
	// wake leaving the disk downward, tan|chi/2| <= 1. Past 90 deg (net flow
	// up through the disk) the linearised field of the same loading is the
	// mirror image in the disk plane of the field at 180 deg - chi (the
	// acceleration potential is odd in z), so the inflow on the disk is the
	// same at chi and at 180 deg - chi. Continuing X past 1 instead makes L
	// indefinite a few degrees past 90 and singular soon after, and the
	// states then grow without bound. chi keeps the true skew angle; the
	// matrices and the off-disk field use the mirrored one.
	infl.up_flow = infl.chi > 0.5*PI;
	immutable double chi_mirrored = infl.up_flow ? PI - infl.chi : infl.chi;

	infl.sin_chi = sin(chi_mirrored);
	infl.cos_chi = cos(chi_mirrored);
	infl.tan_chi = tan(chi_mirrored);

	immutable X = tan(-chi_mirrored/2.0);

	iterate_whole_matrix!(
		// odd-odd
		(r, j, m, n, row_idx, col_idx) {
			immutable l = min(r, m);
			immutable exp1 = abs(r - m);
			immutable exp2 = abs(r + m);

			if(r == 0) {
				infl.L_c[row_idx][col_idx] = X^^(m.to!double)*infl.Gamma[row_idx][col_idx];
			} else {
				infl.L_c[row_idx][col_idx] = (X^^exp1 + ((-1.0)^^l)*X^^exp2)*infl.Gamma[row_idx][col_idx];
			}
		},
		// odd-even
		(r, j, m, n, row_idx, col_idx) {
			immutable l = min(r, m);
			immutable exp1 = abs(r - m);
			immutable exp2 = abs(r + m);

			if(r == 0) {
				infl.L_c[row_idx][col_idx] = X^^(m.to!double)*infl.Gamma[row_idx][col_idx];
			} else {
				infl.L_c[row_idx][col_idx] = (X^^exp1 + ((-1.0)^^l)*X^^exp2)*infl.Gamma[row_idx][col_idx];
			}
		},
		// even-odd
		(r, j, m, n, row_idx, col_idx) {
			immutable l = min(r, m);
			immutable exp1 = abs(r - m);
			immutable exp2 = abs(r + m);

			if(r == 0) {
				infl.L_c[row_idx][col_idx] = X^^m*infl.Gamma[row_idx][col_idx];
			} else {
				infl.L_c[row_idx][col_idx] = (X^^exp1 + ((-1.0)^^l)*X^^exp2)*infl.Gamma[row_idx][col_idx];
			}
		},
		// even-even
		(r, j, m, n, row_idx, col_idx) {
			immutable l = min(r, m);
			immutable exp1 = abs(r - m);
			immutable exp2 = abs(r + m);

			if(r == 0) {
				infl.L_c[row_idx][col_idx] = X^^m*infl.Gamma[row_idx][col_idx];
			} else {
				infl.L_c[row_idx][col_idx] = (X^^exp1 + ((-1.0)^^l)*X^^exp2)*infl.Gamma[row_idx][col_idx];
			}
		}
	)(infl.Mo, infl.Me);


	iterate_whole_matrix_sin!(
		// odd-odd
		(r, j, m, n, row_idx, col_idx) {

			immutable double l = min(r, m);
			immutable double exp1 = abs(r - m);
			immutable double exp2 = abs(r + m);

			immutable gamma_col_idx = col_idx + odd_states[infl.Mo][0].length;
			immutable gamma_row_idx = row_idx + odd_states[infl.Mo][0].length;

			infl.L_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*infl.Gamma[gamma_row_idx][gamma_col_idx];
		},
		// odd-even
		(r, j, m, n, row_idx, col_idx) {
			if(r == 0) {
				infl.L_s[row_idx][col_idx] = 0;
			} else {
				immutable double l = min(r, m);
				immutable double exp1 = abs(r - m);
				immutable double exp2 = abs(r + m);

				immutable gamma_col_idx = col_idx + infl.total_odd_states + even_states[infl.Me][0].length - infl.total_odd_sin_states;
				immutable gamma_row_idx = row_idx + odd_states[infl.Mo][0].length;

				infl.L_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*infl.Gamma[gamma_row_idx][gamma_col_idx];
			}
		},
		// even-odd
		(r, j, m, n, row_idx, col_idx) {

			if(r == 0) {

			} else {
				immutable l = min(r, m);
				immutable exp1 = abs(r - m);
				immutable exp2 = abs(r + m);

				immutable gamma_col_idx = col_idx + odd_states[infl.Mo][0].length;
				immutable gamma_row_idx = row_idx + infl.total_odd_states + even_states[infl.Me][0].length - infl.total_odd_sin_states;

				infl.L_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*infl.Gamma[gamma_row_idx][gamma_col_idx];
			}
		},
		// even-even
		(r, j, m, n, row_idx, col_idx) {
			if(r == 0) {
				infl.L_s[row_idx][col_idx] = 0;
			} else {
				immutable l = min(r, m);
				immutable exp1 = abs(r - m);
				immutable exp2 = abs(r + m);

				immutable gamma_col_idx = col_idx + infl.total_odd_states + even_states[infl.Me][0].length - infl.total_odd_sin_states;
				immutable gamma_row_idx = row_idx + infl.total_odd_states + even_states[infl.Me][0].length - infl.total_odd_sin_states;

				infl.L_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*infl.Gamma[gamma_row_idx][gamma_col_idx];
			}
		}
	)(infl.Mo, infl.Me);

	foreach(r_idx, ref L_c_row; infl.L_c) {
		infl.L_c_inv[r_idx][] = L_c_row[];
	}

	foreach(r_idx, ref L_s_row; infl.L_s) {
		infl.L_s_inv[r_idx][] = L_s_row[];
	}

	// Invert L_c matrix
	int info = 0;
	info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, infl.total_states, infl.total_states, infl.L_c_inv[0].ptr, infl.total_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert L_c matrix");
	info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, infl.total_states, infl.L_c_inv[0].ptr, infl.total_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert L_c matrix");

	info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, infl.total_sin_states, infl.total_sin_states, infl.L_s_inv[0].ptr, infl.total_sin_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert L_s matrix");
	info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, infl.total_sin_states, infl.L_s_inv[0].ptr, infl.total_sin_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert L_s matrix");

	// Multiply L_c_inv*M_c
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_states, infl.total_states, infl.total_states, 1.0, infl.L_c_inv[0].ptr, infl.total_states, infl.M_c[0].ptr, infl.total_states, 0.0, infl.VLM_c[0].ptr, infl.total_states);

	// Multiply L_s_inv*M_s
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, infl.total_sin_states, 1.0, infl.L_s_inv[0].ptr, infl.total_sin_states, infl.M_s[0].ptr, infl.total_sin_states, 0.0, infl.VLM_s[0].ptr, infl.total_sin_states);

	

	immutable mass_flow = mass_flow_parameters(advance_ratio, axial_advance_ratio, infl.average_inflow);
	immutable double Vt = mass_flow.V_T;
	immutable double V = mass_flow.V;

	// Perturbations of the inflow are convected at V, the mass flow of the
	// model's states (V = d(lambda V_T)/d(lambda), so of the mean state too).
	infl.V_T = Vt;
	infl.V = V;
	infl.convection_speed = fmax(V, min_convection_speed);

	infl.LM_c_scratch[] = infl.VLM_c[0][];// * alpha[];

	// L^-1 M before the mass flow multiplies it, for the adjoint, which must
	// not divide by V or V_T: either is zero in still air.
	foreach(r_idx, ref row; infl.VLM_c) {
		infl.LM_c[r_idx][] = row[];
	}
	foreach(r_idx, ref row; infl.VLM_s) {
		infl.LM_s[r_idx][] = row[];
	}

	// Build the non linearity matrix
	infl.VLM_c[0][] *= Vt;

	foreach(idx, ref vlm; infl.VLM_c[1..$]) {
		vlm[] *= V;
	}

	foreach(idx, ref vlm; infl.VLM_s[0..$]) {
		vlm[] *= V;
	}

	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_states, infl.total_states, infl.total_states, 1.0, infl.M_c_inv[0].ptr, infl.total_states, infl.L_c[0].ptr, infl.total_states, 0.0, infl.VLM_c_inv[0].ptr, infl.total_states);
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, infl.total_sin_states, 1.0, infl.M_s_inv[0].ptr, infl.total_sin_states, infl.L_s[0].ptr, infl.total_sin_states, 0.0, infl.VLM_s_inv[0].ptr, infl.total_sin_states);

	foreach(idx, ref vlM_c_inv; infl.VLM_c_inv) {
		vlM_c_inv[0] *= 1.0/Vt;
		vlM_c_inv[1..$] *= 1.0/V;
	}

	foreach(idx, ref vlM_s_inv; infl.VLM_s_inv) {
		vlM_s_inv[0..$] *= 1.0/V;
	}

	foreach(idx, ref vlM_c_inv; infl.VLM_c_inv) {
		vlM_c_inv[] *= infl.adjoint_mat[];
	}

	foreach(idx, ref vlM_s_inv; infl.VLM_s_inv) {
		vlM_s_inv[] *= infl.adjoint_mat_sin[];
	}

	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_states, infl.total_states, infl.total_states, 1.0, infl.VLM_c_inv[0].ptr, infl.total_states, infl.VLM_c[0].ptr, infl.total_states, 0.0, infl.QS_c_mat[0].ptr, infl.total_states);

	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, infl.total_sin_states, 1.0, infl.VLM_s_inv[0].ptr, infl.total_sin_states, infl.VLM_s[0].ptr, infl.total_sin_states, 0.0, infl.QS_s_mat[0].ptr, infl.total_sin_states);

}

void simple_harmonic_solution(ArrayContainer AC)(HuangPetersInflowT!AC infl, double advance_ratio, double axial_advance_ratio) {

	infl.build_vlm_matrix(advance_ratio, axial_advance_ratio);

	int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, infl.total_states, infl.total_states, infl.VLM_c[0].ptr, infl.total_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert VLM_c matrix");
	info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, infl.total_states, infl.VLM_c[0].ptr, infl.total_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert VLM_c matrix");


	info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, infl.total_sin_states, infl.total_sin_states, infl.VLM_s[0].ptr, infl.total_sin_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert VLM_s matrix");
	info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, infl.total_sin_states, infl.VLM_s[0].ptr, infl.total_sin_states, infl.ipiv.ptr);
	assert(info == 0, "Failed to invert VLM_s matrix");


	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_states, infl.total_states, 1.0, infl.VLM_c[0].ptr, infl.total_states, infl.tau_c.ptr, 1, 0.0, infl.state_history[infl.get_circular_index(infl.curr_state)][0..infl.total_states].ptr, 1);

	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, 1.0, infl.VLM_s[0].ptr, infl.total_sin_states, infl.tau_s.ptr, 1, 0.0, infl.state_history[infl.get_circular_index(infl.curr_state)][2*infl.total_states..2*infl.total_states + infl.total_sin_states].ptr, 1);
	
	infl.alpha = infl.state_history[infl.get_circular_index(infl.curr_state)][0..infl.total_states];
	infl.beta = infl.state_history[infl.get_circular_index(infl.curr_state)][2*infl.total_states..2*infl.total_states + infl.total_sin_states];

	foreach(i; 0..infl.total_states) {
		infl.state_history[infl.get_circular_index(infl.curr_state)][infl.total_states + i] = 0;
		foreach(k; 0..infl.total_states) {
			infl.state_history[infl.get_circular_index(infl.curr_state)][infl.total_states + i] += infl.QS_c_mat[i][k]*infl.alpha[k];
		}
	}

	foreach(i; 0..infl.total_sin_states) {
		infl.state_history[infl.get_circular_index(infl.curr_state)][2*infl.total_states + infl.total_sin_states + i] = 0;
		foreach(k; 0..infl.total_sin_states) {
			infl.state_history[infl.get_circular_index(infl.curr_state)][2*infl.total_states + infl.total_sin_states + i] += infl.QS_s_mat[i][k]*infl.beta[k];
		}
	}

	infl.lambda = infl.state_history[infl.get_circular_index(infl.curr_state)][infl.total_states..2*infl.total_states];

	infl.lambda_s = infl.state_history[infl.get_circular_index(infl.curr_state)][2*infl.total_states + infl.total_sin_states..$];

	infl.a[] = 0;
	infl.b[] = 0;
	// Get MD state variables
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_odd_states, infl.total_odd_states, 1.0, infl.A_inv[0].ptr, infl.total_odd_states, infl.alpha.ptr, 1, 0.0, infl.a.ptr, 1);

	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_odd_sin_states, infl.total_odd_sin_states, 1.0, infl.A_s_inv[0].ptr, infl.total_odd_sin_states, infl.beta.ptr, 1, 0.0, infl.b.ptr, 1);

	// Get MD adjoint variables
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_odd_states, infl.total_odd_states, 1.0, infl.A_inv[0].ptr, infl.total_odd_states, infl.lambda.ptr, 1, 0.0, infl.delta.ptr, 1);

	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_odd_sin_states, infl.total_odd_sin_states, 1.0, infl.A_s_inv[0].ptr, infl.total_odd_sin_states, infl.lambda_s.ptr, 1, 0.0, infl.delta_s.ptr, 1);

	infl.a[infl.total_odd_states..$] = infl.alpha[infl.total_odd_states..$];
	infl.delta[infl.total_odd_states..$] = infl.lambda[infl.total_odd_states..$];

	infl.b[infl.total_odd_sin_states..$] = infl.beta[infl.total_odd_sin_states..$];
	infl.delta_s[infl.total_odd_sin_states..$] = infl.lambda_s[infl.total_odd_sin_states..$];

	infl.split_steady_states();
}

/// c[0] and the coefficients c[1..$] of ascending powers of x in the polynomial
/// factor of the normalised Legendre function (the model's P_coefficients),
/// P_k^m(x) = c[0] (1 - x^2)^(m/2) (c[1] + c[2] x + ...).
private double[] legendre_polynomial_factor(long m, long k) {
	auto c = new double[k - m + 2];
	immutable rho = sqrt(1.0/(2.0*k.to!double + 1.0)*(k + m).factorial/(k - m).factorial);
	c[0] = (2.0^^k.to!double)/rho;
	foreach(j; m..k + 1) {
		c[j - m + 1] = (j.factorial/(j - m).factorial)*(k.falling_factorial(j)/j.factorial)*((0.5*(k.to!double + j.to!double - 1.0)).falling_factorial(k)/k.factorial);
	}
	return c;
}

class HuangPetersInflowT(ArrayContainer AC = ArrayContainer.none) : InflowT!AC {

	alias RG = RotorGeometryT!AC;
	alias RS = RotorStateT!AC;
	alias RIS = RotorInputStateT!AC;

	package immutable long Mo;
	package immutable long Me;
	package long N;

	package Chunk[] mpsi_buff;
	package Chunk[] sin_mpsi_buff;

	package double[][] M_c; // Constant.
	package double[][] L_c_inv; // Modification on Gamma by skew angle then inverted each timestep.
	package double[][] L_c; // Modification on Gamma by skew angle then inverted each timestep.
	package double[][] M_s; // Constant.
	package double[][] L_s_inv; // Modification on Gamma by skew angle then inverted each timestep.
	package double[][] L_s; // Modification on Gamma by skew angle then inverted each timestep.
	package double[][] Gamma; // Constant throughout.
	package double[][] M_c_inv_D; // Damping. Constant
	package double[][] M_s_inv_D; // Damping. Constant
	package double[][] VLM_c; // This holds the result of the matrix mults each timestep.
	package double[][] VLM_c_inv; // This holds the result of the matrix mults each timestep.
	package double[][] VLM_s; // This holds the result of the matrix mults each timestep.
	package double[][] VLM_s_inv; // This holds the result of the matrix mults each timestep.
	package double[][] LM_c; // L_c^-1 M_c, unscaled by the mass flow, each timestep.
	package double[][] LM_s; // L_s^-1 M_s, unscaled by the mass flow, each timestep.
	double[][] QS_c_mat; // This holds the result of the matrix mults each timestep.
	double[][] QS_s_mat; // This holds the result of the matrix mults each timestep.
	package double[][] A_inv;
	package double[][] A;
	package double[][] A_s;
	package double[][] A_s_inv;
	package double[][] M_c_inv;
	package double[][] M_s_inv;
	package double[][] D;
	package double[][] D_s;

	package int[] ipiv; // Used by lapack for matrix inversion. Keep it around instead of re-allocing each update

	package ptrdiff_t time_history;
	package ptrdiff_t curr_state;
	package Chunk[] time_delay_alpha;
	package Chunk[] time_delay_alpha_2;
	package Chunk[] time_delay_a;
	package Chunk[] time_delay_a_2;
	package Chunk[] time_delay_beta;
	package Chunk[] time_delay_beta_2;
	package Chunk[] time_delay_b;
	package Chunk[] time_delay_b_2;
	package double[][] state_history;
	package double[] times;
	double[] tau_c; // Pressure coefficients
	double[] tau_s; // Pressure coefficients
	package double[] tau_c_scratch;
	package double[] tau_s_scratch;
	double[] alpha; // NH state variables
	double[] beta; // NH state variables
	package double[] a; // MD state variables
	package double[] b; // MD state variables
	package double[] alpha_scratch;
	package double[] beta_scratch;
	double[] delta; // MD adjoint variables
	double[] lambda; // NH adjoint variables
	double[] delta_s; // MD adjoint variables
	double[] lambda_s; // NH adjoint variables
	package double[] adjoint_mat;
	// The load of the adjoint equation at each past step (see
	// record_adjoint_load), and the work arrays of march_adjoint.
	package double[][] adjoint_load;
	package double[][] adjoint_load_y;
	// (I + h/2 A)^-1 of the states' step and of the adjoint states', and the
	// loads of the last step (see trapezoidal_step).
	private double[] state_step_c;
	private double[] state_step_s;
	private double[] last_tau_c;
	private double[] last_tau_s;
	private double[] step_work;
	package double[] adjoint_step_c;
	private double[] adjoint_load_now;
	private double[] adjoint_load_next;
	package double[] adjoint_step_s;
	package double[] adjoint_now;
	package double[] adjoint_next;
	// Work arrays of steady_adjoint_start.
	package double[] adjoint_start_c;
	package double[] adjoint_start_s;
	package double[] adjoint_mean_load;
	package int[] adjoint_ipiv;
	package double[] adjoint_mat_sin;
	package double[] LM_c_scratch;
	package double[][] K_table;
	package double[] Q0_coefficients;
	package double Q0_split_eta;
	package double[] average_inflow_array;

	int total_states;
	int total_odd_states;
	int total_even_states;

	int total_sin_states;
	int total_odd_sin_states;
	int total_even_sin_states;

	package double average_inflow;

	package double[][] P_coefficients;
	package double[][] P_coefficients_nh;
	package Chunk[][] Qmn_bar;
	package Chunk[][] P_md_mn_bar;
	package Chunk[][] P_nh_mn_bar;
	

	package Chunk[] nu_scratch;
	package Chunk[] forces_scratch;
	package Chunk[] blade_scratch;
	package Chunk[] blade_scratch_s;

	package RG* rotor;
	//package RS* rotor_state;
	package RIS* rotor_input;

	package double advance_ratio;
	package double axial_advance_ratio;
	package double omega;
	/// How far face_freestream has turned the frame from the hub's.
	private double freestream_azimuth = 0;

	package double chi;
	package bool up_flow = false;
	package double sin_chi;
	package double cos_chi;
	package double tan_chi;
	package double V_T; // Mass flow parameter of the mean state
	package double V; // Mass flow parameter of the other states
	/// The speed the wake carries the inflow's perturbations at, in tip
	/// speeds. Over a distance s (in radii) the time delay, in radians of rotor
	/// rotation, is s/convection_speed.
	package double convection_speed = 1.0;
	package double cot_chi;

	/// Convect the wake with the x and y components of the induced velocity as
	/// well as the axial one (see in_plane_inflow_at). The radial component is
	/// the wake's contraction.
	bool in_plane_velocities = false;

	/// Scale the loads of the states to the rotor's thrust (see load_scale and
	/// mean_inflow_scale), so that the induced velocities are those momentum
	/// theory asks of the thrust. On by default; off, they are 2/pi of that,
	/// the old scale. Set it before the first step.
	bool thrust_scaled_loads = true;

	/// Map the field below the disk into the streamtube that the rotor's own
	/// tip vortices bound (see StreamtubeMap). Off by default.
	///
	/// The map needs the field at the strength the thrust calls for and the
	/// in-plane velocities that contract the wake, and in a multi-rotor the
	/// other rotors' through-flow. With the map on, thrust_scaled_loads and
	/// in_plane_velocities that are off, and the other rotors' through-flow,
	/// are applied with the map's weight (see hover_weight): fully in hover,
	/// climb and slow descent, not at all past the map's skew, where the model
	/// stays as it is without the map. The two settings, set on, apply at any
	/// skew.
	bool streamtube_mapping = false;
	package StreamtubeMap streamtube;

	/// The weight of the streamtube map, from the wake skew: 1 in hover,
	/// climb and slow descent, 0 past StreamtubeMap.no_skew and without the
	/// map.
	package double hover_weight() const {
		return streamtube_mapping ? streamtube.weight : 0.0;
	}

	/// How much of thrust_scaled_loads and in_plane_velocities applies: all of
	/// a setting that is on, else hover_weight.
	package double thrust_scale_weight() const { return thrust_scaled_loads ? 1.0 : hover_weight; }
	/// ditto
	package double in_plane_weight() const { return in_plane_velocities ? 1.0 : hover_weight; }

	/// The other rotors' induced flow through this disk, in tip speeds, relaxed
	/// by interference_relaxation each step towards interference_inflow's.
	/// With the streamtube map it is added to the model's through-flow by
	/// hover_weight, as in climb: it sets the model's mass flow and wake skew,
	/// not its loads, since the blades see the other rotors' vortices directly.
	package double interference_through_flow = 0;
	private enum double interference_relaxation = 0.02;

	/// The scale of the blade loads in the pressure coefficients. The disk
	/// carries a pressure jump of twice the odd pressure field, so a
	/// coefficient is half that of the jump: 1/4 of the integral of dC_T times
	/// the shape function for m = 0 and 1/2 for m > 0. Without
	/// thrust_scaled_loads it is 2/pi of that, as it has always been, and
	/// the induced velocities are that much too small for the thrust;
	/// mean_inflow_scale nearly makes up for it in the mean inflow alone.
	/// With the streamtube map, between the two by thrust_scale_weight.
	package double load_scale(long m) const {
		immutable double w = thrust_scale_weight;
		immutable double scaled = m == 0 ? 0.25 : 0.5;
		immutable double old = m == 0 ? 1.0/(2.0*PI) : 1.0/PI;
		if(w == 1.0) return scaled;
		if(w == 0.0) return old;
		return old + w*(scaled - old);
	}

	/// The mean inflow over the first term of L^-1 M alpha: 2/sqrt(3), for
	/// C_T/(2 V_T) in steady flow (Peters and He, 1991, eq. 35), with
	/// thrust_scaled_loads; sqrt(3), the old scale, without.
	package double mean_inflow_scale() const {
		immutable double w = thrust_scale_weight;
		if(w == 1.0) return 2.0/sqrt(3.0);
		if(w == 0.0) return sqrt(3.0);
		return sqrt(3.0) + w*(2.0/sqrt(3.0) - sqrt(3.0));
	}

	/// A point in the model's coordinates, normalised by the radius: past a
	/// 90 deg skew (a wake leaving upward) the field is the mirror image in
	/// the disk plane of the one at the mirrored skew angle (see
	/// build_vlm_matrix).
	private Chunk[3] model_coordinates(immutable Chunk x, immutable Chunk y, immutable Chunk z) const {
		Chunk[3] c;
		c[0][] = x[]/rotor.radius;
		c[1][] = y[]/rotor.radius;
		c[2][] = z[]/(up_flow ? -rotor.radius : rotor.radius);
		return c;
	}

	/// The field of the steady part of the states: of the loads averaged over
	/// the last revolution (see split_states). The wake carries the loads of
	/// the last wake_revolutions.
	package LinearField linear_field;
	private enum double wake_revolutions = 4.0;
	// The loads of the steps of the last revolution, in the axes at rest that
	// face_freestream first turned from, and how many were kept.
	private double[][] recent_loads;
	private size_t loads_kept = 0;
	private double[] mean_load_c, mean_load_s;
	// The states that hold the mean loads steady, and their adjoint, at each
	// past step, laid out as state_history.
	package double[][] steady_history;
	// The rest of the states now: alpha, a, lambda, ...
	package double[] swing_alpha, swing_a, swing_delta, swing_lambda, swing_beta, swing_b, swing_delta_s, swing_lambda_s;
	private double[] steady_y, steady_scratch;

	private void init_linear_field() {
		long highest = 0;
		iterate_odds!((m, n, idx) { highest = max(highest, n); })(Mo, 0);
		linear_field = LinearField(highest);
		steady_history = new double[][](state_history.length, 2*(total_states + total_sin_states));
		foreach(ref row; steady_history) row[] = 0;
		mean_load_c = new double[total_odd_states];
		mean_load_s = new double[total_odd_sin_states];
		steady_y = new double[total_states + total_sin_states];
		steady_scratch = new double[total_states + total_sin_states];
		foreach(x; [&swing_alpha, &swing_a, &swing_delta, &swing_lambda]) *x = new double[total_states];
		foreach(x; [&swing_beta, &swing_b, &swing_delta_s, &swing_lambda_s]) *x = new double[total_sin_states];
	}

	/// Average the loads in tau_c and tau_s over the last revolution, in steps
	/// of h.
	private void average_loads(double h) {
		immutable size_t revolution = max(1, lround(2.0*PI/h));
		if(recent_loads.length != revolution) {
			// The rotor's speed changed: keep the newest loads.
			auto kept = new double[][](revolution, total_odd_states + total_odd_sin_states);
			immutable size_t have = min(loads_kept, recent_loads.length, revolution);
			foreach(i; 0..have) kept[i][] = recent_loads[(loads_kept - have + i) % $][];
			recent_loads = kept;
			loads_kept = have;
		}
		auto load = recent_loads[loads_kept % $];
		loads_kept++;
		load[0..total_odd_states] = tau_c[0..total_odd_states];
		load[total_odd_states..$] = tau_s[0..total_odd_sin_states];
		turn_loads(load[0..total_odd_states], load[total_odd_states..$], -freestream_azimuth);
		mean_load_c[] = 0;
		mean_load_s[] = 0;
		immutable have = min(loads_kept, recent_loads.length);
		foreach(row; recent_loads[0..have]) {
			mean_load_c[] += row[0..total_odd_states];
			mean_load_s[] += row[total_odd_states..$];
		}
		mean_load_c[] /= have;
		mean_load_s[] /= have;
		turn_loads(mean_load_c, mean_load_s, freestream_azimuth);
	}

	/// Loads in axes in which a point's azimuth is more by `angle`.
	private void turn_loads(double[] load_c, double[] load_s, double angle) const {
		if(angle == 0.0) return;
		immutable size_t axisymmetric = total_odd_states - total_odd_sin_states;
		iterate_odds!((m, n, idx) {
			if(m == 0) return;
			immutable double c = cos(m*angle), s = sin(m*angle), of_cos = load_c[idx], of_sin = load_s[idx - axisymmetric];
			load_c[idx] = c*of_cos - s*of_sin;
			load_s[idx - axisymmetric] = s*of_cos + c*of_sin;
		})(Mo, 0);
	}

	/// Split the states in `slot` of the history in two: those that would hold
	/// the loads mean_load_c and mean_load_s steady, whose field is known in
	/// closed form, and the rest, whose field is the model's.
	package void split_states(size_t slot) {
		immutable nc = total_states, ns = total_sin_states;
		auto steady = steady_history[slot];
		// L^-1 M x = y, the loads over the mass flow
		auto y_c = steady_y[0..nc], y_s = steady_y[nc..$];
		y_c[] = 0;
		y_s[] = 0;
		y_c[0..total_odd_states] = mean_load_c[]/fmax(V, min_convection_speed);
		y_c[0] = mean_load_c[0]/fmax(V_T, min_convection_speed);
		y_s[0..total_odd_sin_states] = mean_load_s[]/fmax(V, min_convection_speed);

		linear_field.reset(sin_chi, cos_chi);
		iterate_odds!((m, n, idx) { linear_field.add(m, n, y_c[idx], 0.0); })(Mo, 0);
		iterate_odds_sin!((m, n, idx) { linear_field.add(m, n, 0.0, y_s[idx]); })(Mo, 0);

		void hold(int n, double[] y, double[][] L, double[][] M_inv, double[] x) {
			if(n == 0) return;
			cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, L[0].ptr, n, y.ptr, 1, 0.0, steady_scratch.ptr, 1);
			cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, M_inv[0].ptr, n, steady_scratch.ptr, 1, 0.0, x.ptr, 1);
		}
		hold(total_states, y_c, L_c, M_c_inv, steady[0..nc]);
		hold(total_sin_states, y_s, L_s, M_s_inv, steady[2*nc..2*nc + ns]);
		// The adjoint's loads take (-1)^(n + 1).
		y_c[] *= adjoint_mat[];
		y_s[] *= adjoint_mat_sin[];
		hold(total_states, y_c, L_c, M_c_inv, steady[nc..2*nc]);
		hold(total_sin_states, y_s, L_s, M_s_inv, steady[2*nc + ns..$]);

		const double[] x = state_history[slot];
		swing_alpha[] = x[0..nc] - steady[0..nc];
		swing_lambda[] = x[nc..2*nc] - steady[nc..2*nc];
		swing_beta[] = x[2*nc..2*nc + ns] - steady[2*nc..2*nc + ns];
		swing_lambda_s[] = x[2*nc + ns..$] - steady[2*nc + ns..$];
		void matched(int n, double[][] inverse, double[] nh, double[] md) {
			md[] = nh[];
			if(n > 0) cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, inverse[0].ptr, n, nh.ptr, 1, 0.0, md.ptr, 1);
		}
		matched(total_odd_states, A_inv, swing_alpha, swing_a);
		matched(total_odd_states, A_inv, swing_lambda, swing_delta);
		matched(total_odd_sin_states, A_s_inv, swing_beta, swing_b);
		matched(total_odd_sin_states, A_s_inv, swing_lambda_s, swing_delta_s);
	}

	/// ditto for a steady solution, whose mean loads are those in tau.
	package void split_steady_states() {
		mean_load_c[] = tau_c[0..total_odd_states];
		mean_load_s[] = tau_s[0..total_odd_sin_states];
		split_states(get_circular_index(curr_state));
	}

	/// The axial induced velocity at a point in model_coordinates.
	private Chunk axial_inflow_at(immutable Chunk[3] c) {
		Chunk V = model_axial_inflow_at(c);
		if(streamtube_mapping) map_axial(c, V);
		return V;
	}

	/// ditto, of the model alone, without the streamtube map.
	private Chunk model_axial_inflow_at(immutable Chunk[3] c) {
		immutable Chunk V = abs(omega*rotor.radius)*inflow_at_impl(this, c[0], c[1], c[2])[];
		return V;
	}

	/// Blend the streamtube map into the axial velocities V at c.
	private void map_axial(immutable Chunk[3] c, ref Chunk V) const {
		immutable double tip_speed = abs(omega*rotor.radius);
		foreach(e; 0..chunk_size) {
			immutable double z = c[2][e];
			immutable double b = streamtube.blend(z);
			if(b == 0.0) continue;
			immutable double r = sqrt(c[0][e]*c[0][e] + c[1][e]*c[1][e]);
			V[e] = (1.0 - b)*V[e] + b*tip_speed*streamtube.mapped_axial(r, z);
		}
	}

	// Tables for the in-plane velocity: Q with one more column than Qmn_bar
	// and its diagonal, the polynomial factors of P_(n+1)^m and P_(n-1)^m for
	// each state, and the constants of the derived velocity potentials.
	package Chunk[][] Q_ip;
	package double[][] K_table_ip;
	package double[] Q0_coefficients_ip;
	package double Q0_split_eta_ip;
	package double[][] P_ip_upper;
	package double[][] P_ip_lower;
	package double[] sigma_ip;
	package double[] varsigma_ip;
	package Chunk[] re_ip;
	package Chunk[] im_ip;
	package Chunk[] rope_ip;
	Frame* local_frame;
	Mat4 global_inverse;

	override @nogc Frame* frame() {
		return local_frame;
	}

	@nogc Mat4 inverse_global_frame() {
		return global_inverse;
	}

	@nogc package ptrdiff_t get_circular_index(ptrdiff_t idx) {
		return ((idx % time_history) + time_history) % time_history;
	}

	this(long _Mo, long _Me, RG* _rotor, RIS* _rotor_input, double dt) {

		_rotor.frame.parent.children ~= new Frame(Vec3(1, 0, 0), PI, Vec3(0, 0, 0.0), _rotor.frame.parent, _rotor.frame.parent.name ~ " inflow", "connection");
		local_frame = _rotor.frame.parent.children[$-1];
		//local_frame.local_matrix[1, 1] *= -1.0;

		size_t len = round(2.0*PI/(dt*235.325)).to!size_t;
		//ai_idx = 0;
		average_inflow_array = new double[len];
		average_inflow_array[] = 0;
		rotor = _rotor;
		//rotor_state = _rotor_state;
		rotor_input = _rotor_input;
		omega = rotor_input.angular_velocity;
		size_t num_chunks = rotor.blades[0].chunks.length;

		openblas_set_num_threads(1);

		nu_scratch = new Chunk[num_chunks];
		forces_scratch = new Chunk[num_chunks];
		blade_scratch = new Chunk[num_chunks];
		blade_scratch_s = new Chunk[num_chunks];

		Mo = _Mo;
		Me = _Me;

		mpsi_buff = new Chunk[max(Mo, Me) + 1];
		sin_mpsi_buff = new Chunk[max(Mo, Me) + 1];

		N = 0;

		total_states = 0;
		total_even_states = 0;
		total_odd_states = 0;

		iterate_odds!((m, n, idx) {

			P_coefficients ~= legendre_polynomial_factor(m, n);

			N = max(n + 1, N);

			//writeln("idx: ", idx, "; m: ", m, ", n: ", n);
			total_states++;
			total_odd_states++;
		})(Mo, 0);

		iterate_evens!((m, n, idx) {
			P_coefficients ~= legendre_polynomial_factor(m, n);

			N = max(n + 1, N);

			total_states++;
			total_even_states++;
		})(Me, total_odd_states);

		iterate_odds!((r, j, idx) {

			size_t num_coefficients = j - r + 2;
			P_coefficients_nh ~= new double[num_coefficients];
			P_coefficients_nh[$-1][0] = sqrt((2.0*j.to!double + 1.0)*H(r, j));

			foreach(qidx, q; iota(r, j, 2).enumerate) {
				P_coefficients_nh[$-1][q - r + 1] = (-1.0)^^(0.5*(q.to!double - r.to!double))*double_factorial(j + q);
				P_coefficients_nh[$-1][q - r + 1] /= double_factorial(q - r)*double_factorial(q + r)*double_factorial(j - q - 1);
			}
		})(Mo, 0);

		iterate_evens!((r, j, idx) {

			size_t num_coefficients = j - r + 2;
			P_coefficients_nh ~= new double[num_coefficients];
			P_coefficients_nh[$-1][0] = sqrt((2.0*j.to!double + 1.0)*H(r, j));

			foreach(qidx, q; iota(r, j, 2).enumerate) {
				P_coefficients_nh[$-1][q - r + 1] = (-1.0)^^(0.5*(q.to!double - r.to!double))*double_factorial(j + q);
				P_coefficients_nh[$-1][q - r + 1] /= double_factorial(q - r)*double_factorial(q + r)*double_factorial(j - q - 1);
			}
		})(Me, 0);

		total_even_sin_states = total_even_states - even_states[Me][0].length.to!int;
		total_odd_sin_states = total_odd_states - odd_states[Mo][0].length.to!int;

		total_sin_states = total_odd_sin_states + total_even_sin_states;

		// Validate that computed state counts are reasonable BEFORE doing any GC allocations.
		// If they are not, it almost always means a prior field access (e.g. rotor.blades[0])
		// read garbage due to an FFI ABI mismatch and corrupted stack data.  Print diagnostics
		// and abort so the root cause becomes visible rather than crashing at the GC allocation.
		if (total_states < 0 || total_odd_states < 0 || total_even_states < 0 || total_sin_states < 0) {
			writeln("[HuangPetersInflow] FATAL: negative state counts — likely corrupted stack from FFI ABI mismatch");
			writeln("  Mo=", Mo, " Me=", Me);
			writeln("  total_odd_states=", total_odd_states, " total_even_states=", total_even_states);
			writeln("  total_states=", total_states, " total_sin_states=", total_sin_states);
			
			// Also print rotor/blades diagnostic for debugging.
			if (_rotor !is null) {
				writeln("  _rotor ptr=", cast(void*)_rotor);
				writeln("  _rotor.frame ptr=", cast(void*)_rotor.frame);
				if (_rotor.blades.length > 0) {
					writeln("  _rotor.blades.length=", _rotor.blades.length);
					writeln("  _rotor.blades[0].chunks.length=", _rotor.blades[0].chunks.length);
				} else {
					writeln("  _rotor.blades.length=<zero>");
				}
			} else {
				writeln("  _rotor is null");
			}
			return;
		}
		
		debug writeln("total_states: ", total_states);
		debug writeln("total_odd_states: ", total_odd_states);
		debug writeln("total_even_states: ", total_even_states);
		debug writeln("total_sin_states: ", total_sin_states);
		debug writeln("total_odd_sin_states: ", total_odd_sin_states);
		debug writeln("total_even_sin_states: ", total_even_sin_states);
		

		double[][] Meo = allocate_dense(total_even_states, total_odd_states);
		double[][] Meo_new = allocate_dense(total_even_states, total_odd_states);
		double[][] Meo_s = allocate_dense(total_even_sin_states, total_odd_sin_states);
		double[][] Meo_s_new = allocate_dense(total_even_sin_states, total_odd_sin_states);
		D = allocate_dense(total_states, total_states);
		D_s = allocate_dense(total_sin_states, total_sin_states);
		QS_c_mat = allocate_dense(total_states, total_states);
		M_c_inv = allocate_dense(total_states, total_states);
		QS_s_mat = allocate_dense(total_sin_states, total_sin_states);
		M_s_inv = allocate_dense(total_sin_states, total_sin_states);
		A_inv = allocate_dense(total_odd_states, total_odd_states);
		A_s_inv = allocate_dense(total_odd_sin_states, total_odd_sin_states);
		A_s = allocate_dense(total_odd_sin_states, total_odd_sin_states);
		A = allocate_dense(total_odd_states, total_odd_states);
		VLM_c = allocate_dense(total_states, total_states);
		VLM_c_inv = allocate_dense(total_states, total_states);
		LM_c = allocate_dense(total_states, total_states);
		LM_s = allocate_dense(total_sin_states, total_sin_states);
		M_c = allocate_dense(total_states, total_states);
		M_c_inv_D = allocate_dense(total_states, total_states);
		L_c_inv = allocate_dense(total_states, total_states);
		L_c = allocate_dense(total_states, total_states);
		VLM_s = allocate_dense(total_sin_states, total_sin_states);
		VLM_s_inv = allocate_dense(total_sin_states, total_sin_states);
		M_s = allocate_dense(total_sin_states, total_sin_states);
		M_s_inv_D = allocate_dense(total_sin_states, total_sin_states);
		L_s_inv = allocate_dense(total_sin_states, total_sin_states);
		L_s = allocate_dense(total_sin_states, total_sin_states);
		Gamma = allocate_dense(total_states, total_states);

		// History for the time-delay (downstream) terms; 2^16 steps covers >180
		// revs at 1 deg steps, far beyond the delays queried and the adjoint march.
		time_history = 1 << 16;
		state_history = allocate_dense(time_history, 2*total_states + 2*total_sin_states);
		
		Qmn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);
		P_nh_mn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);
		P_md_mn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);

		times = new double[time_history];
		
		time_delay_alpha = new Chunk[2*total_states];
		time_delay_alpha_2 = new Chunk[2*total_states];
		time_delay_a = new Chunk[2*total_states];
		time_delay_a_2 = new Chunk[2*total_states];

		time_delay_beta = new Chunk[2*total_sin_states];
		time_delay_beta_2 = new Chunk[2*total_sin_states];
		time_delay_b = new Chunk[2*total_sin_states];
		time_delay_b_2 = new Chunk[2*total_sin_states];

		a = new double[total_states];
		b = new double[total_sin_states];
		delta = new double[total_states];
		delta_s = new double[total_sin_states];
		alpha_scratch = new double[total_states];
		beta_scratch = new double[total_sin_states];
		tau_c = new double[total_states];
		tau_c_scratch = new double[total_states];
		tau_s = new double[total_sin_states];
		tau_s_scratch = new double[total_sin_states];
		adjoint_mat = new double[total_states];
		adjoint_load = new double[][](time_history);
		adjoint_load_y = new double[][](time_history);
		state_step_c = new double[total_states*total_states];
		state_step_s = new double[total_sin_states*total_sin_states];
		last_tau_c = new double[total_states];
		last_tau_s = new double[total_sin_states];
		step_work = new double[total_states + total_sin_states];
		adjoint_step_c = new double[total_states*total_states];
		adjoint_load_now = new double[total_states + total_sin_states];
		adjoint_load_next = new double[total_states + total_sin_states];
		adjoint_step_s = new double[total_sin_states*total_sin_states];
		adjoint_now = new double[total_states + total_sin_states];
		adjoint_next = new double[total_states + total_sin_states];
		adjoint_start_c = new double[total_states*total_states];
		adjoint_start_s = new double[total_sin_states*total_sin_states];
		adjoint_mean_load = new double[total_states + total_sin_states];
		adjoint_ipiv = new int[max(total_states, total_sin_states)];
		adjoint_mat_sin = new double[total_sin_states];
		LM_c_scratch = new double[total_states];

		alpha_scratch[] = 0;
		beta_scratch[] = 0;
		tau_c[] = 0;
		tau_c_scratch[] = 0;
		tau_s[] = 0;
		tau_s_scratch[] = 0;
		adjoint_mat[] = 0;
		adjoint_mat_sin[] = 0;

		state_history.zero_matrix;

		alpha = state_history[0][0..total_states];
		lambda = state_history[0][total_states..2*total_states];

		beta = state_history[0][2*total_states..2*total_states + total_sin_states];
		lambda_s = state_history[0][2*total_states + total_sin_states..$];

		A_inv.zero_matrix;
		A_s_inv.zero_matrix;
		Meo.zero_matrix;
		Meo_new.zero_matrix;
		Meo_s.zero_matrix;
		Meo_s_new.zero_matrix;
		M_c_inv.zero_matrix;
		M_c.zero_matrix;
		M_s_inv.zero_matrix;
		M_s.zero_matrix;
		D.zero_matrix;
		D_s.zero_matrix;
		Gamma.zero_matrix;
		L_c_inv.zero_matrix;
		VLM_c.zero_matrix;
		VLM_c_inv.zero_matrix;
		QS_c_mat.zero_matrix;
		L_s_inv.zero_matrix;
		VLM_s.zero_matrix;
		VLM_s_inv.zero_matrix;
		QS_s_mat.zero_matrix;
		LM_c.zero_matrix;
		LM_s.zero_matrix;

		iterate_even_odd!(
			(r, j, m, n, row_idx, col_idx) {
				if(r == m) {
					if((j == n - 1) || (j == n + 1)) {
						
						Meo[row_idx][col_idx] = 1;
						Meo[row_idx][col_idx] /= sqrt(H(m, n)*H(r, j))*sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
					}
				}
			}
		)(Mo, Me, 0, 0);

		iterate_odd_odd!((r, j, m, n, row_idx, col_idx) {
			if(r == m) {
				A_inv[row_idx][col_idx] = 2.0*(-1.0)^^(0.5*(n + j - 2*r).to!double);
				A_inv[row_idx][col_idx] *= sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
				A_inv[row_idx][col_idx] /= sqrt(H(r, n)*H(r, j))*(n + j).to!double*(n.to!double + j.to!double + 2.0)*((n.to!double - j.to!double)^^2.0 - 1.0);
			}
		})(Mo, 0, 0);

		foreach(r_idx; 0..total_odd_states) {
			A[r_idx][] = A_inv[r_idx][];
		}

		iterate_odd_odd_sin!((r, j, m, n, row_idx, col_idx) {
			if(r == m) {
				A_s_inv[row_idx][col_idx] = 2.0*(-1.0)^^(0.5*(n + j - 2*r).to!double);
				A_s_inv[row_idx][col_idx] *= sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
				A_s_inv[row_idx][col_idx] /= sqrt(H(r, n)*H(r, j))*(n + j).to!double*(n.to!double + j.to!double + 2.0)*((n.to!double - j.to!double)^^2.0 - 1.0);
			}
		})(Mo, 0, 0);

		foreach(r_idx; 0..total_odd_sin_states) {
			A_s[r_idx][] = A_s_inv[r_idx][];
		}

		int info = 0;
		ipiv = new int[total_odd_states];

		info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, total_odd_states, total_odd_states, A_inv[0].ptr, total_odd_states, ipiv.ptr);
		assert(info == 0, "Failed to invert A matrix");
		info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, total_odd_states, A_inv[0].ptr, total_odd_states, ipiv.ptr);
		assert(info == 0, "Failed to invert A matrix");

		info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, total_odd_sin_states, total_odd_sin_states, A_s_inv[0].ptr, total_odd_sin_states, ipiv.ptr);
		assert(info == 0, "Failed to invert A_s matrix");
		info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, total_odd_sin_states, A_s_inv[0].ptr, total_odd_sin_states, ipiv.ptr);
		assert(info == 0, "Failed to invert A_s matrix");

		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, total_even_states, total_odd_states, total_odd_states, 1.0, Meo[0].ptr, total_odd_states, A_inv[0].ptr, total_odd_states, 0.0, Meo_new[0].ptr, total_odd_states);

		iterate_whole_matrix!(
			// odd-odd
			(r, j, m, n, row_idx, col_idx) {
				if(row_idx == col_idx) {
					M_c[row_idx][col_idx] = 1;
				}

				if(r == m) {
					D[row_idx][col_idx] = kronecker_delta(j, n)/K(m, n);
				}

				if(((r + m) % 2 != 0) && ((j == (n - 1)) || (j == (n + 1)))) {
					Gamma[row_idx][col_idx] = sgn(r - m);
					Gamma[row_idx][col_idx] /= sqrt(K(m, n)*K(r, j))*sqrt((2*n + 1).to!double*(2*j + 1).to!double);
				}

				if((r + m) % 2 == 0) {
					Gamma[row_idx][col_idx] = 2.0*(-1.0)^^(0.5*(n + j - 2.0*r));
					Gamma[row_idx][col_idx] *= sqrt((2.0*n + 1.0)*(2.0*j + 1.0));
					Gamma[row_idx][col_idx] /= sqrt(H(m, n)*H(r, j))*(n + j).to!double*(n + j + 2).to!double*((n - j).to!double^^2.0 - 1.0);
				}
			},
			// odd-even
			(r, j, m, n, row_idx, col_idx) {
				if(r == m) {
					if((j == n - 1) || (j == n + 1)) {
						M_c[row_idx][col_idx] = 1;
						M_c[row_idx][col_idx] /= sqrt(H(m, n)*H(r, j))*sqrt((2*n + 1).to!double*(2*j + 1).to!double);
					}

					D[row_idx][col_idx] = 2.0*sqrt((2*j + 1).to!double*(2*n + 1).to!double);
					D[row_idx][col_idx] *= (-1.0)^^(0.5*(j + 3*n - 1).to!double);
					D[row_idx][col_idx] /= PI*sqrt(H(m, n)*H(m, j))*(j + n + 1).to!double*(j - n).to!double;
				}

				if((r + m) % 2 != 0) {
					Gamma[row_idx][col_idx] = sgn(r - m)*4.0*(-1.0)^^(0.5*(3.0*n + j + 2.0*m - 2.0*r));
					Gamma[row_idx][col_idx] *= sqrt((2.0*n + 1.0)*(2.0*j + 1.0));
					Gamma[row_idx][col_idx] /= PI*sqrt(H(m, n)*H(r, j))*(n + j)*(n + j + 2.0)*((n - j)^^2.0 - 1.0);
				}

				if(((r + m) % 2 == 0) && ((j == (n - 1)) || (j == (n + 1)))) {
					Gamma[row_idx][col_idx] = 1.0;
					Gamma[row_idx][col_idx] /= sqrt(H(m, n)*H(r, j))*sqrt((2*n + 1).to!double*(2*j + 1).to!double);
				}
			},
			// even-odd
			(r, j, m, n, row_idx, col_idx) {
				if(r == m) {
					D[row_idx][col_idx] = 2.0*sqrt((2.0*j.to!double + 1)*(2.0*n.to!double + 1));
					D[row_idx][col_idx] *= (-1.0)^^(0.5*(j + 3*n - 1).to!double);
					D[row_idx][col_idx] /= PI*sqrt(H(m, n)*H(m, j))*(j + n + 1).to!double*(j - n).to!double;
				}

				M_c[row_idx][col_idx] = Meo_new[row_idx - total_odd_states][col_idx];

				if((r + m) % 2 != 0) {
					Gamma[row_idx][col_idx] = sgn(r - m)*4.0*(-1.0)^^(0.5*(3*n + j + 2*m - 2*r).to!double);
					Gamma[row_idx][col_idx] *= sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
					Gamma[row_idx][col_idx] /= PI*sqrt(H(m, n)*H(r, j))*(n + j).to!double*(n + j + 2).to!double*((n - j).to!double^^2.0 - 1.0);
				}

				if(((r + m) % 2 == 0) && ((j == (n - 1)) || (j == (n + 1)))) {
					Gamma[row_idx][col_idx] = 1.0;
					Gamma[row_idx][col_idx] /= sqrt(H(m, n)*H(r, j))*sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
				}
			},
			// even-even
			(r, j, m, n, row_idx, col_idx) {
				if(r == m) {
					M_c[row_idx][col_idx] = 8.0*(-1.0)^^(0.5*(n + j - 2*m + 2).to!double);
					M_c[row_idx][col_idx] *= sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
					M_c[row_idx][col_idx] /= PI*PI*sqrt(H(m, n)*H(m, j))*(n + j).to!double*(n + j + 2).to!double*((n - j).to!double^^2.0 - 1.0);

					D[row_idx][col_idx] = kronecker_delta(j, n)/K(m, n);
				}

				if(((r + m) % 2 != 0) && ((j == (n - 1)) || (j == (n + 1)))) {
					Gamma[row_idx][col_idx] = sgn(r - m);
					Gamma[row_idx][col_idx] /= sqrt(K(m, n)*K(r, j))*sqrt((2.0*n.to!double + 1.0)*(2.0*j.to!double + 1.0));
				}

				if((r + m) % 2 == 0) {
					Gamma[row_idx][col_idx] = 8.0*(-1.0)^^(0.5*(n + j - 2.0*r + 2.0));
					Gamma[row_idx][col_idx] *= sqrt((2*n + 1).to!double*(2*j + 1).to!double);
					Gamma[row_idx][col_idx] /= PI*PI*sqrt(H(m, n)*H(r, j))*(n + j).to!double*(n + j + 2).to!double*((n - j).to!double^^2.0 - 1.0);
				}
			}
		)(Mo, Me);

		//writeln;

		double X = 0;
		iterate_even_odd_sin!(
			(r, j, m, n, row_idx, col_idx) {
				if(r == 0) {
					Meo_s[row_idx][col_idx] = 0;
				} else {
					immutable l = min(r, m);
					immutable exp1 = abs(r - m);
					immutable exp2 = abs(r + m);

					immutable gamma_col_idx = col_idx + odd_states[Mo][0].length;
					immutable gamma_row_idx = row_idx + total_odd_states + even_states[Me][0].length;

					Meo_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*Gamma[gamma_row_idx][gamma_col_idx];
				}
			}
		)(Mo, Me, 0, 0);

		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, total_even_sin_states, total_odd_sin_states, total_odd_sin_states, 1.0, Meo_s[0].ptr, total_odd_sin_states, A_s_inv[0].ptr, total_odd_sin_states, 0.0, Meo_s_new[0].ptr, total_odd_sin_states);

		iterate_whole_matrix_sin!(
			// odd-odd
			(r, j, m, n, row_idx, col_idx) {

				immutable gamma_col_idx = col_idx + odd_states[Mo][0].length;
				immutable gamma_row_idx = row_idx + odd_states[Mo][0].length;

				if(row_idx == col_idx) {
					M_s[row_idx][col_idx] = 1;
				} else {
					M_s[row_idx][col_idx] = 0;
				}
			},
			// odd-even
			(r, j, m, n, row_idx, col_idx) {
				if(r == 0) {
					M_s[row_idx][col_idx] = 0;
				} else {
					immutable double l = min(r, m);
					immutable double exp1 = abs(r - m);
					immutable double exp2 = abs(r + m);

					immutable gamma_col_idx = col_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;
					immutable gamma_row_idx = row_idx + odd_states[Mo][0].length;

					M_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*Gamma[gamma_row_idx][gamma_col_idx];
				}
			},
			// even-odd
			(r, j, m, n, row_idx, col_idx) {
				M_s[row_idx][col_idx] = Meo_s_new[row_idx - total_odd_sin_states][col_idx];
			},
			// even-even
			(r, j, m, n, row_idx, col_idx) {
				if(r == 0) {
					M_s[row_idx][col_idx] = 0;
				} else {
					immutable l = min(r, m);
					immutable exp1 = abs(r - m);
					immutable exp2 = abs(r + m);

					immutable gamma_col_idx = col_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;
					immutable gamma_row_idx = row_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;

					M_s[row_idx][col_idx] = (X^^exp1 - ((-1.0)^^l)*X^^exp2)*Gamma[gamma_row_idx][gamma_col_idx];
				}
			}
		)(Mo, Me);

		//Gamma[0][0] 
		// We'll leave it at this size, as this is the same size as the L_c matrix will want.
		ipiv = new int[total_states];

		// We need both M_c and M_c^-1 for timestep updates so copy M_c to M_c_inv and invert.
		foreach(r_idx; 0..total_states) {
			M_c_inv[r_idx][] = M_c[r_idx][];
		}

		foreach(r_idx; 0..total_sin_states) {
			M_s_inv[r_idx][] = M_s[r_idx][];
		}

		iterate_whole_matrix_sin!(
			// odd-odd
			(r, j, m, n, row_idx, col_idx) {
				immutable gamma_col_idx = col_idx + odd_states[Mo][0].length;
				immutable gamma_row_idx = row_idx + odd_states[Mo][0].length;

				D_s[row_idx][col_idx] = D[gamma_row_idx][gamma_col_idx];
			},
			// odd-even
			(r, j, m, n, row_idx, col_idx) {
				immutable gamma_col_idx = col_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;
				immutable gamma_row_idx = row_idx + odd_states[Mo][0].length;

				D_s[row_idx][col_idx] = D[gamma_row_idx][gamma_col_idx];
			},
			// even-odd
			(r, j, m, n, row_idx, col_idx) {
				immutable gamma_col_idx = col_idx + odd_states[Mo][0].length;
				immutable gamma_row_idx = row_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;

				D_s[row_idx][col_idx] = D[gamma_row_idx][gamma_col_idx];
			},
			// even-even
			(r, j, m, n, row_idx, col_idx) {
				immutable gamma_col_idx = col_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;
				immutable gamma_row_idx = row_idx + total_odd_states + even_states[Me][0].length - total_odd_sin_states;

				D_s[row_idx][col_idx] = D[gamma_row_idx][gamma_col_idx];
			}
		)(Mo, Me);

		info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, total_states, total_states, M_c_inv[0].ptr, total_states, ipiv.ptr);
		assert(info == 0, "Failed to invert M_c matrix");
		info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, total_states, M_c_inv[0].ptr, total_states, ipiv.ptr);
		assert(info == 0, "Failed to invert M_c matrix");


		info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, total_sin_states, total_sin_states, M_s_inv[0].ptr, total_sin_states, ipiv.ptr);
		assert(info == 0, "Failed to invert M_s matrix");
		info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, total_sin_states, M_s_inv[0].ptr, total_sin_states, ipiv.ptr);
		assert(info == 0, "Failed to invert M_s matrix");

		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, total_states, total_states, total_states, 1.0, M_c_inv[0].ptr, total_states, D[0].ptr, total_states, 0.0, M_c_inv_D[0].ptr, total_states);

		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, total_sin_states, total_sin_states, total_sin_states, 1.0, M_s_inv[0].ptr, total_sin_states, D_s[0].ptr, total_sin_states, 0.0, M_s_inv_D[0].ptr, total_sin_states);

		iterate_odds!((m, n, idx) {
			adjoint_mat[idx] = (-1.0)^^(n.to!double + 1.0);
		})(Mo, 0);

		iterate_evens!((m, n, idx) {
			adjoint_mat[idx] = (-1.0)^^(n.to!double + 1.0);
		})(Me, total_odd_states);

		K_table = K_table_for(max(Me, Mo), N);
		Q0_coefficients = Q0_recurrence_coefficients(N);
		Q0_split_eta = Q0_miller_eta(N);

		immutable long M_ip = max(Me, Mo);
		Q_ip = allocate_dense_chunk(M_ip + 1, N + 1);
		K_table_ip = K_table_for(M_ip, N + 1);
		Q0_coefficients_ip = Q0_recurrence_coefficients(N + 1);
		Q0_split_eta_ip = Q0_miller_eta(N + 1);
		re_ip = new Chunk[M_ip + 1];
		im_ip = new Chunk[M_ip + 1];
		rope_ip = new Chunk[M_ip + 1];
		P_ip_upper = new double[][total_states];
		P_ip_lower = new double[][total_states];
		sigma_ip = new double[total_states];
		varsigma_ip = new double[total_states];

		void in_plane_state(long m, long n, size_t idx) {
			immutable double nd = n.to!double;
			immutable double md = m.to!double;
			P_ip_upper[idx] = legendre_polynomial_factor(m, n + 1);
			P_ip_lower[idx] = legendre_polynomial_factor(m, n - 1);
			sigma_ip[idx] = 1.0/(K(m, n)*sqrt((2.0*nd + 1.0)*(2.0*nd + 3.0)*((nd + 1.0)^^2.0 - md*md)));
			varsigma_ip[idx] = 1.0/(K(m, n)*sqrt((4.0*nd*nd - 1.0)*(nd*nd - md*md)));
		}
		iterate_odds!((m, n, idx) => in_plane_state(m, n, idx))(Mo, 0);
		iterate_evens!((m, n, idx) => in_plane_state(m, n, idx))(Me, total_odd_states);

		iterate_odds_sin!((m, n, idx) {
			adjoint_mat_sin[idx] = (-1.0)^^(n.to!double + 1.0);
		})(Mo, 0);

		iterate_evens_sin!((m, n, idx) {
			adjoint_mat_sin[idx] = (-1.0)^^(n.to!double + 1.0);
		})(Me, total_odd_sin_states);

		curr_state = 0;
		times[] = 0;
		average_inflow = 0.01;
		chi = 0;
		tau_c[0] = 0.001;
		tau_s[0] = 0.001;

		init_linear_field();
		simple_harmonic_solution(this, 0.0, 0.0);
	}

	@nogc auto find_bracket(double t) {
		
		// ordered_times[m] is stored in circular slot slot_offset + m
		immutable ptrdiff_t slot_offset = get_circular_index(curr_state) + 1;
		auto ordered_times = times[slot_offset..$].chain(times[0..slot_offset]);
		ptrdiff_t l = 0;
		ptrdiff_t R = time_history - 1;

		while(l <= R) {
			auto m = (l + R)/2;

			if(m == (time_history - 1)) {
				if(ordered_times[m] != t) {
					return -1;
				} else {
					return get_circular_index(slot_offset + m);
				}
			} else if ((ordered_times[m] <= t) && (ordered_times[m + 1] > t)) {
				return get_circular_index(slot_offset + m);
			} else if(ordered_times[m] <= t) {
				l = m + 1;
			} else if(ordered_times[m] > t) {
				R = m - 1;
			}
		}

		return -1;
	}

	/// find_bracket, first trying where t is if the stored times are evenly spaced.
	@nogc private ptrdiff_t bracket(double t) {
		immutable size_t newest = get_circular_index(curr_state), before = get_circular_index(newest + time_history - 1);
		immutable double back = (times[newest] - t)/(times[newest] - times[before]);
		if(back > 0 && back < time_history - 2) {
			immutable size_t m = get_circular_index(newest + 2*time_history - 1 - cast(size_t)back);
			if(times[m] <= t && times[get_circular_index(m + 1)] > t) return m;
		}
		return find_bracket(t);
	}

	/++
	 +	The states at times t, linear between the stored steps, in alpha and
	 +	beta, and the pressure coefficients they give, in a and b. Zero before
	 +	the first step; NaN where t is.
	 +/
	@nogc void interpolate_to_time(immutable Chunk t, ref Chunk[] alpha, ref Chunk[] a, ref Chunk[] beta, ref Chunk[] b) {
		bool all_nan = true;
		foreach(e; 0..chunk_size) all_nan = all_nan && isNaN(t[e]);
		if(all_nan) return;
		immutable size_t newest = get_circular_index(curr_state), nc = 2*total_states, ns = 2*total_sin_states;
		foreach(e; 0..chunk_size) {
			immutable ptrdiff_t lower = bracket(isNaN(t[e]) ? 0.0 : t[e]);
			if(lower < 0) {
				immutable double zero = 0*t[e];
				foreach(i; 0..nc) alpha[i][e] = zero;
				foreach(i; 0..ns) beta[i][e] = zero;
				continue;
			}
			immutable size_t upper = get_circular_index(lower + 1);
			immutable double dt = times[upper] - times[lower];
			const double* l = state_history[lower].ptr, u = state_history[upper].ptr, now = state_history[newest].ptr;
			const double* ls = steady_history[lower].ptr, us = steady_history[upper].ptr, nows = steady_history[newest].ptr;
			if(t[e] >= times[newest]) {
				foreach(i; 0..nc) alpha[i][e] = now[i] - nows[i];
				foreach(i; 0..ns) beta[i][e] = now[nc + i] - nows[nc + i];
			} else {
				immutable double w = (t[e] - times[lower])/dt;
				foreach(i; 0..nc) alpha[i][e] = (l[i] - ls[i]) + w*((u[i] - us[i]) - (l[i] - ls[i]));
				foreach(i; 0..ns) beta[i][e] = (l[nc + i] - ls[nc + i]) + w*((u[nc + i] - us[nc + i]) - (l[nc + i] - ls[nc + i]));
			}
		}
		void product(size_t n, size_t offset, double[][] M, const Chunk[] x, Chunk[] y) {
			foreach(i; 0..n) {
				double[chunk_size] sum = 0;
				foreach(k; 0..n) { immutable double m = M[i][k]; foreach(e; 0..chunk_size) sum[e] += m*x[offset + k][e]; }
				foreach(e; 0..chunk_size) y[offset + i][e] = sum[e];
			}
		}
		product(total_odd_states, 0, A_inv, alpha, a);
		product(total_odd_states, total_states, A_inv, alpha, a);
		product(total_odd_sin_states, 0, A_s_inv, beta, b);
		product(total_odd_sin_states, total_sin_states, A_s_inv, beta, b);
		foreach(o; 0..2) {
			foreach(i; total_odd_states..total_states) a[o*total_states + i] = alpha[o*total_states + i];
			foreach(i; total_odd_sin_states..total_sin_states) b[o*total_sin_states + i] = beta[o*total_sin_states + i];
		}
	}

	override @nogc double wake_skew() {
		return chi;
	}

	@nogc double get_average_inflow() {
		return average_inflow;
	}

	/// The blades' lift as the coefficients of the pressure modes, m + n odd.
	/// A pressure jump excites no mass source: the loads of the modes with
	/// m + n even stay zero (Morillo and Peters, J. Aircraft 39(5), 2002).
	package void compute_loading(RS)(auto ref RS rotor_state) {
		tau_c[] = 0;
		tau_s[] = 0;

		immutable tip_vel = rotor.radius*abs(omega);
		immutable v_inf = rotor_state.advance_ratio*tip_vel;

		import core.stdc.string : memcpy;
		foreach(b_idx, ref blade_state; rotor_state.blade_states) {

			// The loads are components in the blade's aerodynamic frame
			// (see aerodynamic_frame), not in a blade frame that may also be
			// rotated about the span.
			immutable AerodynamicFrame aero_frame = blade_state.load_frame.frame;

			foreach(c_idx, ref chunk; rotor.blades[b_idx].chunks) {
				auto blade_frame_forces = Vector!(4, Chunk)(0);
				blade_frame_forces[0][] = blade_state.chunks[c_idx].dC_R[];
				blade_frame_forces[1][] = -blade_state.load_frame.rotation_sign*blade_state.chunks[c_idx].dC_Db[];
				blade_frame_forces[2][] = blade_state.chunks[c_idx].dC_T[];

				auto global_frame_forces = aero_frame.to_global*blade_frame_forces;
				//auto rotor_frame_forces = rotor.frame.parent.global_matrix.inverse.get()*global_frame_forces;
				//auto rotor_frame_forces = rotor.frame.parent.inverse_global_matrix*global_frame_forces;
				auto rotor_frame_forces = local_frame.parent.inverse_global_matrix*global_frame_forces;
				forces_scratch[c_idx][] = rotor_frame_forces[2][];

				
				Chunk nu = 1.0 - chunk.r[]*chunk.r[];
				nu_scratch[c_idx][] = sqrt(nu);
			}

			size_t sin_idx = 0;
			iterate_odds!(
				(m, n, idx) {
					immutable double scale = load_scale(m);
					foreach(c_idx, ref chunk; rotor.blades[b_idx].chunks) {
						// xi is along the blade frame's y, which leads the blade's
						// azimuth for either direction of rotation.
						immutable Chunk psi_r = atan2(chunk.xi, chunk.r);
						immutable Chunk mpsi = m.to!double*(freestream_azimuth - blade_state.azimuth - psi_r[]);

						Chunk cos_mpsi;
						Chunk sin_mpsi;
						if(m == 0) {
							cos_mpsi[] = scale;
							sin_mpsi[] = 0;
						} else {
							immutable Chunk[2] sin_cos = sincos(mpsi)[];
							cos_mpsi[] = scale*sin_cos[1][];
							sin_mpsi[] = scale*sin_cos[0][];
						}

						// Chunk nu = 1.0 - chunk.r[]*chunk.r[];
						// nu = sqrt(nu);

						// auto blade_frame_forces = Vector!(4, Chunk)(0);
						// blade_frame_forces[2][] = blade_state.chunks[c_idx].dC_T[];

						// auto global_frame_forces = rotor.blades[b_idx].frame.global_matrix*blade_frame_forces; //back corrected!!
						// auto rotor_frame_forces = rotor.frame.parent.inverse_global_matrix*global_frame_forces; //back corrected!!

						//immutable Chunk Pmn = associated_legendre_polynomial_nh(m, n, nu, P_coefficients_nh[idx]);
						immutable Chunk Pmn = associated_legendre_polynomial_nh(m, n, nu_scratch[c_idx][], P_coefficients_nh[idx]);

						//writeln("rotor_frame_forces[2][]: ", rotor_frame_forces[2][]);
						//blade_scratch[c_idx][] = rotor_frame_forces[2][]*Pmn[]*cos_mpsi[];
						blade_scratch[c_idx][] = forces_scratch[c_idx][]*Pmn[]*cos_mpsi[];

						if(m != 0) {
							//blade_scratch_s[c_idx][] = rotor_frame_forces[2][]*Pmn[]*sin_mpsi[];
							blade_scratch_s[c_idx][] = forces_scratch[c_idx][]*Pmn[]*sin_mpsi[];
						}
					}

					tau_c[idx] += integrate_trapaziodal(blade_scratch, rotor.blades[b_idx]);

					if(m != 0) {
						tau_s[sin_idx] += integrate_trapaziodal(blade_scratch_s, rotor.blades[b_idx]);
						sin_idx++;
					}
				}
			)(Mo, 0);
		}
	}

	/// How far back march_adjoint recomputes the adjoint states, and how far
	/// past now it starts, in rotor revolutions.
	private enum double adjoint_window = 12.0;
	private enum double adjoint_lead = 3.0; /// ditto

	/// Sets a, n by n, to A = damping*rest*scale of the equation x' = -A x + load.
	private void system_matrix(double[] a, double[][] damping, double[][] rest, double scale, int n) {
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, scale, damping[0].ptr, n, rest[0].ptr, n, 0.0, a.ptr, n);
	}

	/// Inverts a, n by n, in place. False if it is singular.
	private bool invert(double[] a, int n) {
		return LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, a.ptr, n, adjoint_ipiv.ptr) == 0
			&& LAPACKE_dgetri(LAPACK_ROW_MAJOR, n, a.ptr, n, adjoint_ipiv.ptr) == 0;
	}

	/// Sets step to (I + h/2 A)^-1 for the trapezoidal rule. For x' = -A x + g it
	/// gives the next x as 2 z - x, with z = step*(x + h/4 (g + g_next)).
	///
	/// It is implicit: where the states decay by themselves, every eigenvalue mu
	/// of A having Re(mu) > 0, each is multiplied by (1 - h mu/2)/(1 + h mu/2) a
	/// step, less than one in size at any h. (An explicit Euler step holds only
	/// up to h = 2 Re(mu)/|mu|^2.) For a load that turns n times a revolution it
	/// is the exact solution at the frequency (2/h) tan(n h/2), n to within
	/// (n h)^2/12.
	private void trapezoidal_step(double[] step, double[][] damping, double[][] rest, double scale, double h, int n) {
		if(n == 0) return;
		system_matrix(step, damping, rest, scale, n);
		step[] *= 0.5*h;
		foreach(i; 0..n) {
			step[i*n + i] += 1.0;
		}
		if(!invert(step, n)) throw new Exception(text("the step of the Huang-Peters inflow's states of order (", Mo, ", ", Me, ") has no solution at step ", curr_state + 1, ", with steps of ", h*180.0/PI, " deg of rotation, advance ratio ", advance_ratio, " and axial advance ratio ", axial_advance_ratio, ": check the rotor's loads and speed, or lower d_psi"));
	}

	/// Steps the states from the slot curr_state to the next, for the loading in
	/// tau_c and tau_s at the new time and that of the last step at the old one.
	private void step_states(double h) {
		const double[] now = state_history[get_circular_index(curr_state)];
		double[] next = state_history[get_circular_index(curr_state + 1)];
		void step(double[] matrix, double[][] damping, double[][] rest, const double[] tau, const double[] last_tau, int n, size_t at) {
			trapezoidal_step(matrix, damping, rest, 1.0, h, n);
			foreach(i; 0..n) {
				double load = 0;
				foreach(j; 0..n) {
					load += damping[i][j]*(tau[j] + last_tau[j]);
				}
				step_work[i] = now[at + i] + 0.25*h*load;
			}
			cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, matrix.ptr, n, step_work.ptr, 1, 0.0, next.ptr + at, 1);
			foreach(i; 0..n) {
				next[at + i] = 2.0*next[at + i] - now[at + i];
			}
		}
		step(state_step_c, M_c_inv_D, VLM_c, tau_c, last_tau_c, total_states, 0);
		step(state_step_s, M_s_inv_D, VLM_s, tau_s, last_tau_s, total_sin_states, 2*total_states);
	}

	/// Keeps the load of the adjoint equation at the time of a slot, for the
	/// loading in tau_c and tau_s and the slot's states.
	///
	/// The states obey M alpha' = tau - V y, y = L^-1 M alpha (V_T for the mean
	/// state). About the mass flow V_0 at the time the adjoint is wanted, that is
	/// M alpha' + V_0 y = (tau - V y) + V_0 y, and the adjoint takes the load on
	/// the right multiplied by (-1)^(n+1). The two parts are kept apart because
	/// V_0 is not known yet. y is taken from the unscaled LM_c and LM_s, so that
	/// nothing is divided by a mass flow that may be zero.
	private void record_adjoint_load(long slot) {
		immutable ix = get_circular_index(slot);
		if(adjoint_load[ix] is null) {
			adjoint_load[ix] = new double[total_states + total_sin_states];
			adjoint_load_y[ix] = new double[total_states + total_sin_states];
		}
		auto load = adjoint_load[ix];
		auto load_y = adjoint_load_y[ix];
		load[] = 0;
		load_y[] = 0;
		void record(const double[] x, const double[] tau, double[][] rest, double[][] scaled_rest, double[][] damping, const double[] signs, size_t at) {
			foreach(j; 0..x.length) {
				double y = 0, scaled_y = 0;
				foreach(k; 0..x.length) {
					y += rest[j][k]*x[k];
					scaled_y += scaled_rest[j][k]*x[k];
				}
				foreach(i; 0..x.length) {
					immutable double g = damping[i][j]*signs[j];
					load[at + i] += g*(tau[j] - scaled_y);
					load_y[at + i] += g*y;
				}
			}
		}
		const double[] state = state_history[ix];
		record(state[0..total_states], tau_c, LM_c, VLM_c, M_c_inv_D, adjoint_mat, 0);
		record(state[2*total_states..2*total_states + total_sin_states], tau_s, LM_s, VLM_s, M_s_inv_D, adjoint_mat_sin, total_states);
	}

	/// The adjoint states, over the last adjoint_window revolutions.
	///
	/// They solve the equation of the states with the sign of the time
	/// derivative reversed (Huang's eq. 3.27; Fei, "A Rigorous Solution for
	/// Finite-State Inflow throughout the Flowfield", Ph.D. dissertation, Washington
	/// University in St. Louis, 2013, eq. 4.41), which is stable only backward
	/// in time, so they are marched back from now at every step. The march
	/// starts adjoint_lead revolutions ahead of now, with the loads of the last
	/// revolution repeated, from the steady adjoint of their mean (see
	/// steady_adjoint_start). For a steady load that start is exact, and the
	/// march has only the periodic part to settle; a start of zero is not
	/// settled after adjoint_lead revolutions at low V. An error in the start
	/// cancels out of the flow below the disk only for steady loads, since the
	/// composition there takes the adjoint states at two times.
	///
	/// Call after the step to curr_state + 1, before curr_state is advanced.
	private void march_adjoint(double h) {
		immutable int N = total_states;
		immutable int S = total_sin_states;

		// The step back, with A = M^-1 D V_0 L^-1 M from the unscaled LM_c and
		// LM_s of the last step.
		trapezoidal_step(adjoint_step_c, M_c_inv_D, LM_c, convection_speed, h, N);
		trapezoidal_step(adjoint_step_s, M_s_inv_D, LM_s, convection_speed, h, S);

		immutable long revolution = max(1L, lround(2.0*PI/h));
		immutable long now = curr_state + 1;
		immutable long first = max(0L, now - lround(adjoint_window*revolution), now - time_history + 2);

		// The load at slot k, those past now repeated from the last revolution.
		void load_at(long k, double[] load) {
			if(k > now) {
				k -= revolution*((k - now + revolution - 1)/revolution);
				k = max(k, first);
			}
			immutable ix = get_circular_index(k);
			load[] = adjoint_load[ix][] + convection_speed*adjoint_load_y[ix][];
		}

		steady_adjoint_start(max(first, now - revolution + 1));
		immutable long last = now + lround(adjoint_lead*revolution);
		double[] load = adjoint_load_now, load_next = adjoint_load_next;
		load_at(last + 1, load_next);
		for(long k = last; k >= first; k--) {
			// adjoint_next is at k + 1; step back to k.
			load_at(k, load);
			step_work[] = adjoint_next[] + (0.25*h)*(load[] + load_next[]);
			cblas_dgemv(CblasRowMajor, CblasNoTrans, N, N, 1.0, adjoint_step_c.ptr, N, step_work.ptr, 1, 0.0, adjoint_now.ptr, 1);
			cblas_dgemv(CblasRowMajor, CblasNoTrans, S, S, 1.0, adjoint_step_s.ptr, S, step_work.ptr + N, 1, 0.0, adjoint_now.ptr + N, 1);
			// Element by element: LDC 1.43 can get x[] = a[] - x[] wrong at -O3.
			foreach(i, ref next; adjoint_next) next = 2.0*adjoint_now[i] - next;
			swap(load, load_next);

			if(k <= now) {
				auto state = state_history[get_circular_index(k)];
				state[N..2*N] = adjoint_next[0..N];
				state[2*N + S..2*N + 2*S] = adjoint_next[N..$];
			}
		}
	}

	/// Sets adjoint_next to the steady solution of the adjoint equation, A x =
	/// load, for the mean of the loads of the slots `from` to curr_state + 1,
	/// which the march repeats ahead of now. Zero if A is singular or the
	/// solution is not finite.
	private void steady_adjoint_start(long from) {
		adjoint_mean_load[] = 0;
		foreach(slot; from..curr_state + 2) {
			immutable ix = get_circular_index(slot);
			adjoint_mean_load[] += adjoint_load[ix][] + convection_speed*adjoint_load_y[ix][];
		}
		adjoint_mean_load[] /= (curr_state + 2 - from).to!double;

		void solve(double[] work, double[][] damping, double[][] rest, int n, size_t at) {
			if(n == 0) return;
			double[] x = adjoint_next[at..at + n];
			system_matrix(work, damping, rest, convection_speed, n);
			if(invert(work, n)) {
				cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, work.ptr, n, adjoint_mean_load.ptr + at, 1, 0.0, x.ptr, 1);
				if(x.all!(v => v.isFinite)) return;
			}
			x[] = 0;
		}
		solve(adjoint_start_c, M_c_inv_D, LM_c, total_states, 0);
		solve(adjoint_start_s, M_s_inv_D, LM_s, total_sin_states, total_states);
	}

	/// Takes the states, for the loading in tau_c and tau_s, over h radians of
	/// rotor rotation, and then the adjoint states up to the new time.
	package void advance_states(double h) {
		// The first loading is at time zero.
		immutable double time = curr_state == 0 ? 0.0 : times[get_circular_index(curr_state)] + h;

		times[get_circular_index(curr_state + 1)] = time;

		build_vlm_matrix(this, advance_ratio, axial_advance_ratio);
		// The first loading is taken to have acted before it too.
		immutable bool first_step = adjoint_load[get_circular_index(curr_state)] is null;
		if(first_step) {
			last_tau_c[] = tau_c[];
			last_tau_s[] = tau_s[];
			record_adjoint_load(curr_state);
		}
		step_states(h);
		// Stops states out of all proportion, from loads that are not finite or
		// a flow in which the states grow by themselves.
		void bounded(bool adjoint) {
			foreach(i, value; state_history[get_circular_index(curr_state + 1)]) {
				immutable bool of_states = i < total_states || (i >= 2*total_states && i < 2*total_states + total_sin_states);
				if(of_states != adjoint && !(abs(value) < diverged_state)) throw new Exception(text("the Huang-Peters inflow's ", adjoint ? "adjoint " : "", "states of order (", Mo, ", ", Me, ") are not finite or have diverged at step ", curr_state + 1, ", with steps of ", h*180.0/PI, " deg of rotation, advance ratio ", advance_ratio, " and axial advance ratio ", axial_advance_ratio, ": check the rotor's loads and speed, or lower d_psi"));
			}
		}
		bounded(false);
		record_adjoint_load(curr_state + 1);
		last_tau_c[] = tau_c[];
		last_tau_s[] = tau_s[];

		alpha = state_history[get_circular_index(curr_state + 1)][0..total_states];
		beta = state_history[get_circular_index(curr_state + 1)][2*total_states..2*total_states + total_sin_states];

		// Get MD state variables
		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_states, total_odd_states, 1.0, A_inv[0].ptr, total_odd_states, alpha.ptr, 1, 0.0, a.ptr, 1);

		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_sin_states, total_odd_sin_states, 1.0, A_s_inv[0].ptr, total_odd_sin_states, beta.ptr, 1, 0.0, b.ptr, 1);

		a[total_odd_states..$] = alpha[total_odd_states..$];
		b[total_odd_sin_states..$] = beta[total_odd_sin_states..$];

		LM_c_scratch[] *= alpha[];

		immutable alpha_0_1 = LM_c_scratch.sum;

		average_inflow = mean_inflow_scale*alpha_0_1;

		march_adjoint(h);
		bounded(true);
		average_loads(h);
		split_states(get_circular_index(curr_state + 1));
		linear_field.keep(h, convection_speed, wake_revolutions);

		lambda = state_history[get_circular_index(curr_state + 1)][total_states..2*total_states];
		lambda_s = state_history[get_circular_index(curr_state + 1)][2*total_states + total_sin_states..$];

		// Get MD adjoint variables
		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_states, total_odd_states, 1.0, A_inv[0].ptr, total_odd_states, lambda.ptr, 1, 0.0, delta.ptr, 1);

		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_sin_states, total_odd_sin_states, 1.0, A_s_inv[0].ptr, total_odd_sin_states, lambda_s.ptr, 1, 0.0, delta_s.ptr, 1);
		
		delta[total_odd_states..$] = lambda[total_odd_states..$];
		delta_s[total_odd_sin_states..$] = lambda_s[total_odd_sin_states..$];

		curr_state++;
	}

	/// Turn the frame's x axis upstream, whichever way the freestream crosses
	/// the disk: from the frame's -x, about its -z, to the freestream in the
	/// plane of the disk.
	package void face_freestream(Vec4 freestream) {
		immutable flow = local_frame.inverse_global_matrix*freestream;
		if(hypot(flow[0], flow[1]) > 1.0e-9*abs(omega*rotor.radius)) {
			immutable double turn = atan2(flow[1], -flow[0]);
			local_frame.rotate(Vec3(0, 0, -1), turn);
			local_frame.update(local_frame.parent.global_matrix);
			freestream_azimuth += turn;
		}
	}

	override void update(AircraftStateT!AC ac_state, WakeT!AC wake, double dt) {
		omega = rotor_input.angular_velocity;
		
		immutable t_scale = abs(omega);

		auto rotor_state = ac_state.rotor_states[].filter!(rs => rs.inflow_model.frame == this.frame).front;
		size_t own_rotor = 0;
		foreach(r_idx, ref rs; ac_state.rotor_states) {
			if(rs.inflow_model.frame == this.frame) own_rotor = r_idx;
		}

		face_freestream(ac_state.freestream);
		global_inverse = local_frame.inverse_global_matrix;

		immutable inflow_local_freestream = local_frame.inverse_global_matrix * ac_state.freestream;
		
		advance_ratio = abs(inflow_local_freestream[0])/abs(rotor_input.angular_velocity*rotor.radius);
		axial_advance_ratio = inflow_local_freestream[2]/abs(rotor_input.angular_velocity*rotor.radius);

		immutable double w_coupling = hover_weight;
		if(w_coupling > 0.0 && ac_state.rotor_states.length > 1) {
			interference_through_flow += interference_relaxation*(interference_inflow(ac_state) - interference_through_flow);
			axial_advance_ratio += w_coupling*interference_through_flow;
		}

		compute_loading(rotor_state);

		advance_states(dt*t_scale);

		if(streamtube_mapping) {
			streamtube.update(this, wake.rotor_wakes[own_rotor], abs(omega)*dt);
		}
	}

	/// The sum over the other rotors of the disk-area mean of their axial induced velocity over
	/// this disk (positive down through it, as the inflow), in this rotor's
	/// tip speeds.
	private double interference_inflow(AS)(auto ref AS ac_state) {
		enum size_t n_r = 12, n_psi = 12, n = n_r*n_psi;
		double total = 0;
		foreach(ref other; ac_state.rotor_states) {
			if(other.inflow_model is null || other.inflow_model.frame == this.frame) continue;
			double sum = 0, weights = 0;
			for(size_t k0 = 0; k0 < n; k0 += chunk_size) {
				auto p = Vector!(4, Chunk)(1);
				Chunk w = 0;
				foreach(e; 0..chunk_size) {
					immutable size_t k = (k0 + e) % n;
					immutable double r = ((k % n_r) + 0.5)/n_r, psi = 2.0*PI*(k/n_r)/n_psi;
					p[0][e] = r*rotor.radius*cos(psi);
					p[1][e] = r*rotor.radius*sin(psi);
					p[2][e] = 0;
					// Area weights; lanes past the last point count for nothing.
					w[e] = k0 + e < n ? r : 0;
				}
				immutable there = other.inflow_model.frame.inverse_global_matrix*(local_frame.global_matrix*p);
				auto v = other.inflow_model.induced_velocity_at(there);
				v[3][] = 0;
				immutable v_here = local_frame.inverse_global_matrix*(other.inflow_model.frame.global_matrix*v);
				foreach(e; 0..chunk_size) {
					if(!isFinite(v_here[2][e])) continue;
					sum += w[e]*v_here[2][e];
					weights += w[e];
				}
			}
			if(weights > 0) total += sum/weights;
		}
		return total/abs(omega*rotor.radius);
	}

	override void update_wing_circulation(WingStateT!AC wing_state){
		
	}

	override void update_wing_dC_L(WingStateT!AC wing_state){
		
	}

	override InducedVelocities compute_wing_induced_vel_on_blade(immutable Chunk x, immutable Chunk y, immutable Chunk z){
		InducedVelocities ret;
		Chunk zeros = 0.0;

		ret.v_x[] = zeros;
		ret.v_y[] = zeros;
		ret.v_z[] = zeros;

		return ret;
	}

	override Chunk inflow_at(immutable Vector!(4, Chunk) xyz) {
		return axial_inflow_at(model_coordinates(xyz[0], xyz[1], xyz[2]));
	}

	/// With in_plane_velocities set, the in-plane components as well as the
	/// axial one; with the streamtube map, by in_plane_weight.
	/// The components share one coordinate transform and, below the disk,
	/// one interpolation of the delayed states.
	///
	/// The map's axial velocity is the mean around the disk, without what the
	/// loads change by over a revolution. Its in-plane velocity is that of the
	/// steady loads then, as one without the other would not conserve mass, and
	/// is scaled by the mapped axial velocity over the steady loads' own, which
	/// keeps the streamlines. Over the whole axial velocity, small or upward in
	/// places near the blades, the wake of a hovering rotor could run away.
	override Vector!(4, Chunk) induced_velocity_at(immutable Vector!(4, Chunk) xyz) {
		auto v = Vector!(4, Chunk)(0);
		immutable Chunk[3] c = model_coordinates(xyz[0], xyz[1], xyz[2]);
		immutable double w_ip = in_plane_weight;
		Chunk map_share = 0.0;
		bool any_mapped = false, all_mapped = true;
		foreach(e; 0..chunk_size) {
			if(streamtube_mapping) map_share[e] = streamtube.blend(c[2][e]);
			if(map_share[e] > 0.0) any_mapped = true;
			if(!(map_share[e] >= 1.0)) all_mapped = false;
		}

		if(!all_mapped) {
			v[2][] = model_axial_inflow_at(c)[];
			if(w_ip > 0.0) {
				immutable Chunk[2] v_xy = in_plane_inflow_at(c, true);
				v[0][] = w_ip*v_xy[0][];
				v[1][] = w_ip*v_xy[1][];
			}
		}
		if(any_mapped) {
			immutable double tip_speed = abs(omega*rotor.radius);
			// Without in_plane_velocities all of the in-plane velocity is the
			// map's, and in_plane_weight is the map's weight already.
			immutable double in_plane_share = in_plane_velocities ? 1.0 : 1.0/streamtube.weight;
			foreach(e; 0..chunk_size) {
				immutable double b = map_share[e];
				if(b == 0.0) continue;
				immutable double x = c[0][e], y = c[1][e], z = c[2][e];
				if(x.isNaN || y.isNaN) {
					foreach(k; 0..3) v[k][e] = double.nan;
					continue;
				}
				double[3] steady = void;
				linear_field.velocity!(0, 3)(x, y, z, steady);
				immutable double mapped = streamtube.mapped_axial(sqrt(x*x + y*y), z);
				immutable double ratio = steady[2] > 1.0e-3 ? fmin(1.5, fmax(0.0, mapped/steady[2])) : 1.0;
				immutable double b_ip = b*in_plane_share;
				foreach(k; 0..2) v[k][e] = (1.0 - b_ip)*v[k][e] + b_ip*w_ip*tip_speed*ratio*steady[k];
				v[2][e] = (1.0 - b)*v[2][e] + b*tip_speed*mapped;
			}
		}
		return v;
	}

	/// The x and y components of the induced velocity at xyz, both in the
	/// inflow frame; inflow_at gives the z component. They are the gradient of
	/// the model's velocity potentials (see compute_velocities_md_in_plane).
	Chunk[2] in_plane_inflow_at(immutable Vector!(4, Chunk) xyz) {
		return in_plane_inflow_at(model_coordinates(xyz[0], xyz[1], xyz[2]), false);
	}

	/// ditto, at model coordinates c; delayed_states_ready as for
	/// in_plane_inflow_at_impl.
	private Chunk[2] in_plane_inflow_at(immutable Chunk[3] c, bool delayed_states_ready) {
		// Past a 90 deg skew the pressure is odd in z, so in the mirrored
		// field the in-plane components change sign where the axial one does
		// not.
		immutable double scale = (up_flow ? -1.0 : 1.0)*abs(omega*rotor.radius);

		Chunk[2] V = in_plane_inflow_at_impl(this, c[0], c[1], c[2], delayed_states_ready);
		V[0][] *= scale;
		V[1][] *= scale;
		return V;
	}

	Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z, immutable Chunk x_e, double angle_of_attack) {
		return axial_inflow_at(model_coordinates(x, y, z));
	}

	@nogc Chunk inflow_at(immutable Chunk r, immutable double cos_azimuth, immutable double sin_azimuth) {
		Chunk i;
		return i;
	}
}

version(unittest) private HuangPetersInflow test_huang_peters(long Mo = 4, long Me = 2) {
	import opencopter.aircraft;

	enum elements = 48;
	auto root = new Frame(Vec3(0, 0, 1), 0.0, Vec3(0, 0, 0), null, "root", FrameType.aircraft);
	auto rotor = new RotorGeometry(4, Vec3(0, 0, 0), 2.0, 0.1);
	rotor.frame = new Frame(Vec3(1, 0, 0), 0.0, Vec3(0, 0, 0), root, "rotor", FrameType.rotor);
	root.children ~= rotor.frame;
	foreach(ref blade; rotor.blades) {
		blade.chunks = new BladeGeometryChunk[elements/chunk_size];
		blade.set_geometry_array!"r"(generate_radius_points(elements, 0.2));
		auto xi = new double[elements];
		xi[] = 0;
		blade.set_geometry_array!"xi"(xi);
	}
	auto input = new RotorInputState;
	input.angular_velocity = 109.12;
	return new HuangPetersInflow(Mo, Me, rotor, input, (PI/180.0)/109.12);
}

unittest {
	// simple_harmonic_solution's sine states solve VLM_s beta = tau_s.
	auto hp = test_huang_peters();
	hp.tau_c[] = 0;
	hp.tau_s[] = 0;
	hp.tau_s[0] = 0.001;
	hp.tau_s[1] = 0.0007;
	hp.average_inflow = 0.05;
	immutable double mu = 0.15;
	immutable double mu_z = 0.0;
	// The solution inverts VLM_s in place, so keep a copy to check the residual.
	hp.build_vlm_matrix(mu, mu_z);
	immutable n = hp.total_sin_states;
	auto VLM_s = hp.VLM_s.map!(row => row.dup).array;
	hp.simple_harmonic_solution(mu, mu_z);
	double residual = 0;
	double size = 0;
	foreach(i; 0..n) {
		immutable double lhs = iota(n).map!(j => VLM_s[i][j]*hp.beta[j]).sum;
		residual = fmax(residual, abs(lhs - hp.tau_s[i]));
		size = fmax(size, abs(hp.tau_s[i]));
	}
	assert(residual < 1.0e-12*size);
}

unittest {
	// find_bracket picks the right circular slot after the history wraps.
	auto hp = test_huang_peters();
	enum slots = 16;
	enum last = 40;
	hp.time_history = slots;
	hp.times = new double[slots];
	foreach(s; last - slots + 1..last + 1) {
		hp.times[hp.get_circular_index(s)] = 0.1*s;
	}
	hp.curr_state = last;
	foreach(s; last - slots + 1..last) {
		assert(hp.find_bracket(0.1*s + 0.05) == hp.get_circular_index(s));
	}
}

unittest {
	// Past a 90 deg wake skew (net flow up through the disk) the influence
	// coefficients are those of the mirrored skew 180 deg - chi, while the
	// reported skew stays the true one.
	immutable double mu = 0.4;
	immutable double mu_z = 0.4/tan(60.0*PI/180.0);
	auto down = test_huang_peters();
	down.average_inflow = 1.0e-30;
	down.build_vlm_matrix(mu, mu_z);
	auto up = test_huang_peters();
	up.average_inflow = 1.0e-30;
	up.build_vlm_matrix(mu, -mu_z);
	assert(isClose(down.wake_skew, 60.0*PI/180.0, 1.0e-12));
	assert(isClose(up.wake_skew, 120.0*PI/180.0, 1.0e-12));
	foreach(i; 0..up.total_states) {
		foreach(j; 0..up.total_states) {
			assert(isClose(up.L_c[i][j], down.L_c[i][j], 1.0e-10, 1.0e-13));
		}
	}
	foreach(i; 0..up.total_sin_states) {
		foreach(j; 0..up.total_sin_states) {
			assert(isClose(up.L_s[i][j], down.L_s[i][j], 1.0e-10, 1.0e-13));
		}
	}
}

unittest {
	// The states stay bounded and settle on the steady solution with net
	// up-flow through the disk at high advance ratio (a 113 deg wake skew).
	// Continuing the influence coefficients past 90 deg instead, L is
	// singular near 105 deg for these harmonics and this march diverges.
	auto hp = test_huang_peters();
	immutable double mu = 0.46;
	immutable double mu_z = -0.2;
	immutable double dt = PI/180.0;
	hp.tau_c[] = 0;
	hp.tau_s[] = 0;
	hp.tau_c[0] = 0.002;
	hp.tau_c[1] = 0.0005;
	hp.tau_s[0] = 0.0005;
	immutable n = hp.total_states;
	immutable n_s = hp.total_sin_states;
	hp.omega = 109.12;
	hp.advance_ratio = mu;
	hp.axial_advance_ratio = mu_z;
	foreach(step; 0..6000) {
		// The mean inflow follows the new states.
		hp.advance_states(dt);
		assert(hp.state_history[hp.get_circular_index(hp.curr_state)].all!(v => abs(v) < 100.0));
	}
	assert(hp.wake_skew > 100.0*PI/180.0);
	auto marched = hp.state_history[hp.get_circular_index(hp.curr_state)].dup;
	hp.simple_harmonic_solution(mu, mu_z);
	immutable size = hp.alpha.map!(v => abs(v)).maxElement;
	foreach(k; 0..n) {
		assert(abs(marched[k] - hp.alpha[k]) < 1.0e-6*size);
	}
	foreach(k; 0..n_s) {
		assert(abs(marched[2*n + k] - hp.beta[k]) < 1.0e-6*size);
	}
}

unittest {
	// The off-disk field with the wake leaving upward is the mirror image in
	// the disk plane of the field with the wake leaving downward at the
	// mirrored skew, for the same loading.
	immutable double mu = 0.4;
	immutable double mu_z = 0.4/tan(70.0*PI/180.0);
	HuangPetersInflow steady(double axial) {
		auto hp = test_huang_peters();
		hp.tau_c[] = 0;
		hp.tau_s[] = 0;
		hp.tau_c[0] = 0.002;
		hp.tau_c[1] = 0.0005;
		hp.tau_s[0] = 0.0005;
		hp.advance_ratio = mu;
		hp.axial_advance_ratio = axial;
		hold_steady_solution(hp, mu, axial, 1.0e-30);
		return hp;
	}
	auto down = steady(mu_z);
	auto up = steady(-mu_z);
	assert(up.wake_skew > 0.5*PI);
	immutable double R = 2.0;
	immutable Chunk x_e = 0;
	size_t nonzero = 0;
	foreach(z_n; [-0.6, -0.2, 0.2, 0.6]) {
		foreach(y_n; [-0.4, 0.3]) {
			immutable Chunk x = iota(chunk_size).map!(i => R*(-1.7 + 3.4*i/(chunk_size - 1.0))).staticArray!Chunk;
			immutable Chunk y = R*y_n;
			immutable Chunk z = R*z_n;
			immutable Chunk z_m = -R*z_n;
			immutable v_down = down.inflow_at(x, y, z, x_e, 0.0);
			immutable v_up = up.inflow_at(x, y, z_m, x_e, 0.0);
			foreach(c; 0..chunk_size) {
				assert(v_down[c].isFinite);
				assert(isClose(v_up[c], v_down[c], 1.0e-9, 1.0e-12));
				if(abs(v_down[c]) > 1.0e-6) nonzero++;
			}
		}
	}
	assert(nonzero > 0);
}

unittest {
	// The field turns over from a wake leaving downward to one leaving upward
	// without a jump.
	import std.format : format;
	immutable double mu = 0.2;
	immutable double R = 2.0;
	immutable Chunk x = iota(chunk_size).map!(i => R*(-1.7 + 3.4*i/(chunk_size - 1.0))).staticArray!Chunk;
	immutable Chunk y = 0.3*R;
	// Velocities at a skew near `skew`, held steady with the same loads.
	Chunk[3][] field(double skew) {
		auto hp = test_huang_peters();
		hp.tau_c[] = 0;
		hp.tau_s[] = 0;
		hp.tau_c[0] = 0.002;
		hp.tau_c[1] = 0.0005;
		hp.tau_s[0] = 0.0005;
		hp.advance_ratio = mu;
		hp.axial_advance_ratio = 0;
		hold_steady_solution(hp, mu, 0.0, 1.0e-30);
		immutable double axial = mu/tan(skew*PI/180.0) - hp.average_inflow;
		hp.axial_advance_ratio = axial;
		hold_steady_solution(hp, mu, axial, 1.0e-30);
		assert(abs(hp.wake_skew*180.0/PI - skew) < 0.05);
		Chunk[3][] v;
		foreach(z_n; [-0.2, -0.05, 0.05, 0.2]) {
			immutable Chunk z = R*z_n;
			immutable Chunk[2] in_plane = hp.in_plane_inflow_at(Vector!(4, Chunk)(x, y, z, z));
			immutable Chunk x_e = 0;
			v ~= [in_plane[0], in_plane[1], hp.inflow_at(x, y, z, x_e, 0.0)];
		}
		return v;
	}
	double largest_change(Chunk[3][] a, Chunk[3][] b) {
		double change = 0, size = 0;
		foreach(i; 0..a.length) foreach(k; 0..3) foreach(c; 0..chunk_size) {
			assert(a[i][k][c].isFinite && b[i][k][c].isFinite);
			change = max(change, abs(a[i][k][c] - b[i][k][c]));
			size = max(size, abs(a[i][k][c]));
		}
		return change/size;
	}
	foreach(skew; [89.0, 90.0, 91.0]) {
		immutable double change = largest_change(field(skew - 0.01), field(skew + 0.01));
		assert(change < 0.05, format!"the field jumps by %s at a skew of %s deg"(change, skew));
	}
}

unittest {
	// With thrust_scaled_loads, blade loads give the mean inflow and the
	// far wake that momentum theory asks of their thrust, whatever the radial
	// distribution and the harmonics of the blades. The loads of the states
	// are 2/pi of that without it.
	import opencopter.aircraft : BladeLoadFrame;
	static struct TestChunk { Chunk dC_T; Chunk dC_R = 0; Chunk dC_Db = 0; }
	static struct TestBlade { BladeLoadFrame* load_frame; TestChunk[] chunks; double azimuth; }
	static struct TestRotor { double advance_ratio = 0; TestBlade[] blade_states; }

	immutable double mu_z = 0.04;
	double[2] far;
	foreach(on; 0..2) {
		auto hp = test_huang_peters(6, 4);
		hp.omega = 109.12;
		hp.thrust_scaled_loads = on == 1;
		TestRotor loads;
		double C_T = 0;
		foreach(b_idx; 0..4) {
			TestBlade blade = { load_frame: new BladeLoadFrame, azimuth: 0.3 + 0.5*PI*b_idx };
			auto dC_T = new Chunk[hp.rotor.blades[b_idx].chunks.length];
			foreach(c_idx, ref chunk; hp.rotor.blades[b_idx].chunks) {
				TestChunk test_chunk;
				foreach(k; 0..chunk_size) {
					immutable double r = chunk.r[k];
					test_chunk.dC_T[k] = 0.01*r*r*sqrt(1.0 - r*r);
				}
				dC_T[c_idx] = test_chunk.dC_T;
				blade.chunks ~= test_chunk;
			}
			C_T += integrate_trapaziodal(dC_T, hp.rotor.blades[b_idx]);
			loads.blade_states ~= blade;
		}
		hp.compute_loading(loads);
		if(on == 1) assert(isClose(abs(hp.tau_c[0]), 0.25*sqrt(3.0)*C_T, 1.0e-9));
		// Lift is a pressure jump: it excites no mass source.
		assert(hp.tau_c[hp.total_odd_states..$].all!(tau => tau == 0.0));
		assert(hp.tau_s[hp.total_odd_sin_states..$].all!(tau => tau == 0.0));
		immutable double load_sign = sgn(hp.tau_c[0]);
		hp.tau_c[] *= load_sign;
		hp.tau_s[] *= load_sign;

		// The steady mean inflow lambda, from lambda (mu_z + lambda) = C_T/2.
		immutable double lambda = 0.5*(-mu_z + sqrt(mu_z*mu_z + 2.0*C_T));
		hold_steady_solution(hp, 0.0, mu_z, lambda);
		immutable double V_T = mu_z + lambda;
		immutable double mean_inflow = hp.mean_inflow_scale*iota(hp.total_states).map!(k => hp.LM_c_scratch[k]*hp.alpha[k]).sum;
		assert(isClose(mean_inflow, C_T/(2.0*V_T), on == 1 ? 1.0e-6 : 0.06));

		// Mean axial velocity over the wake far below the disk.
		immutable Chunk z = 6.0;
		double sum = 0;
		foreach(i; 0..16) {
			foreach(j; 0..20) {
				immutable double r = (j + 0.5)/20.0;
				immutable Chunk x = r*cos(2.0*PI*i/16.0), y = r*sin(2.0*PI*i/16.0);
				sum += 2.0*r/(16.0*20.0)*inflow_at_impl(hp, x, y, z)[0];
			}
		}
		far[on] = sum/(C_T/V_T);
	}
	assert(isClose(far[1], 1.0, 0.03));
	assert(isClose(far[0], 2.0/PI, 0.03));
}

unittest {
	// The loads of a swept blade act at the azimuth of their stations: a
	// quarter chord on a line at an angle to the blade's azimuth loads the
	// disk as a straight blade that much further round, for either direction
	// of rotation.
	import opencopter.aircraft : BladeLoadFrame;
	static struct TestChunk { Chunk dC_T; Chunk dC_R = 0; Chunk dC_Db = 0; }
	static struct TestBlade { BladeLoadFrame* load_frame; TestChunk[] chunks; double azimuth; }
	static struct TestRotor { double advance_ratio = 0; TestBlade[] blade_states; }
	immutable double angle = 0.3;
	foreach(omega; [109.12, -109.12]) {
		double[][2] tau;
		foreach(swept; 0..2) {
			auto hp = test_huang_peters(6, 4);
			hp.omega = omega;
			TestRotor loads;
			foreach(b_idx; 0..4) {
				// Unequal azimuths, so that no harmonic cancels.
				TestBlade blade = { load_frame: new BladeLoadFrame, azimuth: 0.3 + 0.4*b_idx*b_idx + (swept ? 0.0 : angle) };
				foreach(ref chunk; hp.rotor.blades[b_idx].chunks) {
					chunk.xi[] = chunk.r[]*(swept ? tan(angle) : 0.0);
					TestChunk test_chunk;
					test_chunk.dC_T[] = 0.01*chunk.r[]*chunk.r[];
					blade.chunks ~= test_chunk;
				}
				loads.blade_states ~= blade;
			}
			hp.compute_loading(loads);
			tau[swept] = hp.tau_c[].dup ~ hp.tau_s[].dup;
		}
		foreach(i; 0..tau[0].length) assert(isClose(tau[1][i], tau[0][i], 1.0e-9, 1.0e-12));
	}
}

version(unittest) private void in_plane_test_state(HuangPetersInflow hp, double mu, double mu_z, double average_inflow, size_t load_idx) {
	// A steady solution for one pressure coefficient.
	hp.tau_c[] = 0;
	hp.tau_s[] = 0;
	hp.tau_c[load_idx] = 1.0;
	hold_steady_solution(hp, mu, mu_z, average_inflow);
}

version(unittest) private void hold_steady_solution(HuangPetersInflow hp, double mu, double mu_z, double average_inflow) {
	// The steady solution for the loading in tau, held over the whole state
	// history so that the time-delayed terms see the same states.
	hp.average_inflow = average_inflow;
	hp.omega = 109.12;
	hp.curr_state = 0;
	hp.simple_harmonic_solution(mu, mu_z);
	foreach(idx; 0..hp.time_history - 1) {
		hp.state_history[idx + 1][] = hp.state_history[0][];
		hp.steady_history[idx + 1][] = hp.steady_history[0][];
	}
	hp.times = linspace(0., 50, hp.time_history);
	hp.curr_state = hp.time_history - 10;
}

version(unittest) private double[2] in_plane_at(HuangPetersInflow hp, double x, double y, double z) {
	immutable Chunk cx = x;
	immutable Chunk cy = y;
	immutable Chunk cz = z;
	immutable Chunk[2] v = in_plane_inflow_at_impl(hp, cx, cy, cz);
	return [v[0][0], v[1][0]];
}

unittest {
	// Axial flow, thrust loading tau_1^0: only a_1^0 is excited, and the radial
	// velocity per unit a_1^0 is known. On the disk it is -(sqrt(3) pi/4) r.
	// Off it the reference values are the pressure gradient integrated along
	// the streamline, which the Biot-Savart field of the equivalent
	// semi-infinite vortex tubes reproduces; below the disk they test the
	// adjoint theorem for the in-plane components.
	auto hp = test_huang_peters();
	in_plane_test_state(hp, 0.0, 0.0, 0.05, 0);
	immutable double a0 = hp.a[0];
	assert(a0 > 0);
	foreach(a; hp.a[1..$]) {
		assert(abs(a) < 1.0e-10*a0);
	}

	foreach(r; [0.0, 0.1, 0.3, 0.6, 0.9, 0.99]) {
		immutable v = in_plane_at(hp, r, 0.0, 0.0);
		assert(isClose(v[0]/a0, -0.25*sqrt(3.0)*PI*r, r < 0.95 ? 3.0e-3 : 2.0e-2, 1.0e-12));
		assert(abs(v[1]/a0) < 1.0e-12);
	}

	// [r, z, v_r/a_1^0]
	immutable double[3][] reference = [
		[0.3, -0.5, -0.177586],
		[0.8, -0.5, -0.359365],
		[1.3, -0.3, -0.357723],
		[0.3, 0.5, -0.177586],
		[0.8, 0.5, -0.359365],
		[0.8, 1.0, -0.147679],
		[0.8, 2.0, -0.037718],
		[1.3, 0.5, -0.281970]
	];
	foreach(ref_pt; reference) {
		immutable v = in_plane_at(hp, ref_pt[0], 0.0, ref_pt[1]);
		assert(abs(v[0]/a0 - ref_pt[2]) < 2.0e-5);
		assert(abs(v[1]/a0) < 1.0e-9);
		// The same point a quarter turn round: the radial velocity is along y.
		immutable w = in_plane_at(hp, 0.0, ref_pt[0], ref_pt[1]);
		assert(abs(w[1]/a0 - ref_pt[2]) < 2.0e-6);
		assert(abs(w[0]/a0) < 1.0e-9);
	}
}

unittest {
	// Skewed flow (60 deg), steady thrust and fore-aft moment loadings: the
	// in-plane velocity against the pressure gradient integrated along the
	// streamlines, at points above the disk, on it and its axis, downstream,
	// and below the disk inside and outside the wake.
	// [x, y, z, v_x, v_y]
	immutable double[5][][2] reference = [[
		[0.6, 0.5, -0.4, -0.50751, -0.24862],
		[0.3, -0.4, 0, -1.15058, 0.63733],
		[0, 0, 0, -1.00000, 0.00000],
		[0, 0, -0.3, -0.61620, 0.00000],
		[-1.8, 0.5, -0.2, 0.25378, -0.36983],
		[-2, 0.5, -0.1, 0.25530, -0.36257],
		[-0.9, 0.3, 0.5, -1.56655, -0.09640],
		[1.3, 0.5, 0.4, 0.02980, 0.01863],
		[-0.2, -0.6, 1, 0.45407, -0.56543],
		[-1.5, 1.3, -0.1, -0.01194, -0.44571]
	], [
		[0.6, 0.5, -0.4, -0.18109, -0.18314],
		[0.3, -0.4, 0, -0.08213, 0.53138],
		[0, 0, 0, 0.71774, 0.00000],
		[0, 0, -0.3, 0.33081, 0.00000],
		[-1.8, 0.5, -0.2, -0.04228, 0.12293],
		[-2, 0.5, -0.1, -0.04489, 0.12022],
		[-0.9, 0.3, 0.5, -0.04167, -0.54501],
		[1.3, 0.5, 0.4, 0.03808, 0.01925],
		[-0.2, -0.6, 1, 0.03549, -0.30054],
		[-1.5, 1.3, -0.1, 0.03179, 0.04342]
	]];

	immutable double chi = PI/3.0;
	foreach(load; 0..2) {
		auto hp = test_huang_peters();
		size_t load_idx = 0;
		iterate_odds!((m, n, idx) { if(load == 1 && m == 1 && n == 2) load_idx = idx; })(hp.Mo, 0);
		in_plane_test_state(hp, sin(chi), cos(chi), 1.0e-12, load_idx);
		foreach(ref_pt; reference[load]) {
			immutable v = in_plane_at(hp, ref_pt[0], ref_pt[1], ref_pt[2]);
			assert(abs(v[0] - ref_pt[3]) < 6.0e-3);
			assert(abs(v[1] - ref_pt[4]) < 6.0e-3);
		}

		// The rotor axis is an ordinary point: the velocity there is finite,
		// not zero (the m = 1 terms), and continuous.
		immutable on_axis = in_plane_at(hp, 0.0, 0.0, -0.2);
		immutable beside = in_plane_at(hp, 1.0e-9, -1.0e-9, -0.2);
		assert(isFinite(on_axis[0]) && isFinite(on_axis[1]));
		assert(abs(on_axis[0]) > 0.1);
		assert(abs(on_axis[0] - beside[0]) < 1.0e-7);
		assert(abs(on_axis[1] - beside[1]) < 1.0e-7);

		// A gradient field: d v_x/d y = d v_y/d x.
		immutable double h = 1.0e-5;
		immutable vxp = in_plane_at(hp, 0.4, 0.3 + h, -0.3);
		immutable vxm = in_plane_at(hp, 0.4, 0.3 - h, -0.3);
		immutable vyp = in_plane_at(hp, 0.4 + h, 0.3, -0.3);
		immutable vym = in_plane_at(hp, 0.4 - h, 0.3, -0.3);
		assert(abs((vxp[0] - vxm[0]) - (vyp[1] - vym[1]))/(2.0*h) < 1.0e-6);
	}
}

unittest {
	// Thrust loading in skewed flow: at the disk centre the in-plane induced
	// velocity points downstream (-x) and is about v_z tan(chi/2), the
	// skewed-vortex-cylinder result, which the truncated series overshoots by
	// a few percent.
	immutable double chi = PI/3.0;
	auto hp = test_huang_peters();
	in_plane_test_state(hp, sin(chi), cos(chi), 1.0e-12, 0);
	immutable v = in_plane_at(hp, 0.0, 0.0, 0.0);
	immutable Chunk zero = 0;
	immutable Chunk v_z = inflow_at_impl(hp, zero, zero, zero);
	assert(isClose(-v[0]/v_z[0], tan(0.5*chi), 0.08, 0.0));
}

unittest {
	// With the in-plane velocities off (the default) nothing changes, and
	// turning them on leaves the axial velocity as it was. They take the
	// Past a 90 deg skew the mirrored evaluation reverses the in-plane components and not
	// the axial one.
	immutable double chi = PI/3.0;
	auto hp = test_huang_peters();
	in_plane_test_state(hp, sin(chi), cos(chi), 1.0e-12, 0);
	assert(!hp.in_plane_velocities);

	auto xyz = Vector!(4, Chunk)(0);
	auto xyz_mirrored = Vector!(4, Chunk)(0);
	foreach(i; 0..chunk_size) {
		xyz[0][i] = -3.0 + 0.9*i;
		xyz[1][i] = 0.4*i - 1.0;
		xyz[2][i] = 0.5*i - 1.2;
		xyz_mirrored[0][i] = xyz[0][i];
		xyz_mirrored[1][i] = xyz[1][i];
		xyz_mirrored[2][i] = -xyz[2][i];
	}

	immutable Chunk axial_off = hp.inflow_at(xyz);
	immutable convecting_off = hp.induced_velocity_at(xyz);
	hp.in_plane_velocities = true;
	immutable Chunk axial_on = hp.inflow_at(xyz);
	immutable convecting_on = hp.induced_velocity_at(xyz);
	immutable Chunk[2] in_plane = hp.in_plane_inflow_at(xyz);

	hp.up_flow = true;
	immutable Chunk axial_up = hp.inflow_at(xyz_mirrored);
	immutable Chunk[2] in_plane_up = hp.in_plane_inflow_at(xyz_mirrored);
	hp.up_flow = false;

	foreach(i; 0..chunk_size) {
		assert(axial_on[i] == axial_off[i]);
		assert(axial_up[i] == axial_off[i]);
		assert(convecting_off[0][i] == 0.0 && convecting_off[1][i] == 0.0 && convecting_off[2][i] == axial_off[i]);
		assert(convecting_on[0][i] == in_plane[0][i] && convecting_on[1][i] == in_plane[1][i] && convecting_on[2][i] == axial_off[i]);
		assert(isFinite(in_plane[0][i]) && isFinite(in_plane[1][i]));
		assert(in_plane_up[0][i] == -in_plane[0][i]);
		assert(in_plane_up[1][i] == -in_plane[1][i]);
	}
	assert(in_plane[0][].map!(v => abs(v)).sum > 0);
}

unittest {
	// A model with no in-plane field convects the wake with its axial
	// velocity alone.
	static class AxialOnly : Inflow {
		override Chunk inflow_at(immutable Vector!(4, Chunk) xyz) {
			Chunk v = 0.25;
			return v;
		}
	}
	auto inflow = new AxialOnly;
	immutable v = inflow.induced_velocity_at(Vector!(4, Chunk)(1));
	foreach(i; 0..chunk_size) {
		assert(v[0][i] == 0.0 && v[1][i] == 0.0 && v[2][i] == 0.25 && v[3][i] == 0.0);
	}
}

version(unittest) {
	// Points above the disk (the first) and below it, in radii.
	private immutable double[3][5] unsteady_points = [
		[0.5, 0.3, -0.2], [0.5, 0.3, 0.05], [0.5, 0.3, 0.15], [-0.2, 0.6, 0.3], [-0.1, -0.4, 0.5]
	];

	/// The induced velocity at a point, in tip speeds.
	private double[3] velocity_at(HuangPetersInflow hp, double[3] point) {
		immutable Chunk x = point[0];
		immutable Chunk y = point[1];
		immutable Chunk z = point[2];
		immutable Chunk v_z = inflow_at_impl(hp, x, y, z);
		immutable Chunk[2] v_xy = in_plane_inflow_at_impl(hp, x, y, z);
		return [v_xy[0][0], v_xy[1][0], v_z[0]];
	}

	/// Loads four pressure modes, two of each sign of the adjoint's (-1)^(n+1):
	/// (m, n) = (0, 1), (1, 2), (2, 3) and the mass source (1, 3).
	private void load_modes(HuangPetersInflow hp, double cos_load, double sin_load) {
		immutable long[2][4] modes = [[0, 1], [1, 2], [2, 3], [1, 3]];
		immutable double[4] amplitudes = [1.0, 0.5, 0.5, 0.25];
		size_t sin_idx = 0;
		hp.tau_c[] = 0;
		hp.tau_s[] = 0;
		void load(long m, long n, size_t idx) {
			foreach(k, mode; modes) {
				if(mode == [m, n]) {
					hp.tau_c[idx] = amplitudes[k]*cos_load;
					if(m != 0) {
						hp.tau_s[sin_idx] = amplitudes[k]*sin_load;
					}
				}
			}
			if(m != 0) {
				sin_idx++;
			}
		}
		auto idx = iterate_odds!((m, n, i) => load(m, n, i))(hp.Mo, 0);
		iterate_evens!((m, n, i) => load(m, n, i))(hp.Me, idx);
	}

	private HuangPetersInflow axial_huang_peters(double mu_z, double average_inflow, long Mo, long Me) {
		auto hp = test_huang_peters(Mo, Me);
		hp.omega = 109.12;
		hp.advance_ratio = 0.0;
		hp.axial_advance_ratio = mu_z;
		hp.average_inflow = average_inflow;
		return hp;
	}
}

unittest {
	// The field of unsteady loads in axial flow against the linear momentum
	// equation, dv/dt + V dv/dz = -grad P, integrated along the streamlines
	// (no time delay or adjoint enters that). A load turning once per
	// revolution, cos(m psi - t), and one switched on 5 rad ago.
	//
	// Each component's error is compared with the size of its expected value
	// at that point. At order (4, 2) the model gets the axial component to
	// about 15% and the in-plane ones to 30-45%. It does not resolve the weak
	// in-plane components, of expected size under 1.3 (the largest steady
	// velocity at the points is 50.6): those are held only to an absolute
	// error, 0.75.
	immutable double speed = 0.06;
	immutable double h = PI/90.0;
	immutable double weak = 1.3;
	immutable double weak_error = 0.75;

	// [Re v_x, Im v_x, Re v_y, Im v_y, Re v_z, Im v_z] of v = Re(V exp(i t)).
	// From scripts/huang_peters_unsteady_reference.py, which does not use the
	// model.
	immutable double[6][5] turning = [
		[0.3738, 0.2688, -1.3414, 1.1800, -0.9770, -3.9151],
		[-0.4405, -0.3261, 1.0055, 3.9545, -4.6320, -5.5492],
		[-0.1011, 1.2580, 6.5014, -1.5871, -3.6015, 0.2494],
		[1.0666, -3.2918, -4.5848, -0.0641, -1.5912, -3.2150],
		[-3.4132, -1.4800, -2.6651, 3.7205, -0.5633, -3.7466]
	];
	{
		// The mean inflow is held near zero, so that V_T = V = speed.
		auto hp = axial_huang_peters(speed, 1.0e-30, 4, 2);
		immutable long revolution = 180;
		double[6][5] response = 0;
		foreach(step; 0..21*revolution) {
			immutable double t = h*step;
			load_modes(hp, cos(t), sin(t));
			hp.advance_states(h);
			hp.average_inflow = 1.0e-30;
			if(step >= 20*revolution && (step % 15) == 0) {
				foreach(p, point; unsteady_points) {
					immutable v = velocity_at(hp, point);
					foreach(k; 0..3) {
						response[p][2*k] += v[k]*cos(t)/6.0;
						response[p][2*k + 1] -= v[k]*sin(t)/6.0;
					}
				}
			}
		}
		// Errors over the expected amplitude: axial at most 0.12, in-plane
		// 0.29. The weak x components at the first three points (0.46, 0.55
		// and 1.26) are out by 66%, 87% and 132% of themselves; the last,
		// 1.66, is held to 2.5.
		foreach(p; 0..unsteady_points.length) {
			foreach(k; 0..3) {
				immutable double error = hypot(response[p][2*k] - turning[p][2*k], response[p][2*k + 1] - turning[p][2*k + 1]);
				immutable double amplitude = hypot(turning[p][2*k], turning[p][2*k + 1]);
				if(k == 2) {
					assert(error < 0.2*amplitude);
				} else if(amplitude > weak) {
					assert(error < 0.45*amplitude);
				} else {
					assert(error < (p == 2 ? 2.5 : weak_error));
				}
			}
		}
	}

	// From scripts/huang_peters_unsteady_reference.py, at the 143 steps the
	// loads have been on.
	immutable double[3][5] switched_on = [
		[-1.8788, -3.1528, 14.6553],
		[-0.8780, -3.4757, 28.0612],
		[-1.2816, -1.0070, 26.9161],
		[-3.7512, 8.1142, 2.7761],
		[-0.3562, -4.8681, 5.5759]
	];
	{
		auto hp = axial_huang_peters(speed, 1.0e-30, 4, 2);
		foreach(step; 0..200 + lround(5.0/h)) {
			immutable double on = step >= 200 ? 1.0 : 0.0;
			load_modes(hp, on, 0.5*on);
			hp.advance_states(h);
			hp.average_inflow = 1.0e-30;
		}
		foreach(p, point; unsteady_points) {
			immutable v = velocity_at(hp, point);
			// Errors over the expected value: axial at most 0.063, in-plane
			// 0.31; the weak components (0.36 to 1.28) are out by up to 0.36.
			foreach(k; 0..3) {
				immutable double error = abs(v[k] - switched_on[p][k]);
				if(k == 2) {
					assert(error < 0.11*abs(switched_on[p][k]));
				} else if(abs(switched_on[p][k]) > weak) {
					assert(error < 0.5*abs(switched_on[p][k]));
				} else {
					assert(error < weak_error);
				}
			}
		}
	}
}

unittest {
	// Hover, with the mean inflow following a thrust that varies by 2% every
	// four revolutions. The variation is convected at V, twice the mean inflow
	// (here 0.1), so its field is the linear one of a stream at V. The model
	// gets it to within 4% of its amplitude at every point (the error is
	// largest above the disk), and is held to 6%.
	immutable double h = PI/90.0;
	immutable double w = 0.25;
	immutable double mean = 0.001429;
	immutable double variation = 0.02*mean;
	// [Re v_z, Im v_z] per unit of the varying load. Reference:
	// scripts/huang_peters_unsteady_reference.py, which gives it to about 2e-5.
	immutable double[2][5] expected = [
		[3.06514, -3.86247],
		[5.6123, -6.53234],
		[5.99742, -8.00161],
		[5.02854, -9.68512],
		[1.49202, -12.85276]
	];
	auto hp = axial_huang_peters(0.0, 0.05, 4, 2);
	// mean gives that mean inflow at the scale of loads that are not the thrust's.
	hp.thrust_scaled_loads = false;
	hp.tau_c[] = 0;
	hp.tau_s[] = 0;
	immutable long cycle = 720;
	double[2][5] response = 0;
	foreach(step; 0..7*cycle) {
		immutable double t = h*step;
		hp.tau_c[0] = mean + variation*cos(w*t);
		hp.advance_states(h);
		if(step >= 6*cycle && (step % 60) == 0) {
			foreach(p, point; unsteady_points) {
				immutable v = velocity_at(hp, point);
				response[p][0] += v[2]*cos(w*t)/(6.0*variation);
				response[p][1] -= v[2]*sin(w*t)/(6.0*variation);
			}
		}
	}
	foreach(p; 0..unsteady_points.length) {
		immutable double error = hypot(response[p][0] - expected[p][0], response[p][1] - expected[p][1]);
		assert(error < 0.06*hypot(expected[p][0], expected[p][1]));
	}
}

unittest {
	// A mass flow parameter of exactly zero (V = 0 with V_T = 0.02: axial
	// descent at twice the mean inflow) leaves the states and the adjoint
	// states finite. The adjoint is built from L^-1 M itself, not from the
	// matrices scaled by V and V_T, which it would have to divide by them.
	auto hp = axial_huang_peters(-0.04, 0.02, 4, 2);
	load_modes(hp, 1.0, 0.5);
	foreach(step; 0..30) {
		hp.advance_states(PI/90.0);
		hp.average_inflow = 0.02;
	}
	assert(hp.V == 0.0 && hp.V_T > 0.0);
	foreach(slot; 0..hp.curr_state + 1) {
		assert(hp.state_history[slot].all!(v => v.isFinite));
	}
	assert(hp.state_history[hp.curr_state][hp.total_states..2*hp.total_states].any!(v => v != 0.0));
}

unittest {
	// For a steady load the marched adjoint states are the quasi-steady ones,
	// QS_c_mat alpha and QS_s_mat beta, at low thrust as well as moderate:
	// the march starts from the steady adjoint of the loads it repeats.
	foreach(mean_inflow; [0.01, 0.05]) {
		auto hp = axial_huang_peters(0.0, mean_inflow, 4, 2);
		load_modes(hp, 1.0, 0.5);
		hp.simple_harmonic_solution(0.0, 0.0);
		foreach(step; 0..200) {
			hp.advance_states(PI/90.0);
			hp.average_inflow = mean_inflow;
		}
		immutable N = hp.total_states;
		immutable S = hp.total_sin_states;
		const double[] now = hp.state_history[hp.get_circular_index(hp.curr_state)];
		double error = 0, size = 0;
		foreach(i; 0..N) {
			immutable double qs = iota(N).map!(k => hp.QS_c_mat[i][k]*now[k]).sum;
			error = fmax(error, abs(now[N + i] - qs));
			size = fmax(size, abs(qs));
		}
		foreach(i; 0..S) {
			immutable double qs = iota(S).map!(k => hp.QS_s_mat[i][k]*now[2*N + k]).sum;
			error = fmax(error, abs(now[2*N + S + i] - qs));
			size = fmax(size, abs(qs));
		}
		assert(size > 1.0 && error < 1.0e-8*size);
	}
}

unittest {
	// Skewed flow, 86.6 deg, with a thrust that varies once in ten radians'
	// worth of revolutions, w = 0.1: the axial velocity against the pressure
	// gradient integrated along the streamlines with the loads of the time
	// each part of them was passed. The points below the disk are fed by air
	// that crossed the disk, and that passed under its upstream edge.
	immutable double h = PI/90.0;
	immutable double w = 0.1;
	// [x, y, z, Re v_z, Im v_z] of v = Re(V exp(i w t))
	immutable double[5][5] expected = [
		[-0.55, 0.42, -0.15, 8.40771, -1.49786],
		[-0.8, -0.2, -0.15, 10.63818, -2.86983],
		[0.1, 0.72, 0.08, 0.90905, 0.89939],
		[-0.55, 0.42, 0.08, 10.95017, -1.80861],
		[-0.8, -0.2, 0.15, 12.14291, -3.07987]
	];
	auto hp = axial_huang_peters(0.015, 1.0e-9, 4, 2);
	hp.advance_ratio = 0.25;
	hp.tau_c[] = 0;
	hp.tau_s[] = 0;
	immutable long cycle = 1800;
	double[2][5] response = 0;
	foreach(step; 0..2*cycle) {
		immutable double t = h*step;
		hp.tau_c[0] = cos(w*t);
		hp.advance_states(h);
		hp.average_inflow = 1.0e-9;
		if(step >= cycle && (step % 60) == 0) {
			foreach(p, point; expected) {
				immutable v = velocity_at(hp, [point[0], point[1], point[2]]);
				response[p][0] += v[2]*cos(w*t)/15.0;
				response[p][1] -= v[2]*sin(w*t)/15.0;
			}
		}
	}
	foreach(p, point; expected) {
		// within 1.6 of up to 12.5: the mean load lags by half a revolution
		assert(hypot(response[p][0] - point[3], response[p][1] - point[4]) < 1.7);
	}
}

unittest {
	// The frame faces the freestream after one turn, from any side, and
	// stays put in a flow along the shaft.
	auto hp = test_huang_peters();
	hp.omega = 109.12;
	foreach(k; [0, 2, 5, 1, 7, 4, 6, 3, 3]) {
		immutable double psi = 0.25*PI*k;
		immutable freestream = Vec4(20.0*cos(psi), 20.0*sin(psi), -3.0, 0.0);
		hp.face_freestream(freestream);
		immutable flow = hp.frame.inverse_global_matrix*freestream;
		assert(isClose(flow[0], -20.0, 1.0e-12));
		assert(abs(flow[1]) < 1.0e-9);
		// The harmonics of the loading are taken at a blade's angle in it.
		immutable double azimuth = 0.7;
		immutable blade = hp.frame.inverse_global_matrix*(hp.rotor.frame.parent.global_matrix*Vec4(cos(azimuth), sin(azimuth), 0, 0));
		immutable double angle = hp.freestream_azimuth - azimuth;
		assert(isClose(blade[0], cos(angle), 1.0e-9, 1.0e-9) && isClose(blade[1], sin(angle), 1.0e-9, 1.0e-9));
	}
	immutable before = hp.frame.inverse_global_matrix*Vec4(1, 0, 0, 0);
	hp.face_freestream(Vec4(0, 0, -3.0, 0));
	immutable after = hp.frame.inverse_global_matrix*Vec4(1, 0, 0, 0);
	assert(before == after);
}

unittest {
	// The states and the adjoint states settle on the steady solution of a
	// steady load at steps far past what an explicit step holds at this order
	// (6.6 and 2 deg here).
	foreach(flight; [[0.0, 0.3], [0.35, 0.0]]) {
		auto hp = axial_huang_peters(flight[1], 0.02, 6, 4);
		hp.advance_ratio = flight[0];
		load_modes(hp, 1.0, 0.5);
		foreach(step; 0..400) {
			hp.advance_states(PI/9.0);
			hp.average_inflow = 0.02;
		}
		auto marched = hp.state_history[hp.get_circular_index(hp.curr_state)].dup;
		hp.simple_harmonic_solution(flight[0], flight[1]);
		const double[] steady = hp.state_history[hp.get_circular_index(hp.curr_state)];
		immutable double size = steady.map!(v => abs(v)).maxElement;
		foreach(i, value; marched) {
			assert(abs(value - steady[i]) < 1.0e-6*size);
		}
	}
}

unittest {
	// The error of the states and the adjoint states falls with the square of
	// the step: for a load that turns twice a revolution, a quarter as much
	// changes from 2 to 1 deg as from 4 to 2.
	double[] settled(long steps_per_revolution) {
		auto hp = axial_huang_peters(0.3, 0.02, 4, 2);
		immutable double h = 2.0*PI/steps_per_revolution;
		foreach(step; 0..12*steps_per_revolution + 1) {
			load_modes(hp, cos(2.0*h*step), sin(2.0*h*step));
			hp.advance_states(h);
			hp.average_inflow = 0.02;
		}
		return hp.state_history[hp.get_circular_index(hp.curr_state)].dup;
	}
	auto coarse = settled(90), middle = settled(180), fine = settled(360);
	immutable size_t N = (coarse.length - 2*axial_huang_peters(0.3, 0.02, 4, 2).total_sin_states)/2;
	double change(double[] a, double[] b, bool adjoint) {
		immutable size_t S = a.length/2 - N;
		double sum = 0;
		foreach(i; 0..a.length) {
			immutable bool of_states = i < N || (i >= 2*N && i < 2*N + S);
			if(of_states != adjoint) sum += (a[i] - b[i])^^2;
		}
		return sqrt(sum);
	}
	foreach(adjoint; [false, true]) {
		immutable double ratio = change(coarse, middle, adjoint)/change(middle, fine, adjoint);
		assert(ratio > 3.7 && ratio < 4.3, text(ratio));
	}
}

unittest {
	// When a trim changes the rotor's speed the steps change: time still runs
	// forward, and the mean loads are those of a whole revolution, so that a
	// load of one a revolution leaves none.
	auto hp = axial_huang_peters(0.3, 0.02, 4, 2);
	double azimuth = 0, last = -1;
	foreach(steps; [360, 300, 400]) {
		immutable double h = 2.0*PI/steps;
		foreach(step; 0..2*steps) {
			load_modes(hp, 1.0 + cos(azimuth), 0.0);
			hp.advance_states(h);
			hp.average_inflow = 0.02;
			azimuth += h;
			immutable double now = hp.times[hp.get_circular_index(hp.curr_state)];
			assert(now > last || hp.curr_state == 1);
			assert(hp.curr_state == 1 || isClose(now - last, h, 1.0e-9));
			last = now;
		}
		assert(hp.recent_loads.length == steps);
		immutable varying = hp.mean_load_c.dup;
		load_modes(hp, 1.0, 0.0);
		foreach(i, load; varying) assert(abs(load - hp.tau_c[i]) < 1.0e-9*(1.0 + abs(hp.tau_c[i])));
	}
	// The field is known before the first step.
	assert(test_huang_peters().omega == test_huang_peters().rotor_input.angular_velocity);
}

unittest {
	// The streamtube map has the velocity of the steady loads alone: what the
	// loads change by over a revolution is in neither its axial nor its in-plane
	// part, while it is in both of the model's own field.
	auto hp = test_huang_peters();
	in_plane_test_state(hp, 0.0, 0.0, 0.05, 0);
	hp.streamtube_mapping = true;
	hp.streamtube.weight = 1.0;
	hp.streamtube.build_tables(hp);
	hp.streamtube.ready = true;
	auto below = Vector!(4, Chunk)(0);
	foreach(e; 0..chunk_size) {
		immutable double r = 0.3 + 0.1*e;
		below[0][e] = r*cos(0.7*e);
		below[1][e] = r*sin(0.7*e);
		below[2][e] = 0.02 + 0.1*e;
	}
	immutable then = hp.induced_velocity_at(below);
	immutable Chunk[2] model_then = hp.in_plane_inflow_at(below);
	foreach(e; 0..chunk_size) {
		immutable double r = 0.3 + 0.1*e;
		// Inward, or none, and no swirl
		immutable double radial = (then[0][e]*below[0][e] + then[1][e]*below[1][e])/r, swirl = (then[1][e]*below[0][e] - then[0][e]*below[1][e])/r;
		immutable double model_radial = (model_then[0][e]*below[0][e] + model_then[1][e]*below[1][e])/r;
		assert(radial*model_radial > 0.0 && abs(radial) <= 1.5*abs(model_radial)*1.001);
		assert(abs(swirl) < 1.0e-3*abs(radial) + 1.0e-3);
	}

	foreach(ref row; hp.state_history) foreach(k, ref state; row) state += 0.02*cos(1.0*k);
	hp.split_states(hp.get_circular_index(hp.curr_state));
	immutable now = hp.induced_velocity_at(below);
	immutable Chunk[2] model_now = hp.in_plane_inflow_at(below);
	double moved = 0;
	foreach(e; 0..chunk_size) {
		foreach(k; 0..3) assert(now[k][e] == then[k][e]);
		foreach(k; 0..2) moved = fmax(moved, abs(model_now[k][e] - model_then[k][e]));
	}
	assert(moved > 0.01);
}

unittest {
	// Loads at rest have the same mean while the freestream turns about the
	// rotor and as it reverses, in axes that turn with it.
	auto hp = axial_huang_peters(0.05, 0.02, 4, 2);
	immutable double h = PI/90.0;
	immutable size_t axisymmetric = hp.total_odd_states - hp.total_odd_sin_states;
	double turned = 0;
	foreach(step; 0..300) {
		if(step >= 100 && step < 150) turned += 0.02;
		if(step == 200) turned += PI;
		immutable freestream = Vec4(-20.0*cos(turned), 20.0*sin(turned), 0, 0);
		hp.face_freestream(freestream);
		immutable double angle = hp.freestream_azimuth;
		hp.tau_c[] = 0;
		hp.tau_s[] = 0;
		iterate_odds!((m, n, idx) {
			// The load cos(m (azimuth - 0.4)) at rest
			hp.tau_c[idx] = cos(m*(angle + 0.4));
			if(m > 0) hp.tau_s[idx - axisymmetric] = sin(m*(angle + 0.4));
		})(hp.Mo, 0);
		hp.average_loads(h);
		foreach(k; 0..hp.total_odd_states) assert(abs(hp.mean_load_c[k] - hp.tau_c[k]) < 1.0e-9);
		foreach(k; 0..hp.total_odd_sin_states) assert(abs(hp.mean_load_s[k] - hp.tau_s[k]) < 1.0e-9);
	}
	assert(abs(turned) > 4.0 && abs(cos(hp.freestream_azimuth) - cos(turned)) < 1.0e-9);
}

unittest {
	// Each point of a chunk has the velocity it has alone, of the changing loads
	// too, on both sides of the disk's edge and in a skewed wake.
	foreach(chi; [0.0, 40.0, 75.0]) foreach(depth; [-0.2, 0.05, 0.6]) {
		auto hp = test_huang_peters();
		in_plane_test_state(hp, 0.2*sin(chi*PI/180.0), 0.2*cos(chi*PI/180.0), 0.01, 0);
		foreach(ref row; hp.state_history) foreach(k, ref state; row) state += 0.02*cos(1.0*k);
		hp.split_states(hp.get_circular_index(hp.curr_state));
		Chunk x, y, z = depth;
		foreach(e; 0..chunk_size) {
			x[e] = -1.1 + 0.3*e;
			y[e] = 1.3 - 0.33*e;
		}
		immutable Chunk axial = inflow_at_impl(hp, x, y, z);
		immutable Chunk[2] in_plane = in_plane_inflow_at_impl(hp, x, y, z);
		foreach(e; 0..chunk_size) {
			Chunk x_e = x[e], y_e = y[e];
			immutable Chunk alone = inflow_at_impl(hp, x_e, y_e, z);
			immutable Chunk[2] in_plane_alone = in_plane_inflow_at_impl(hp, x_e, y_e, z);
			assert(isFinite(axial[e]) && abs(axial[e] - alone[0]) < 1.0e-10);
			foreach(k; 0..2) assert(isFinite(in_plane[k][e]) && abs(in_plane[k][e] - in_plane_alone[k][0]) < 1.0e-10);
		}
	}
}
