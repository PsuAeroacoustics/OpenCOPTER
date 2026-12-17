module opencopter.inflow.huangpeters.system;

import opencopter.aircraft;
import opencopter.config;
import opencopter.inflow;
import opencopter.inflow.huangpeters;
import opencopter.inflow.huangpeters.iteration;
import opencopter.inflow.huangpeters.math;
import opencopter.inflow.huangpeters.velocities;
import opencopter.math;
import opencopter.math.blas;
import opencopter.math.lapacke;
import opencopter.memory;
import opencopter.wake;

import numd.calculus.integration.forwardeuler;
import numd.calculus.integration.rk4;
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

/// The mass flow parameters (Peters and He, 1991) from the in-plane advance
/// ratio mu, the freestream's through-flow lambda_f (positive down through the
/// disk, as the wake skew angle takes it) and the mean inflow lambda_m:
/// V_T = sqrt(mu^2 + (lambda_f + lambda_m)^2) for the mean state and
/// V = (mu^2 + (lambda_f + lambda_m)(lambda_f + 2 lambda_m))/V_T for the
/// others. They keep the sign of the flow through the disk: the momentum
/// relation they come from holds in the windmill state as written.
@nogc Tuple!(double, "V_T", double, "V") mass_flow_parameters(double mu, double lambda_f, double lambda_m) {
	immutable double through_flow = lambda_f + lambda_m;
	immutable double V_T = sqrt(mu*mu + through_flow*through_flow);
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
	mf = mass_flow_parameters(0.4, -0.1, 0.01);
	assert(isClose(mf.V_T, sqrt(0.16 + 0.0081)));
	assert(isClose(mf.V, (0.16 + (-0.09)*(-0.08))/sqrt(0.16 + 0.0081)));
}

/// The floor of the wake's convection speed, in tip speeds. It only matters
/// in the first steps from rest and near the vortex ring state.
private immutable double min_convection_speed = 1.0e-3;

void build_vlm_matrix(ArrayContainer AC)(HuangPetersInflowT!AC infl, double advance_ratio, double axial_advance_ratio) {
	
	if(infl.average_inflow != 0) {
		infl.chi = atan2(advance_ratio, (infl.average_inflow + axial_advance_ratio));
		//debug writeln("advance_ratio: ", advance_ratio, " infl.average_inflow: ", infl.average_inflow, " axial_advance_ratio: ", axial_advance_ratio, " infl.chi: ", infl.chi*(180.0/PI));
	}

	// The closed-form influence coefficients (Peters and He, 1989) are for a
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

}

//void system_derivative(ArrayContainer AC, RIS, RS)(double[] state_dot, double[] state, double t, double dt, HuangPetersInflowT!AC infl, auto ref RIS rotor, auto ref RS rotor_state, double advance_ratio, double axial_advance_ratio) {
void system_derivative(ArrayContainer AC)(double[] state_dot, double[] state, double t, double dt, HuangPetersInflowT!AC infl, double advance_ratio, double axial_advance_ratio) {
	
	double[] alpha = state[0..infl.total_states];
	double[] lambda = state[infl.total_states..2*infl.total_states];

	double[] beta = state[2*infl.total_states..2*infl.total_states + infl.total_sin_states];
	double[] lambda_s = state[2*infl.total_states + infl.total_sin_states..$];

	build_vlm_matrix(infl, advance_ratio, axial_advance_ratio);

	// scratch * alpha = V*L_c_inv*M_c*alpha
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_states, infl.total_states, 1.0, infl.VLM_c[0].ptr, infl.total_states, alpha.ptr, 1, 0.0, infl.alpha_scratch.ptr, 1);

	// scratch * beta = V*L_s_inv*M_s*beta
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, 1.0, infl.VLM_s[0].ptr, infl.total_sin_states, beta.ptr, 1, 0.0, infl.beta_scratch.ptr, 1);

	// scratch * delta = V*L_c_inv*M_c*delta
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_states, infl.total_states, 1.0, infl.VLM_c[0].ptr, infl.total_states, lambda.ptr, 1, 0.0, infl.delta_scratch.ptr, 1);

	// scratch * delta_s = V*L_s_inv*M_s*delta_s
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, 1.0, infl.VLM_s[0].ptr, infl.total_sin_states, lambda_s.ptr, 1, 0.0, infl.delta_s_scratch.ptr, 1);

	infl.alpha_scratch[] = infl.tau_c[] - infl.alpha_scratch[];
	infl.beta_scratch[] = infl.tau_s[] - infl.beta_scratch[];

	// M_c_inv*D*alpha_scratch = M_c_inv*D*(tau_c - V*L_c_inv*M_c*alpha)
	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_states, infl.total_states, 1.0, infl.M_c_inv_D[0].ptr, infl.total_states, infl.alpha_scratch.ptr, 1, 0.0, state_dot[0..infl.total_states].ptr, 1);

	cblas_dgemv(CblasRowMajor, CblasNoTrans, infl.total_sin_states, infl.total_sin_states, 1.0, infl.M_s_inv_D[0].ptr, infl.total_sin_states, infl.beta_scratch.ptr, 1, 0.0, state_dot[2*infl.total_states..2*infl.total_states + infl.total_sin_states].ptr, 1);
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

	package ptrdiff_t z_length;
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
	package double[] delta_scratch;
	package double[] delta_s_scratch;
	package double[] adjoint_mat;
	// The load of the adjoint equation at each past step (see
	// record_adjoint_load), and the work arrays of march_adjoint.
	package double[][] adjoint_load;
	package double[][] adjoint_load_y;
	package double[] adjoint_step_c;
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
	
	alias Integrator = ForwardEuler!double;
	Integrator integrator;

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

	size_t n_r = 16;
	size_t n_psi = 6;
	double v_0;

	Chunk[] contraction_array;
	double[] contraction_array_alias;
	Chunk[] contraction_z_array;
	double[] contraction_z_array_alias;

	bool contraction_mapping = false;

	/// Convect the wake with the x and y components of the induced velocity as
	/// well as the axial one (see in_plane_inflow_at). The radial component is
	/// the wake's contraction, so contraction_mapping is ignored while this is
	/// set.
	bool in_plane_velocities = false;

	/// Convect the rotor's own trailed vortices by where they left the blade
	/// (see trailed_velocity_at). It changes only where the wake reads the
	/// field, not the field: the scale of the loads is thrust_scaled_loads.
	bool release_point_advection = false;

	/// Scale the loads of the states to the rotor's thrust (see load_scale and
	/// mean_inflow_scale), so that the induced velocities are those momentum
	/// theory asks of the thrust. Off by default, which keeps the old scale,
	/// 2/pi of that. Set it before the first step.
	bool thrust_scaled_loads = false;

	/// The scale of the blade loads in the pressure coefficients. The disk
	/// carries a pressure jump of twice the odd pressure field, so a
	/// coefficient is half that of the jump: 1/4 of the integral of dC_T times
	/// the shape function for m = 0 and 1/2 for m > 0. Without
	/// thrust_scaled_loads it is 2/pi of that, as it has always been, and
	/// the induced velocities are that much too small for the thrust;
	/// mean_inflow_scale nearly makes up for it in the mean inflow alone.
	package double load_scale(long m) const {
		if(thrust_scaled_loads) {
			return m == 0 ? 0.25 : 0.5;
		}
		return m == 0 ? 1.0/(2.0*PI) : 1.0/PI;
	}

	/// The mean inflow over the first term of L^-1 M alpha: 2/sqrt(3), for
	/// C_T/(2 V_T) in steady flow (Peters and He, 1989), with
	/// thrust_scaled_loads; sqrt(3), the old scale, without.
	package double mean_inflow_scale() const {
		return thrust_scaled_loads ? 2.0/sqrt(3.0) : sqrt(3.0);
	}

	/// Whether the contraction mapping is applied: it is ignored while the
	/// in-plane components convect the wake.
	private bool mapping_active() const {
		return contraction_mapping && !in_plane_velocities;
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

	/// The axial induced velocity at a point in model_coordinates.
	private Chunk axial_inflow_at(immutable Chunk[3] c) {
		if(!mapping_active) {
			immutable Chunk V = abs(omega*rotor.radius)*inflow_at_impl(this, c[0], c[1], c[2])[];
			return V;
		} else {
			immutable k_bar = compute_contraction_multiplier(c[0], c[1], c[2]);

			immutable Chunk x_c = c[0][]/k_bar[];
			immutable Chunk y_c = c[1][]/k_bar[];
			immutable Chunk V = abs(omega*rotor.radius)*inflow_at_impl(this, x_c, y_c, c[2])[];
			return V;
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
	bool debug_coords = false;

	double[] zero;
	Chunk[] c_zero;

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
		size_t num_chunks = rotor.blades[0].chunks.length;

		openblas_set_num_threads(1);

		z_length = 48;
		contraction_z_array_alias = linspace(-5.0, 5.0, z_length);
		contraction_z_array = cast(Chunk[])contraction_z_array_alias.ptr[0..z_length];

		contraction_array_alias = new double[z_length];
		contraction_array = cast(Chunk[])contraction_array_alias.ptr[0..z_length];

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
		
		integrator = new Integrator(2*total_states + 2*total_sin_states);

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
		// revs at 1 deg steps, far beyond the few-radian delays queried.
		time_history = 1 << 16;
		state_history = allocate_dense(time_history, 2*total_states + 2*total_sin_states);
		
		Qmn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);
		P_nh_mn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);
		P_md_mn_bar = allocate_dense_chunk(max(Me, Mo) + 1, N);

		times = new double[time_history];
		
		zero = new double[total_sin_states];
		c_zero = new Chunk[total_sin_states];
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
		delta_scratch = new double[total_states];
		delta_s_scratch = new double[total_sin_states];
		tau_c = new double[total_states];
		tau_c_scratch = new double[total_states];
		tau_s = new double[total_sin_states];
		tau_s_scratch = new double[total_sin_states];
		adjoint_mat = new double[total_states];
		adjoint_load = new double[][](time_history);
		adjoint_load_y = new double[][](time_history);
		adjoint_step_c = new double[total_states*total_states];
		adjoint_step_s = new double[total_sin_states*total_sin_states];
		adjoint_now = new double[total_states + total_sin_states];
		adjoint_next = new double[total_states + total_sin_states];
		adjoint_start_c = new double[total_states*total_states];
		adjoint_start_s = new double[total_sin_states*total_sin_states];
		adjoint_mean_load = new double[total_states + total_sin_states];
		adjoint_ipiv = new int[max(total_states, total_sin_states)];
		adjoint_mat_sin = new double[total_sin_states];
		LM_c_scratch = new double[total_states];

		zero[] = 0;
		foreach(ref ch; c_zero) {
			ch[] = 0;
		}
		alpha_scratch[] = 0;
		beta_scratch[] = 0;
		delta_scratch[] = 0;
		delta_s_scratch[] = 0;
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

	@nogc auto find_z_bracket(double z) {
		ptrdiff_t l = 0;
		ptrdiff_t R = z_length - 1;

		while(l <= R) {
			auto m = (l + R)/2;

			if(m == (z_length - 1)) {
				return m;
			} else if ((contraction_z_array_alias[m] <= z) && (contraction_z_array_alias[m + 1] > z)) {
				return m;
			} else if(contraction_z_array_alias[m] <= z) {
				l = m + 1;
			} else if(contraction_z_array_alias[m] > z) {
				R = m - 1;
			}
		}

		return 0;
	}

	@nogc void interpolate_to_time(immutable Chunk t, ref Chunk[] time_delay_alpha_buffer, ref Chunk[] time_delay_a_buffer, ref Chunk[] time_delay_beta_buffer, ref Chunk[] time_delay_b_buffer) {

		ptrdiff_t[chunk_size] upper_bounds;
		ptrdiff_t[chunk_size] lower_bounds;

		bool all_nan = t[].map!(a => a.isNaN).fold!((res, a) => res && a)(true);
		if(all_nan) {
			return;
		}

		foreach(idx, ref _t; t[].map!(a => a.isNaN ? 0 : a).enumerate) {
			lower_bounds[idx] = find_bracket(_t);
			upper_bounds[idx] = get_circular_index(lower_bounds[idx] + 1);
		}

		foreach(idx; 0..2*total_states) {
			Chunk t_lower;
			Chunk t_upper;
			Chunk state_u;
			Chunk state_l;
			foreach(c_idx; 0..chunk_size) {
				if(lower_bounds[c_idx] < 0) {
					state_u[c_idx] = 0;
					state_l[c_idx] = 0;
					t_lower[c_idx] = 0;
					t_upper[c_idx] = 1;
				} else {
					t_lower[c_idx] = times[lower_bounds[c_idx]];
					t_upper[c_idx] = times[upper_bounds[c_idx]];

					state_u[c_idx] = state_history[upper_bounds[c_idx]][idx];
					state_l[c_idx] = state_history[lower_bounds[c_idx]][idx];
				}
			}

			immutable Chunk dt = t_upper[] - t_lower[];
			immutable Chunk curr_t = times[get_circular_index(curr_state)];
			immutable Chunk t_delta = curr_t[] - t[];
			immutable Chunk t_delta_abs = abs(t_delta);
			time_delay_alpha_buffer[idx][] = 0;
			
			immutable Chunk time_delta = t[] - t_lower[];
			immutable Chunk state_delta = state_u[] - state_l[];
			time_delay_alpha_buffer[idx][] = state_l[] + time_delta[]*state_delta[]/dt[];

			foreach(c_idx; 0..chunk_size) {
				if(lower_bounds[c_idx] >= 0) {
					if(t_delta_abs[c_idx] <= dt[c_idx]) {
						time_delay_alpha_buffer[idx][c_idx] = state_history[get_circular_index(curr_state)][idx];
					}
				}
			}
		}

		foreach(idx; 0..2*total_sin_states) {
			Chunk t_lower;
			Chunk t_upper;
			Chunk state_u;
			Chunk state_l;
			foreach(c_idx; 0..chunk_size) {
				if(lower_bounds[c_idx] < 0) {
					state_u[c_idx] = 0;
					state_l[c_idx] = 0;
					t_lower[c_idx] = 0;
					t_upper[c_idx] = 1;
				} else {
					t_lower[c_idx] = times[lower_bounds[c_idx]];
					t_upper[c_idx] = times[upper_bounds[c_idx]];

					state_u[c_idx] = state_history[upper_bounds[c_idx]][2*total_states + idx];
					state_l[c_idx] = state_history[lower_bounds[c_idx]][2*total_states + idx];
				}
			}

			immutable Chunk dt = t_upper[] - t_lower[];
			immutable Chunk curr_t = times[get_circular_index(curr_state)];
			immutable Chunk t_delta = curr_t[] - t[];
			immutable Chunk t_delta_abs = abs(t_delta);
			time_delay_beta_buffer[idx][] = 0;
			
			immutable Chunk time_delta = t[] - t_lower[];
			immutable Chunk state_delta = state_u[] - state_l[];
			time_delay_beta_buffer[idx][] = state_l[] + time_delta[]*state_delta[]/dt[];

			foreach(c_idx; 0..chunk_size) {
				if(lower_bounds[c_idx] >= 0) {
					if(t_delta_abs[c_idx] <= dt[c_idx]) {
						time_delay_beta_buffer[idx][c_idx] = state_history[get_circular_index(curr_state)][2*total_states + idx];
					}
				}
			}
		}
		
		foreach(i; 0..total_odd_states) {
			time_delay_a_buffer[i][] = 0;
			time_delay_a_buffer[total_states + i][] = 0;
			foreach(k; 0..total_odd_states) {
				Chunk tmp1 = (time_delay_a_buffer[i][]);
				Chunk tmp2 = A_inv[i][k]*time_delay_alpha_buffer[k][];

				time_delay_a_buffer[i][] = (tmp1[] + tmp2[]);

				tmp1 = (time_delay_a_buffer[total_states + i][]);
				tmp2 = A_inv[i][k]*time_delay_alpha_buffer[total_states + k][];
				time_delay_a_buffer[total_states + i][] = (tmp1[] + tmp2[]);
			}
		}

		foreach(i; 0..total_odd_sin_states) {
			time_delay_b_buffer[i][] = 0;
			time_delay_b_buffer[total_sin_states + i][] = 0;
			foreach(k; 0..total_odd_sin_states) {
				Chunk tmp1 = (time_delay_b_buffer[i][]);
				Chunk tmp2 = A_s_inv[i][k]*time_delay_beta_buffer[k][];

				time_delay_b_buffer[i][] = (tmp1[] + tmp2[]);

				tmp1 = (time_delay_b_buffer[total_sin_states + i][]);
				tmp2 = A_s_inv[i][k]*time_delay_beta_buffer[total_sin_states + k][];
				time_delay_b_buffer[total_sin_states + i][] = (tmp1[] + tmp2[]);
			}
		}

		foreach(i; 0..total_even_states) {
			time_delay_a_buffer[i + total_odd_states][] = time_delay_alpha_buffer[i + total_odd_states][];
			time_delay_a_buffer[i + total_odd_states + total_states][] = time_delay_alpha_buffer[i + total_odd_states + total_states][];
		}

		foreach(i; 0..total_even_sin_states) {
			time_delay_b_buffer[i + total_odd_sin_states][] = time_delay_beta_buffer[i + total_odd_sin_states][];
			time_delay_b_buffer[i + total_odd_sin_states + total_sin_states][] = time_delay_beta_buffer[i + total_odd_sin_states + total_sin_states][];
		}
	}

	@nogc Chunk interpolate_contraction_ratio(immutable Chunk z) {
		Chunk K;

		size_t[chunk_size] lower_bounds;
		size_t[chunk_size] upper_bounds;

		Chunk z_upper;
		Chunk z_lower;
		Chunk K_upper;
		Chunk K_lower;
		foreach(idx, ref _z; z[].map!(a => a.isNaN ? 0 : a).enumerate) {
			lower_bounds[idx] = find_z_bracket(_z);
			if(lower_bounds[idx] == (z_length - 1)) {
				lower_bounds[idx]--;
				upper_bounds[idx] = lower_bounds[idx] + 1;
			} else {
				upper_bounds[idx] = lower_bounds[idx] + 1;
			}

			z_lower[idx] = contraction_z_array_alias[lower_bounds[idx]];
			z_upper[idx] = contraction_z_array_alias[upper_bounds[idx]];

			K_upper[idx] = contraction_array_alias[upper_bounds[idx]];
			K_lower[idx] = contraction_array_alias[lower_bounds[idx]];

			immutable Chunk dz = z_upper[] - z_lower[];
			immutable Chunk z_delta = z[] - z_lower[];
			immutable Chunk K_delta = K_upper[] - K_lower[];
			K[] = (K_lower[] + z_delta[]*K_delta[]/dz[]);
		}

		return K;
	}

	override @nogc double wake_skew() {
		return chi;
	}

	@nogc double get_average_inflow() {
		return average_inflow;
	}

	package void compute_loading(RS)(auto ref RS rotor_state) {
		tau_c[] = 0;
		tau_s[] = 0;

		immutable omega_sgn = sgn(omega);

		immutable tip_vel = rotor.radius*abs(omega);
		immutable v_inf = rotor_state.advance_ratio*tip_vel;

		import core.stdc.string : memcpy;
		foreach(b_idx, ref blade_state; rotor_state.blade_states) {

			// dC_T is normal to the span in the blade's aerodynamic frame
			// (see aerodynamic_frame), not in a blade frame that may also be
			// rotated about the span.
			immutable AerodynamicFrame aero_frame = blade_state.load_frame.frame;

			foreach(c_idx, ref chunk; rotor.blades[b_idx].chunks) {
				auto blade_frame_forces = Vector!(4, Chunk)(0);
				blade_frame_forces[2][] = blade_state.chunks[c_idx].dC_T[];
				//blade_frame_forces[2][] = blade_state.chunks[c_idx].dT[];///(1.125*PI*(rotor.radius)^^2.0*advance_ratio^^2.0);

				//writeln("blade_state.chunks[c_idx].dT[]: ", blade_state.chunks[c_idx].dT[]);

				auto global_frame_forces = aero_frame.to_global*blade_frame_forces;
				//auto rotor_frame_forces = rotor.frame.parent.global_matrix.inverse.get()*global_frame_forces;
				//auto rotor_frame_forces = rotor.frame.parent.inverse_global_matrix*global_frame_forces;
				auto rotor_frame_forces = local_frame.parent.inverse_global_matrix*global_frame_forces;
				forces_scratch[c_idx][] = rotor_frame_forces[2][];

				
				Chunk nu = 1.0 - chunk.r[]*chunk.r[];
				nu_scratch[c_idx][] = sqrt(nu);
			}

			size_t sin_idx = 0;
			auto _idx = iterate_odds!(
				(m, n, idx) {
					immutable double scale = load_scale(m);
					foreach(c_idx, ref chunk; rotor.blades[b_idx].chunks) {
						Chunk atan_num = -omega_sgn*chunk.xi[];
						immutable Chunk psi_r = atan2(atan_num, chunk.r);
						immutable Chunk mpsi = m.to!double*(-blade_state.azimuth - psi_r[]);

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

			iterate_evens!(
				(m, n, idx) {
					immutable double scale = load_scale(m);
					foreach(c_idx, ref chunk; rotor.blades[b_idx].chunks) {
						Chunk atan_num = -omega_sgn*chunk.xi[];
						immutable Chunk psi_r = atan2(atan_num, chunk.r);
						immutable Chunk mpsi = m.to!double*(-blade_state.azimuth - psi_r[]);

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

						//immutable Chunk Pmn = associated_legendre_polynomial(m, n, nu, P_coefficients[idx]);
						immutable Chunk Pmn = associated_legendre_polynomial(m, n, nu_scratch[c_idx][], P_coefficients[idx]);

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
			)(Me, _idx);
		}
	}

	/// How far back march_adjoint recomputes the adjoint states, and how far
	/// past now it starts, in rotor revolutions.
	private enum double adjoint_window = 12.0;
	private enum double adjoint_lead = 3.0; /// ditto

	/// Keeps the load of the adjoint equation for the step from curr_state, over
	/// which h radians pass. Call after the step's system_derivative.
	///
	/// The states obey M alpha' = tau - V y, y = L^-1 M alpha (V_T for the mean
	/// state). About the mass flow V_0 at the time the adjoint is wanted, that is
	/// M alpha' + V_0 y = (tau - V y) + V_0 y, and the adjoint takes the load on
	/// the right multiplied by (-1)^(n+1). The two parts are kept apart because
	/// V_0 is not known yet. y is taken from the unscaled LM_c and LM_s and the
	/// states at curr_state, those system_derivative has just used, so that
	/// nothing is divided by a mass flow that may be zero.
	private void record_adjoint_load(double h) {
		immutable ix = get_circular_index(curr_state);
		if(adjoint_load[ix] is null) {
			adjoint_load[ix] = new double[total_states + total_sin_states];
			adjoint_load_y[ix] = new double[total_states + total_sin_states];
		}
		auto load = adjoint_load[ix];
		auto load_y = adjoint_load_y[ix];
		const double[] state = state_history[ix];
		const double[] alpha_now = state[0..total_states];
		const double[] beta_now = state[2*total_states..2*total_states + total_sin_states];
		load[] = 0;
		load_y[] = 0;
		foreach(j; 0..total_states) {
			double y = 0;
			foreach(k; 0..total_states) {
				y += LM_c[j][k]*alpha_now[k];
			}
			foreach(i; 0..total_states) {
				immutable double g = h*M_c_inv_D[i][j]*adjoint_mat[j];
				load[i] += g*alpha_scratch[j];
				load_y[i] += g*y;
			}
		}
		foreach(j; 0..total_sin_states) {
			double y = 0;
			foreach(k; 0..total_sin_states) {
				y += LM_s[j][k]*beta_now[k];
			}
			foreach(i; 0..total_sin_states) {
				immutable double g = h*M_s_inv_D[i][j]*adjoint_mat_sin[j];
				load[total_states + i] += g*beta_scratch[j];
				load_y[total_states + i] += g*y;
			}
		}
	}

	/// The adjoint states, over the last adjoint_window revolutions.
	///
	/// They solve the equation of the states with the sign of the time
	/// derivative reversed (Huang's eq. 3.27; Fei, "A Rigorous Solution for
	/// Finite-State Inflow throughout the Flowfield", D.Sc. thesis, Washington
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

		// The step back, I - h M^-1 D V_0 L^-1 M, from the unscaled LM_c and
		// LM_s of the last step.
		adjoint_step_c[] = 0;
		adjoint_step_s[] = 0;
		foreach(i; 0..N) {
			adjoint_step_c[i*N + i] = 1.0;
			foreach(k; 0..N) {
				immutable double g = h*M_c_inv_D[i][k]*convection_speed;
				foreach(j; 0..N) {
					adjoint_step_c[i*N + j] -= g*LM_c[k][j];
				}
			}
		}
		foreach(i; 0..S) {
			adjoint_step_s[i*S + i] = 1.0;
			foreach(k; 0..S) {
				immutable double g = h*M_s_inv_D[i][k]*convection_speed;
				foreach(j; 0..S) {
					adjoint_step_s[i*S + j] -= g*LM_s[k][j];
				}
			}
		}

		immutable long revolution = max(1L, lround(2.0*PI/h));
		immutable long now = curr_state + 1;
		immutable long first = max(0L, now - lround(adjoint_window*revolution), now - time_history + 2);

		steady_adjoint_start(max(first, curr_state - revolution + 1));
		for(long k = now + lround(adjoint_lead*revolution); k >= first; k--) {
			// adjoint_next is at k + 1; step back to k with the load at k.
			long load_idx = k;
			if(load_idx > curr_state) {
				load_idx -= revolution*((load_idx - curr_state + revolution - 1)/revolution);
				load_idx = max(load_idx, first);
			}
			immutable load_ix = get_circular_index(load_idx);

			cblas_dgemv(CblasRowMajor, CblasNoTrans, N, N, 1.0, adjoint_step_c.ptr, N, adjoint_next.ptr, 1, 0.0, adjoint_now.ptr, 1);
			cblas_dgemv(CblasRowMajor, CblasNoTrans, S, S, 1.0, adjoint_step_s.ptr, S, adjoint_next.ptr + N, 1, 0.0, adjoint_now.ptr + N, 1);
			adjoint_next[] = adjoint_now[] + adjoint_load[load_ix][] + convection_speed*adjoint_load_y[load_ix][];

			if(k <= now) {
				auto state = state_history[get_circular_index(k)];
				state[N..2*N] = adjoint_next[0..N];
				state[2*N + S..2*N + 2*S] = adjoint_next[N..$];
			}
		}
	}

	/// Sets adjoint_next to the steady solution of the adjoint equation for the
	/// mean of the loads recorded from slot `from` to curr_state, which the
	/// march repeats ahead of now: with the step back P = I - h A of
	/// march_adjoint, the steady state solves (I - P) x = mean load per step.
	/// Zero if that matrix is singular or the solution is not finite.
	private void steady_adjoint_start(long from) {
		immutable int N = total_states;
		immutable int S = total_sin_states;

		adjoint_mean_load[] = 0;
		foreach(slot; from..curr_state + 1) {
			immutable ix = get_circular_index(slot);
			adjoint_mean_load[] += adjoint_load[ix][] + convection_speed*adjoint_load_y[ix][];
		}
		adjoint_mean_load[] /= (curr_state + 1 - from).to!double;

		bool solve(double[] step, double[] work, int n, double[] rhs, double[] x) {
			foreach(i; 0..n*n) {
				work[i] = -step[i];
			}
			foreach(i; 0..n) {
				work[i*n + i] += 1.0;
			}
			if(LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, work.ptr, n, adjoint_ipiv.ptr) != 0) return false;
			if(LAPACKE_dgetri(LAPACK_ROW_MAJOR, n, work.ptr, n, adjoint_ipiv.ptr) != 0) return false;
			cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, work.ptr, n, rhs.ptr, 1, 0.0, x.ptr, 1);
			return x.all!(v => v.isFinite);
		}

		if(!solve(adjoint_step_c, adjoint_start_c, N, adjoint_mean_load[0..N], adjoint_next[0..N])) {
			adjoint_next[0..N] = 0;
		}
		if(S > 0 && !solve(adjoint_step_s, adjoint_start_s, S, adjoint_mean_load[N..$], adjoint_next[N..$])) {
			adjoint_next[N..$] = 0;
		}
	}

	/// Takes the states, for the loading in tau_c and tau_s, over h radians of
	/// rotor rotation, and then the adjoint states up to the new time.
	package void advance_states(double h) {
		immutable double time = h*curr_state.to!double;

		times[get_circular_index(curr_state + 1)] = time;

		integrator.step!(system_derivative)(state_history[get_circular_index(curr_state + 1)], state_history[get_circular_index(curr_state)], time, h, this, advance_ratio, axial_advance_ratio);
		record_adjoint_load(h);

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

		lambda = state_history[get_circular_index(curr_state + 1)][total_states..2*total_states];
		lambda_s = state_history[get_circular_index(curr_state + 1)][2*total_states + total_sin_states..$];

		// Get MD adjoint variables
		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_states, total_odd_states, 1.0, A_inv[0].ptr, total_odd_states, lambda.ptr, 1, 0.0, delta.ptr, 1);

		cblas_dgemv(CblasRowMajor, CblasNoTrans, total_odd_sin_states, total_odd_sin_states, 1.0, A_s_inv[0].ptr, total_odd_sin_states, lambda_s.ptr, 1, 0.0, delta_s.ptr, 1);
		
		delta[total_odd_states..$] = lambda[total_odd_states..$];
		delta_s[total_odd_sin_states..$] = lambda_s[total_odd_sin_states..$];

		curr_state++;
	}

	override void update(AircraftStateT!AC ac_state, WakeT!AC wake, double dt) {
		omega = rotor_input.angular_velocity;
		
		immutable t_scale = abs(omega);

		auto rotor_state = ac_state.rotor_states[].filter!(rs => rs.inflow_model.frame == this.frame).front;

		auto inflow_local_freestream = local_frame.inverse_global_matrix * ac_state.freestream;
		
		advance_ratio = abs(inflow_local_freestream[0])/abs(rotor_input.angular_velocity*rotor.radius);
		axial_advance_ratio = inflow_local_freestream[2]/abs(rotor_input.angular_velocity*rotor.radius);

		//global_inverse = local_frame.global_matrix.inverse.get;
		global_inverse = local_frame.inverse_global_matrix;
		if (advance_ratio > 0) {
			immutable local_freestream = global_inverse*ac_state.freestream;
			immutable normal = Vec4(0, 0, -1, 0);
			immutable projected_freestream = local_freestream - local_freestream.dot(normal)*normal;
			immutable x_axis = Vec4(-1, 0, 0, 0);
			immutable double freestream_rotation = acos(projected_freestream.dot(x_axis)/projected_freestream.magnitude);
			local_frame.rotate(Vec3(0, 0, -1), freestream_rotation);
			local_frame.update(local_frame.parent.global_matrix);
			//global_inverse = local_frame.global_matrix.inverse.get;
			global_inverse = local_frame.inverse_global_matrix;
		}

		inflow_local_freestream = local_frame.inverse_global_matrix * ac_state.freestream;
		
		advance_ratio = abs(inflow_local_freestream[0])/abs(rotor_input.angular_velocity*rotor.radius);
		axial_advance_ratio = inflow_local_freestream[2]/abs(rotor_input.angular_velocity*rotor.radius);

		// advance_ratio = rotor_state.advance_ratio;
		// axial_advance_ratio = -rotor_state.axial_advance_ratio;

		compute_loading(rotor_state);

		advance_states(dt*t_scale);

		// The contraction ratios are only read when contraction_mapping is on, and
		// refreshing them costs ~600 off-disk inflow evaluations per update.
		if(mapping_active) {
			v_0 = compute_inflow_average_at_disk;

			auto v_inf = sqrt(advance_ratio*advance_ratio + axial_advance_ratio*axial_advance_ratio);

			foreach(z_idx, ref z_chunk; contraction_z_array) {
				auto v_z = compute_inflow_average_at_z(z_chunk);
				immutable Chunk v_0_v_z = (v_inf + v_0)/(v_inf + v_z[]);
				contraction_array[z_idx] = sqrt(v_0_v_z);
			}
		}

		// global_inverse = local_frame.inverse_global_matrix;   // This is not used anywhere, should it be removed?
		// if (advance_ratio > 0) {
		// 	immutable local_freestream = global_inverse*ac_state.freestream;
		// 	immutable normal = Vec4(0, 0, -1, 0);
		// 	immutable projected_freestream = local_freestream - local_freestream.dot(normal)*normal;
		// 	immutable x_axis = Vec4(-1, 0, 0, 0);
		// 	immutable double freestream_rotation = acos(projected_freestream.dot(x_axis)/projected_freestream.magnitude);
		// 	local_frame.rotate(Vec3(0, 0, -1), freestream_rotation);
		// 	local_frame.update(local_frame.parent.global_matrix);
		// 	global_inverse = local_frame.inverse_global_matrix;
		// }

	}

	double compute_inflow_average_at_disk() {
		Chunk v_z = 0;

		double d_psi = 2.0*PI/n_psi.to!double;
		double d_r = 1.0/n_r.to!double;
		immutable Chunk z = 0;

		foreach(psi_i; 0..n_psi) {
			immutable double psi = 2.0*PI*psi_i.to!double/n_psi.to!double;
			immutable double cos_psi = cos(psi);
			immutable double sin_psi = sin(psi);
			foreach(ref r_idx_chunk; iota(1, n_r+1, 1).chunks(chunk_size)) {
				immutable Chunk r_idx_d = r_idx_chunk.map!(a => a.to!double).staticArray!Chunk;
				immutable Chunk r_chunk = r_idx_d[]/n_r.to!double;
				immutable Chunk x_r = r_chunk[]*cos_psi;
				immutable Chunk y_r = r_chunk[]*sin_psi;
				immutable v = inflow_at_impl(this, x_r, y_r, z);
				v_z[] += v[];
			}
		}

		return v_z.sum*d_r*d_psi*1.0/PI;
	}

	Chunk compute_inflow_average_at_z(immutable Chunk z) {
		Chunk v_z = 0;

		immutable Chunk x_c = -z[]*tan_chi;

		double d_psi = 2.0*PI/n_psi.to!double;
		double d_r = 1.0/n_r.to!double;

		foreach(psi_i; 0..n_psi) {
			immutable double psi = 2.0*PI*psi_i.to!double/n_psi.to!double;
			immutable double cos_psi = cos(psi);
			immutable double sin_psi = sin(psi);
			foreach(r_j; 1..n_r+1) {
				immutable Chunk x_r = (r_j.to!double/n_r.to!double)*cos_psi;
				immutable Chunk y_r = (r_j.to!double/n_r.to!double)*sin_psi;
				immutable Chunk x = x_c[] + x_r[];
				immutable v = inflow_at_impl(this, x, y_r, z);
				v_z[] += v[];
			}
		}

		v_z[] *= d_r*d_psi*1.0/PI;
		return v_z;
	}

	@nogc Chunk compute_contraction_multiplier(immutable Chunk x, immutable Chunk y, immutable Chunk z) {
		immutable K = interpolate_contraction_ratio(z);

		immutable Chunk x_0 = z[]*tan_chi;
		immutable Chunk x_r = x_0[] + x[];

		immutable Chunk r_0_squared = x_r[]*x_r[] + y[]*y[];
		immutable Chunk r_0 = sqrt(r_0_squared);
		
		Chunk k_bar = 0;
		foreach(r_idx, ref _r_0; r_0[]) {
			if(_r_0 <= 1.0) {
				k_bar[r_idx] = K[r_idx];
			} else {
				k_bar[r_idx] = (K[r_idx] + _r_0 - 1.0)/_r_0;
			}
		}

		return k_bar;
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
	/// axial one.
	/// The components share one coordinate transform and, below the disk,
	/// one interpolation of the delayed states.
	override Vector!(4, Chunk) induced_velocity_at(immutable Vector!(4, Chunk) xyz) {
		auto v = Vector!(4, Chunk)(0);
		immutable Chunk[3] c = model_coordinates(xyz[0], xyz[1], xyz[2]);
		v[2][] = axial_inflow_at(c)[];
		if(in_plane_velocities) {
			immutable Chunk[2] v_xy = in_plane_inflow_at(c, true);
			v[0][] = v_xy[0][];
			v[1][] = v_xy[1][];
		}
		return v;
	}

	/// With release_point_advection, the velocity of the model at each point's
	/// undeformed position: carried from its release along the axis of the
	/// model's skewed wake, as far down as the mean flow takes it in the time
	/// since. That is the position linear theory evaluates its field at, and
	/// it keeps every point on the streamtube it left the disk in, however
	/// the real wake contracts.
	///
	/// A tip vortex lies on the edge of the wake, where the axial velocity
	/// jumps. The series is good inside the wake and poor outside it (30-50%
	/// out at a skew of 85 deg), so the vortex takes the velocity inside, at
	/// edge_sample_radius, less edge_fraction of it. An inboard trailer takes
	/// the velocity at its own radius.
	///
	/// With in_plane_velocities, the in-plane components at xyz are scaled
	/// with the axial one, which keeps the direction of the streamline.
	override Vector!(4, Chunk) trailed_velocity_at(immutable Vector!(4, Chunk) xyz, ref const TrailedPoints points) {
		if(!release_point_advection) {
			return induced_velocity_at(xyz);
		}

		// Depth below the disk, like model_coordinates, whichever way the
		// wake leaves it.
		immutable double through_flow = abs(average_inflow + axial_advance_ratio);
		bool[chunk_size] released;
		bool all_released = true;
		Chunk x_0 = 0, y_0 = 0, z_0 = min_release_depth;
		Chunk kept = 1.0;
		foreach(idx; 0..chunk_size) {
			immutable double r = sqrt(points.x[idx]*points.x[idx] + points.y[idx]*points.y[idx]);
			// False for points that never left the blade (NaN or zero).
			released[idx] = r > 1.0e-2 && r < 2.0 && through_flow > min_convection_speed*0.1;
			if(!released[idx]) {
				all_released = false;
				continue;
			}
			double inside = 1.0;
			if(points.tip_vortex) {
				inside = fmin(edge_sample_radius, r)/r;
				kept[idx] = 1.0 - edge_fraction(points.x[idx]/r);
			}
			z_0[idx] = fmax(min_release_depth, through_flow*points.age[idx]);
			x_0[idx] = points.x[idx]*inside - z_0[idx]*tan_chi;
			y_0[idx] = points.y[idx]*inside;
		}

		immutable double tip_speed = abs(omega*rotor.radius);
		immutable Chunk x = x_0[], y = y_0[], z = z_0[];
		Chunk axial = inflow_at_impl(this, x, y, z)[]*tip_speed;
		axial[] *= kept[];

		if(all_released && !in_plane_velocities) {
			auto v = Vector!(4, Chunk)(0);
			v[2][] = axial[];
			return v;
		}

		auto v = induced_velocity_at(xyz);
		foreach(idx; 0..chunk_size) {
			if(!released[idx]) continue;
			immutable double ratio = v[2][idx] > 1.0e-3*tip_speed ? fmin(1.5, fmax(0.0, axial[idx]/v[2][idx])) : 1.0;
			v[0][idx] *= ratio;
			v[1][idx] *= ratio;
			v[2][idx] = axial[idx];
		}
		return v;
	}

	/// How much of the axial velocity inside the wake a tip vortex on its edge
	/// is without, released where the cosine of the azimuth is cos_psi (1 and
	/// -1 at the front and back of the disk).
	///
	/// The vorticity of the edge runs around the wake, so the velocity jumps
	/// by its strength along the wake's surface. The axial part of that is all
	/// of it at the sides, and cos(chi) of it at the front and back, where the
	/// surface of a skewed wake lies flat:
	/// cos(chi)/sqrt(cos^2(chi) + cos^2(psi) sin^2(chi)).
	/// cos(chi) is kept above edge_width, for the finite width of the rolled-up
	/// edge. A vortex in the sheet moves at the mean of the two sides, so in
	/// hover, with still air outside, it is without half the velocity. Outside
	/// the sides of a flat wake the flow goes up about as fast as it comes down
	/// inside, so there it is without all of it.
	package double edge_fraction(double cos_psi) const {
		immutable double c = fmax(cos_chi, edge_width);
		return (0.5 + 0.5*sin_chi)*c/sqrt(c*c + cos_psi*cos_psi*(1.0 - c*c));
	}
	private enum double edge_width = 0.2; /// ditto

	/// Where the velocity inside the edge is read, over the radius: about
	/// where the model's downwash peaks under a lifting blade. The blade's own
	/// circulation peak will not do; on the advancing side it can move so far
	/// inboard that it misses the upwash behind the front of the disk.
	private enum double edge_sample_radius = 0.85;
	private enum double min_release_depth = 1.0e-4; /// Just below the disk.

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
	auto state = hp.state_history[0].dup;
	auto state_dot = new double[state.length];
	foreach(step; 0..6000) {
		state_dot[] = 0;
		system_derivative(state_dot, state, step*dt, dt, hp, mu, mu_z);
		state[] += dt*state_dot[];
		// As update does: the mean inflow from the new states.
		hp.average_inflow = sqrt(3.0)*iota(n).map!(k => hp.LM_c_scratch[k]*state[k]).sum;
		assert(state.all!(v => v.isFinite));
		assert(state.map!(v => abs(v)).maxElement < 1.0);
	}
	assert(hp.wake_skew > 100.0*PI/180.0);
	auto marched = state.dup;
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
	// With thrust_scaled_loads, blade loads give the mean inflow and the
	// far wake that momentum theory asks of their thrust, whatever the radial
	// distribution and the harmonics of the blades. The loads of the states
	// are 2/pi of that without it.
	import opencopter.aircraft : BladeLoadFrame;
	static struct TestChunk { Chunk dC_T; }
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
	// Trailed vortices with release_point_advection: an inboard trailer takes
	// the field at its undeformed position, wherever it really is; a tip
	// vortex half the velocity inside the wake in hover, and in edgewise
	// flight nearly all of it over the middle of the wake and almost none at
	// the sides; points that never left the blade the field where they are.
	auto hp = test_huang_peters();
	in_plane_test_state(hp, 0.0, 0.0, 0.05, 0);
	hp.axial_advance_ratio = 0;
	immutable double tip_speed = hp.omega*hp.rotor.radius;
	TrailedPoints points;
	points.x[] = 0.3;
	points.y[] = 0.4;
	points.age[] = 4.0;
	auto at = Vector!(4, Chunk)(1);
	at[0][] = 0.9*hp.rotor.radius;
	at[1][] = 0.1*hp.rotor.radius;
	at[2][] = 0.7*hp.rotor.radius;
	immutable Vector!(4, Chunk) now = at;

	double field(double x, double y, double z) {
		immutable Chunk cx = x, cy = y, cz = z;
		return inflow_at_impl(hp, cx, cy, cz)[0]*tip_speed;
	}

	assert(hp.trailed_velocity_at(now, points)[2][0] == hp.induced_velocity_at(now)[2][0]);
	hp.release_point_advection = true;
	assert(isClose(hp.trailed_velocity_at(now, points)[2][0], field(0.3, 0.4, 0.2), 1.0e-12));

	points.tip_vortex = true;
	points.x[] = 0.6*0.95;
	points.y[] = 0.8*0.95;
	assert(isClose(hp.trailed_velocity_at(now, points)[2][0], 0.5*field(0.6*0.85, 0.8*0.85, 0.2), 1.0e-12));

	points.x[0] = double.nan;
	points.x[1] = 0;
	points.y[1] = 0;
	immutable v = hp.trailed_velocity_at(now, points);
	assert(v[2][0] == hp.induced_velocity_at(now)[2][0] && v[2][1] == v[2][0]);
	assert(isClose(v[2][2], 0.5*field(0.6*0.85, 0.8*0.85, 0.2), 1.0e-12));

	in_plane_test_state(hp, 0.15, 0.0, 0.004, 0);
	assert(hp.edge_fraction(1.0) < 0.25 && hp.edge_fraction(0.0) > 0.99);
	points.tip_vortex = false;
	points.x[] = 0.3;
	points.y[] = 0.4;
	assert(isClose(hp.trailed_velocity_at(now, points)[2][3], field(0.3 - 4.0*0.15, 0.4, 4.0*0.004), 1.0e-9));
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
		assert(isClose(v[0]/a0, -0.25*sqrt(3.0)*PI*r, 1.0e-10, 1.0e-12));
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
		assert(abs(v[0]/a0 - ref_pt[2]) < 2.0e-6);
		assert(abs(v[1]/a0) < 1.0e-12);
		// The same point a quarter turn round: the radial velocity is along y.
		immutable w = in_plane_at(hp, 0.0, ref_pt[0], ref_pt[1]);
		assert(abs(w[1]/a0 - ref_pt[2]) < 2.0e-6);
		assert(abs(w[0]/a0) < 1.0e-12);
	}
}

unittest {
	// Skewed flow (60 deg), thrust and fore-aft moment loadings: the in-plane
	// velocity against an independent evaluation of the same series and
	// compositions, at points above the disk, on it and its axis, in the
	// downstream blend, and below the disk inside and outside the wake. Each
	// case has one load, so its states, and these velocities, scale with the
	// reciprocal of that load's mass flow parameter.
	// [x, y, z, v_x, v_y]
	immutable double[5][][2] reference = [[
		[0.6, 0.5, -0.4, -4.390249388807e-01, -2.166566204683e-01],
		[0.3, -0.4, 0.0, -9.514611233430e-01, 5.234761668674e-01],
		[0.0, 0.0, 0.0, -1.040778754352e+00, 0.000000000000e+00],
		[0.0, 0.0, -0.3, -5.178612945255e-01, 0.000000000000e+00],
		[-1.8, 0.5, -0.2, 3.096597389936e-01, -1.624780874454e-01],
		[-2.0, 0.5, 0.0, 2.844964595170e-01, -1.558990462493e-01],
		[-0.9, 0.3, 0.5, -1.579566172763e+00, -1.083293554155e-01],
		[1.3, 0.5, 0.4, -1.604090727769e-01, -1.202528792742e-01],
		[-0.2, -0.6, 1.0, 4.893454368693e-01, -1.987273263677e-01],
		[-1.5, 1.3, -0.1, 1.426751680164e-01, -2.088265755486e-01]
	], [
		[0.6, 0.5, -0.4, -1.723310131386e-01, -1.785997726099e-01],
		[0.3, -0.4, 0.0, -9.541652424694e-02, 5.358340984529e-01],
		[0.0, 0.0, 0.0, 7.169671511932e-01, 0.000000000000e+00],
		[0.0, 0.0, -0.3, 3.308067177952e-01, 0.000000000000e+00],
		[-1.8, 0.5, -0.2, -2.239973434347e-02, 4.147033142386e-02],
		[-2.0, 0.5, 0.0, -1.695973506081e-02, 4.963258750022e-02],
		[-0.9, 0.3, 0.5, -2.596841665322e-02, -5.207489572229e-01],
		[1.3, 0.5, 0.4, 6.451256516021e-03, -8.666334734993e-03],
		[-0.2, -0.6, 1.0, 1.753228422053e-02, -1.300634941180e-01],
		[-1.5, 1.3, -0.1, 4.581144168389e-04, 3.073713214946e-02]
	]];

	immutable double chi = PI/3.0;
	foreach(load; 0..2) {
		auto hp = test_huang_peters();
		size_t load_idx = 0;
		iterate_odds!((m, n, idx) { if(load == 1 && m == 1 && n == 2) load_idx = idx; })(hp.Mo, 0);
		in_plane_test_state(hp, sin(chi), cos(chi), 1.0e-12, load_idx);
		foreach(ref_pt; reference[load]) {
			immutable v = in_plane_at(hp, ref_pt[0], ref_pt[1], ref_pt[2]);
			assert(abs(v[0] - ref_pt[3]) < 1.0e-8);
			assert(abs(v[1] - ref_pt[4]) < 1.0e-8);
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
	// place of the contraction mapping, which is then ignored. Past a 90 deg
	// skew the mirrored evaluation reverses the in-plane components and not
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
	hp.contraction_mapping = true;
	immutable Chunk axial_on_mapped = hp.inflow_at(xyz);
	hp.contraction_mapping = false;
	immutable Chunk[2] in_plane = hp.in_plane_inflow_at(xyz);

	hp.up_flow = true;
	immutable Chunk axial_up = hp.inflow_at(xyz_mirrored);
	immutable Chunk[2] in_plane_up = hp.in_plane_inflow_at(xyz_mirrored);
	hp.up_flow = false;

	foreach(i; 0..chunk_size) {
		assert(axial_on[i] == axial_off[i]);
		assert(axial_on_mapped[i] == axial_off[i]);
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
	// Reference: scripts/huang_peters_unsteady_reference.py. This table is
	// within 1-7% of its values, and equals them with the modes scaled by
	// (0,1) x1.0000, (1,2) x0.99897, (2,3) x0.99838, (1,3) x1.0500, of
	// unknown origin; the tolerances below are far wider.
	immutable double[6][5] turning = [
		[0.383, 0.2762, -1.3498, 1.1881, -0.9845, -3.9439],
		[-0.4111, -0.3205, 0.9809, 3.9705, -4.7318, -5.5314],
		[-0.0833, 1.2458, 6.4867, -1.5577, -3.5837, 0.4294],
		[1.0709, -3.2822, -4.5794, -0.0638, -1.6595, -3.3464],
		[-3.4173, -1.5014, -2.6754, 3.7264, -0.6049, -3.8778]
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
		// Errors over the expected amplitude: axial at most 0.13 (just below
		// the disk, at the third point), in-plane 0.29. The weak x components
		// at the first three points (0.47, 0.52 and 1.25) are out by 66%, 97%
		// and 133% of themselves; the last, 1.67, is held to 2.5.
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

	// Reference: scripts/huang_peters_unsteady_reference.py. Within 1-7% of
	// its values (18% for the weak v_x at the last point), with the same
	// per-mode factors as the turning table; the tolerances are far wider.
	immutable double[3][5] switched_on = [
		[-1.9105, -3.1749, 14.7675],
		[-0.9453, -3.5276, 28.2358],
		[-1.3473, -1.0657, 26.9405],
		[-3.6657, 8.1443, 2.7567],
		[-0.3006, -4.8751, 5.6631]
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
			// Errors over the expected value: axial at most 0.077, in-plane
			// 0.32; the weak components (0.30 to 1.07) are out by up to 0.43.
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
