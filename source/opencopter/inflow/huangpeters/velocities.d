module opencopter.inflow.huangpeters.velocities;

import opencopter.inflow.huangpeters;
import opencopter.inflow.huangpeters.iteration;
import opencopter.inflow.huangpeters.math;
import opencopter.inflow.huangpeters.system;

import opencopter.config;
import opencopter.math;
import opencopter.memory;

import numd.linearalgebra.matrix;

import std.algorithm;
import std.conv;
import std.math;
import std.range;
import std.stdio;

// Nitya: What arw these different velocities?? (Eq. 3-6)
package auto compute_velocities_nh(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] coefficients, T[] coeffiecients_sin, immutable ElipticalCoords coords) {

	Chunk V = 0;

	size_t sin_idx = 0;
	auto _idx = iterate_odds!(
		(m, n, idx) {
			immutable Chunk cos_mpsi = infl.mpsi_buff[m];
			immutable Chunk Pmn = infl.P_nh_mn_bar[m][n];

			immutable Chunk alpha = coefficients[idx];
			if(m == 0) {
				immutable Chunk Qmn_cos_mpsi = infl.Qmn_bar[m][m+1][]*cos_mpsi[];
				V[] += alpha[]*Pmn[]*Qmn_cos_mpsi[];
			} else {
				immutable Chunk sin_mpsi = infl.sin_mpsi_buff[m];
				immutable Chunk beta = coeffiecients_sin[sin_idx];
				immutable Chunk Qmn_bar = infl.Qmn_bar[m][m+1][];
				sin_idx++;
				immutable Chunk a_cos = alpha[]*cos_mpsi[];
				immutable Chunk b_sin = beta[]*sin_mpsi[];

				V[] += Pmn[]*Qmn_bar[]*(a_cos[] + b_sin[]);
			}
		}
	)(infl.Mo, 0);

	iterate_evens!(
		(m, n, idx) {
			immutable Chunk cos_mpsi = infl.mpsi_buff[m];
			immutable Chunk Pmn = infl.P_md_mn_bar[m][n];

			immutable Chunk alpha = coefficients[idx];
			if(m == 0) {
				immutable Chunk Qmn_cos_mpsi = infl.Qmn_bar[m][m+1][]*cos_mpsi[];
				V[] += alpha[]*Pmn[]*Qmn_cos_mpsi[];
			} else {
				immutable Chunk sin_mpsi = infl.sin_mpsi_buff[m];
				immutable Chunk beta = coeffiecients_sin[sin_idx];
				immutable Chunk Qmn_bar = infl.Qmn_bar[m][m+1][];
				sin_idx++;
				immutable Chunk a_cos = alpha[]*cos_mpsi[];
				immutable Chunk b_sin = beta[]*sin_mpsi[];

				V[] += Pmn[]*Qmn_bar[]*(a_cos[] + b_sin[]);
			}
		}
	)(infl.Me, _idx);

	return V;
}

package auto compute_velocities_md(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] coefficients, T[] coeffiecients_sin, immutable ElipticalCoords coords) {

	Chunk V = 0;

	size_t sin_idx = 0;
	auto _idx = iterate_odds!(
		(m, n, idx) {
			immutable Chunk cos_mpsi = infl.mpsi_buff[m];
			immutable Chunk Pmn = infl.P_md_mn_bar[m][n];
			immutable Chunk alpha = coefficients[idx];

			if(m == 0) {
				immutable Chunk Qmn_cos_mpsi = infl.Qmn_bar[m][n][]*cos_mpsi[];
				V[] += alpha[]*Pmn[]*Qmn_cos_mpsi[];
			} else {
				immutable Chunk sin_mpsi = infl.sin_mpsi_buff[m];
				immutable Chunk beta = coeffiecients_sin[sin_idx];
				immutable Chunk Qmn_bar = infl.Qmn_bar[m][n][];
				sin_idx++;
				V[] += Pmn[]*Qmn_bar[]*(alpha[]*cos_mpsi[] + beta[]*sin_mpsi[]);
			}

		}
	)(infl.Mo, 0);

	iterate_evens!(
		(m, n, idx) {
			immutable Chunk cos_mpsi = infl.mpsi_buff[m];
			immutable Chunk Pmn = infl.P_md_mn_bar[m][n];
			immutable Chunk alpha = coefficients[idx];

			if(m == 0) {
				immutable Chunk Qmn_cos_mpsi = infl.Qmn_bar[m][n][]*cos_mpsi[];
				V[] += alpha[]*Pmn[]*Qmn_cos_mpsi[];
			} else {
				immutable Chunk sin_mpsi = infl.sin_mpsi_buff[m];
				immutable Chunk beta = coeffiecients_sin[sin_idx];
				immutable Chunk Qmn_bar = infl.Qmn_bar[m][n][];
				sin_idx++;
				V[] += Pmn[]*Qmn_bar[]*(alpha[]*cos_mpsi[] + beta[]*sin_mpsi[]);
			}
		}
	)(infl.Me, _idx);

	return V;
}

package auto compute_velocities_bl(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] coefficients_md, T[] coefficients_nh, T[] coefficients_md_sin, T[] coefficients_nh_sin, immutable CartisianCoords ccoords, immutable ElipticalCoords coords) {

	// Recomended buffer zone in Huang's dissertation
	immutable double eps = 0.01;

	immutable Chunk h =  zip(coords.eta[], eps.repeat).map!(a => a[0] < a[1] ? 0 : a[0] - a[1]).staticArray!Chunk;
	immutable abs_y = abs(ccoords.y);
	
	immutable Chunk b = zip(ccoords.x[], abs_y[], coords.eta[], infl.sin_chi.repeat).map!((xye) {
		if(xye[0].isNaN || xye[1].isNaN || xye[2].isNaN || xye[3].isNaN) {
			return 0;
		}
		if(xye[0] <= 0.0 && xye[1] <= 1.0) {
			return 20.0*(1.0 - xye[1]*xye[1]*xye[3]/(1.0 + xye[2]*xye[2]));
		} else if(xye[0] <= 0.0 && xye[1] > 1.0) {
			return 20.0*(1.0 - xye[1]*xye[1]*xye[3]/((1.0 + xye[2]*xye[2]) + 0.615*(xye[1]*xye[1] - 1.0)));
		} else if(xye[0] > 0.0 && xye[1] <= 1.0) {
			return 20.0*(1.0 - (xye[0]*xye[0] + xye[1]*xye[1])*xye[3]/(1.0 + xye[2]*xye[2]));
		} else if(xye[0] > 0.0 && xye[1] > 1.0) {
			return 20.0*(1.0 - (xye[0]*xye[0] + xye[1]*xye[1])*xye[3]/((1.0 + xye[2]*xye[2]) + 0.615*(xye[1]*xye[1] - 1.0)));
		}
		assert(false);
	}).staticArray!Chunk;

	immutable Chunk blend_denom = 1.0 + b[]*h[];

	immutable Chunk blend_nh = 1.0/blend_denom[];
	immutable Chunk blend_md = b[]*h[]/blend_denom[];
	
	immutable bool compute_nh = blend_nh[].map!(a => !a.isClose(0.0)).fold!((res, a) => res |= a)(false);
	immutable bool compute_md = blend_md[].map!(a => !a.isClose(0.0)).fold!((res, a) => res |= a)(false);

	auto _idx = iterate_odds!(
			(m, n, idx) {
				if(compute_md) {
					immutable Chunk Pmn_md = associated_legendre_polynomial(m, n, coords.nu, infl.P_coefficients[idx]);
					infl.P_md_mn_bar[m][n][] = Pmn_md[];
				}

				if(compute_nh) {
					immutable Chunk Pmn_nh = associated_legendre_polynomial_nh(m, n, coords.nu, infl.P_coefficients_nh[idx]);
					infl.P_nh_mn_bar[m][n][] = Pmn_nh[];
				}
			}
	)(infl.Mo, 0);

	iterate_evens!(
		(m, n, idx) {
			immutable Chunk Pmn_md = associated_legendre_polynomial(m, n, coords.nu, infl.P_coefficients[idx]);
			infl.P_md_mn_bar[m][n][] = Pmn_md[];
		}
	)(infl.Me, _idx);

	associated_legendre_function(coords.eta, infl.Qmn_bar, infl.K_table, infl.Q0_coefficients, infl.Q0_split_eta);

	foreach(m; 0..max(infl.Mo, infl.Me) + 1) {
		if(m == 0) {
			infl.mpsi_buff[m] = 1.0;
			infl.sin_mpsi_buff[m] = 0.0;
		} else if(m == 1) {
			//immutable Chunk mpsi = m.to!double*coords.psi[];
			//immutable Chunk[2] sin_cos = sincos(mpsi);

			// psi is undefined on the rotor axis; see azimuth_cos_sin.
			azimuth_cos_sin(ccoords.x, ccoords.y, infl.mpsi_buff[m], infl.sin_mpsi_buff[m]);
		} else {
			
			infl.mpsi_buff[m][] = 2.0*infl.mpsi_buff[1][]*infl.mpsi_buff[m-1][] - infl.mpsi_buff[m-2][];
			infl.sin_mpsi_buff[m][] = 2.0*infl.mpsi_buff[1][]*infl.sin_mpsi_buff[m-1][] - infl.sin_mpsi_buff[m-2][];
		}
	}

	// foreach(m; 0..max(infl.Mo, infl.Me) + 1) {
	// 	if(m == 0) {
	// 		infl.mpsi_buff[m] = 1.0;
	// 		infl.sin_mpsi_buff[m] = 0.0;
	// 	} else{
	// 		immutable Chunk mpsi = m.to!double*coords.psi[];
	// 		immutable Chunk[2] sin_cos = sincos(mpsi);

	// 		infl.mpsi_buff[m][] = sin_cos[1];
	// 		infl.sin_mpsi_buff[m] = sin_cos[0];
	// 	}
	// }

	immutable Chunk V_md = compute_md ? compute_velocities_md(infl, coefficients_md, coefficients_md_sin, coords) : Z;
	immutable Chunk V_nh = compute_nh ? compute_velocities_nh(infl, coefficients_nh, coefficients_nh_sin, coords) : Z;
	
	immutable Chunk V = blend_nh[]*V_nh[] + blend_md[]*V_md[];

	return V;
}

/// The fitted weight of the downstream blend, a function of the cosine of the
/// wake's inclination to the disk.
@nogc private double blend_weight(double cos_incl) {
	return 1.84*sqrt(cos_incl) - 4.06*cos_incl + 11.84*cos_incl^^(1.5);
}

/// A delayed time more than far_future ahead of t_now, that of a point out of
/// all proportion to the rotor, taken back by its whole revolutions at once,
/// to within one of t_now: one at a time they would never end. Any other time
/// as it is.
private enum double far_future = 1.0e6;
@nogc private double near_future(double t_d, double t_now) {
	return t_d - t_now > far_future ? t_now + fmod(t_d - t_now, 2.0*PI) : t_d;
}

/// Takes each delayed time back by whole revolutions to no later than t_now,
/// and one from before the start of the run up to the start.
@nogc private void wrap_to_past(ref Chunk t_delay, double t_now) {
	foreach(ref t_d; t_delay) {
		t_d = near_future(t_d, t_now);
		while(t_d > t_now) {
			t_d -= 2.0*PI;
		}
		if(t_d < 0.0) {
			t_d = 0.0;
		}
	}
}

@nogc package auto final_blend(double cos_chi, double sin_chi, immutable Chunk y, immutable Chunk sigma, immutable Chunk z, immutable Chunk x, immutable Chunk s_0) {

	// The blend is fitted for a wake leaving the disk downward, a skew
	// angle chi in [0, 90 deg]. Past 90 deg (net flow up through the disk:
	// a rotor tilted aft at high advance ratio) the wake leaves upward, at
	// the same inclination to the disk as at 180 deg - chi: |cos chi|. As
	// written for cos chi < 0 the root is NaN, and so is every off-disk
	// velocity the blend touches, the free wake's convection among them.
	immutable double cos_incl = std.math.abs(cos_chi);
	immutable g = blend_weight(cos_incl);
	immutable double sin_xi_2 = sin_chi*sin_chi;

	immutable Chunk f =
		zip(sigma[], sin_xi_2.repeat, g.repeat, y[], z[])
		.map!(
			(sxgy) {
				if((sxgy[0] < 0.0) || (sxgy[1] <= 1.0e-14) || ((sxgy[0] < 0.0) && (abs(sxgy[4]) <= 1.0e-14))) {
					return 0.0;
				} else {
					if(abs(sxgy[3]) <= 1.0) {
						return sxgy[1]/(sxgy[1] + sxgy[0]*sxgy[2]);
					} else {
						return sxgy[1]/(sxgy[1] + (sxgy[0] + 1.5*sqrt(sxgy[3]*sxgy[3] - 1.0))*sxgy[2]);
					}
				}
				assert(false);
			}
		)
		.staticArray!Chunk;
		// zip(sigma[], sin_xi_2.repeat, g.repeat, y[], z[], x[], s_0[])
		// .map!(
		// 	(sxgy) {
		// 		if((sxgy[0] < 0.0) || (sxgy[1] <= 1.0e-14) || ((sxgy[0] < 0.0) && (abs(sxgy[4]) <= 1.0e-14)) || (sxgy[5] > -sxgy[6]) /+|| (sxgy[4] > 0.0)+/) {
		// 			return 0.0;
		// 		} else {
		// 			if(abs(sxgy[3]) <= 1.0) {
		// 				return sxgy[1]/(sxgy[1] + sxgy[0]*sxgy[2]);
		// 			} else {
		// 				return sxgy[1]/(sxgy[1] + (sxgy[0] + 1.5*sqrt(sxgy[3]*sxgy[3] - 1.0))*sxgy[2]);
		// 			}
		// 		}
		// 		assert(false);
		// 	}
		// )
		// .staticArray!Chunk;
	return f;
}

package auto compute_velocities_final(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] a, T[] alpha, T[] delta, T[] lambda, T[] b, T[] beta, T[] delta_s, T[] lambda_s, immutable CartisianCoords ccoords, Chunk t, immutable Chunk x_0, immutable Chunk z_0, bool above_disk) {

	immutable auto coords = to_eliptical(ccoords);

	immutable Chunk y2z2 = ccoords.y[]*ccoords.y[] + ccoords.z[]*ccoords.z[];
	//immutable Chunk y2z2 = ccoords.x[]*ccoords.x[] + ccoords.y[]*ccoords.y[] + ccoords.z[]*ccoords.z[];
	// Point by point: LDC 1.43 at -O2 gets the same written with zip and map
	// wrong in all but the first.
	Chunk s_0 = void;
	foreach(e; 0..chunk_size) s_0[e] = y2z2[e] < 1.0 ? sqrt(1.0 - y2z2[e]) : 0.0;
	
	immutable Chunk neg_s_0 = -s_0[];
	immutable Chunk neg_y = -ccoords.y[];
	immutable Chunk sigma = -ccoords.x[] - s_0[];
	immutable Chunk sigma_p_s = sigma[] + s_0[];

	Chunk f = final_blend(infl.cos_chi, infl.sin_chi, ccoords.y, sigma, ccoords.z, ccoords.x, s_0);
	immutable bool compute_ds = f[].map!(a => !a.isClose(0.0)).fold!((res, a) => res |= a)(false);
	
	immutable Chunk V_bl = compute_velocities_bl(infl, a, alpha, b, beta, ccoords, coords);
	Chunk V_ds = 0.0;
	if(compute_ds) {

		Chunk t_delay = t[] - sigma[]*(infl.sin_chi/infl.convection_speed);

		foreach(c_idx, ref t_d; t_delay) {
			if(t_d > infl.times[infl.get_circular_index(infl.curr_state)]) {
				t_d = near_future(t_d, infl.times[infl.get_circular_index(infl.curr_state)]);
				while(t_d > infl.times[infl.get_circular_index(infl.curr_state)]) {
					if(abs(f[c_idx]) > 1.0e-14) {
						writeln("Dealing with the future: ", ccoords.x[c_idx], ", ", ccoords.y[c_idx], ", ", ccoords.z[c_idx], ", ", ccoords.x[c_idx]^^2.0+ccoords.y[c_idx]^^2.0 + ccoords.z[c_idx]^^2.0, ", f: ", f[c_idx]);
					}
					
					t_d -= 2.0*PI;
				}
			}
		}

		wrap_to_past(t_delay, infl.times[infl.get_circular_index(infl.curr_state)]);

		infl.interpolate_to_time(t_delay, infl.time_delay_alpha_2, infl.time_delay_a_2, infl.time_delay_beta_2, infl.time_delay_b_2);

		immutable CartisianCoords[3] ccoords_ds = [
			CartisianCoords(neg_s_0, ccoords.y, ccoords.z),
			CartisianCoords(s_0, neg_y, ccoords.z),
			CartisianCoords(sigma_p_s, neg_y, ccoords.z)
		];

		immutable ElipticalCoords[3] coords_ds = [
			to_eliptical(ccoords_ds[0]),
			to_eliptical(ccoords_ds[1]),
			to_eliptical(ccoords_ds[2])
		];

		immutable Chunk v_ds_bl = compute_velocities_bl(infl,
			infl.time_delay_a_2[0..infl.total_states],
			infl.time_delay_alpha_2[0..infl.total_states],

			infl.time_delay_b_2[0..infl.total_sin_states],
			infl.time_delay_beta_2[0..infl.total_sin_states],
			
			ccoords_ds[0],
			coords_ds[0]
		);
		immutable Chunk v_ds_bl_a_1 = compute_velocities_bl(infl,
			infl.time_delay_a_2[infl.total_states..$],
			infl.time_delay_alpha_2[infl.total_states..$],

			infl.time_delay_b_2[infl.total_sin_states..$],
			infl.time_delay_beta_2[infl.total_sin_states..$],
			
			ccoords_ds[1],
			coords_ds[1]
		);
		immutable Chunk v_ds_bl_a_2 = compute_velocities_bl(infl,
			delta,
			lambda,
			delta_s,
			lambda_s,
			ccoords_ds[2],
			coords_ds[2]
		);

		V_ds[] = v_ds_bl[] + v_ds_bl_a_1[] - v_ds_bl_a_2[];
	}
	Chunk one_m_f = 1.0 - f[];

	immutable Chunk V_ds_f = V_ds[]*f[];
	immutable Chunk V = V_bl[]*one_m_f[] + V_ds_f[];

	return V;
}

package auto compute_velocities_final_adjoint(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] a, T[] alpha, T[] delta, T[] lambda, T[] b, T[] beta, T[] delta_s, T[] lambda_s, immutable CartisianCoords ccoords, Chunk t, immutable Chunk x_0, immutable Chunk z_0) {

	immutable auto coords = to_eliptical(ccoords);

	immutable Chunk y2z2 = ccoords.y[]*ccoords.y[] + ccoords.z[]*ccoords.z[];
	// Point by point: LDC 1.43 at -O2 gets the same written with zip and map
	// wrong in all but the first.
	Chunk s_0 = void;
	foreach(e; 0..chunk_size) s_0[e] = y2z2[e] < 1.0 ? sqrt(1.0 - y2z2[e]) : 0.0;

	immutable Chunk neg_s_0 = -s_0[];
	immutable Chunk neg_y = -ccoords.y[];
	immutable Chunk sigma = -ccoords.x[] - s_0[];
	immutable Chunk sigma_p_s = sigma[] + s_0[];

	Chunk f = final_blend(infl.cos_chi, infl.sin_chi, ccoords.y, sigma, ccoords.z, ccoords.x, s_0);

	immutable bool compute_ds = f[].map!(a => !a.isClose(0.0)).fold!((res, a) => res |= a)(false);

	immutable Chunk V_bl = compute_velocities_bl(infl, delta, lambda, delta_s, lambda_s, ccoords, coords);
	Chunk V_ds = 0.0;

	if(compute_ds) {
		Chunk t_delay = t[] + sigma[]*(infl.sin_chi/infl.convection_speed);

		wrap_to_past(t_delay, infl.times[infl.get_circular_index(infl.curr_state)]);

		infl.interpolate_to_time(t_delay, infl.time_delay_alpha_2, infl.time_delay_a_2, infl.time_delay_beta_2, infl.time_delay_b_2);

		immutable CartisianCoords[3] ccoords_ds = [
			CartisianCoords(neg_s_0, ccoords.y, ccoords.z),
			CartisianCoords(s_0, neg_y, ccoords.z),
			CartisianCoords(sigma_p_s, neg_y, ccoords.z)
		];

		immutable ElipticalCoords[3] coords_ds = [
			to_eliptical(ccoords_ds[0]),
			to_eliptical(ccoords_ds[1]),
			to_eliptical(ccoords_ds[2])
		];

		immutable Chunk v_ds_bl_a = compute_velocities_bl(infl,
			infl.time_delay_a_2[infl.total_states..$],
			infl.time_delay_alpha_2[infl.total_states..$],
			
			infl.time_delay_b_2[infl.total_sin_states..$],
			infl.time_delay_beta_2[infl.total_sin_states..$],

			ccoords_ds[0],
			coords_ds[0]
		);

		immutable Chunk v_ds_bl_1 = compute_velocities_bl(infl,
			infl.time_delay_a_2[0..infl.total_states],
			infl.time_delay_alpha_2[0..infl.total_states],
			
			infl.time_delay_b_2[0..infl.total_sin_states],
			infl.time_delay_beta_2[0..infl.total_sin_states],

			ccoords_ds[1],
			coords_ds[1]
		);
		immutable Chunk v_ds_bl_2 = compute_velocities_bl(infl,
			a,
			alpha,
			b,
			beta,
			ccoords_ds[2],
			coords_ds[2]
		);

		V_ds[] = v_ds_bl_a[] + v_ds_bl_1[] - v_ds_bl_2[];
	}
	
	Chunk one_m_f = 1.0 - f[];

	immutable Chunk V_ds_f = V_ds[]*f[];
	immutable Chunk V = V_bl[]*one_m_f[] + V_ds_f[];

	return V;
}

/// The axial velocity of the swing of the states: what is left of them without
/// their steady part.
private auto swing_inflow_at_impl(ArrayContainer AC, C)(HuangPetersInflowT!AC infl, auto ref C x, auto ref C y, auto ref C z) {
	
	static import opencopter.math;

	bool all_nan = x[].map!(a => a.isNaN).fold!((res, a) => res && a)(true);
	if(all_nan) {
		Chunk V = 0;
		return V;
	}

	immutable all_below_disk = z[].map!(a => a > 0).fold!((res, a) => a && res)(true);
	immutable all_above_or_on_disk = z[].map!(a => (a <= 0)).fold!((res, a) => a && res)(true);

	immutable all_somewhere = !all_above_or_on_disk && !all_below_disk;

	import core.stdc.stdio : printf;

	CartisianCoords coords = CartisianCoords(x, y, z);

	Chunk V_above = 0;
	Chunk V_below = 0;

	if(all_above_or_on_disk || all_somewhere) {
		Chunk t = infl.times[infl.get_circular_index(infl.curr_state)];

		V_above = compute_velocities_final(infl, infl.swing_a, infl.swing_alpha, infl.swing_delta, infl.swing_lambda, infl.swing_b, infl.swing_beta, infl.swing_delta_s, infl.swing_lambda_s, coords, t, x, z, true);
		if(all_above_or_on_disk && !all_somewhere) {
			return V_above;
		}
	}
	
	if(all_below_disk || all_somewhere) {	
		immutable tan_chi = infl.tan_chi;
		immutable Chunk x_offset = z[]*tan_chi;
		immutable Chunk x0_1 = x[] + x_offset[];
		immutable Chunk y0_1 = y[];
		immutable Chunk x0_2 = -x0_1[];
		immutable Chunk y0_2 = -y[];
		immutable Chunk zero = 0;

		Chunk s = z[]*z[] + x_offset[]*x_offset[];
		s = sqrt(s);
		immutable Chunk t = infl.times[infl.get_circular_index(infl.curr_state)];

		// s is a distance, in radii; the wake covers it at convection_speed.
		immutable Chunk t_minus = s[]/infl.convection_speed;
		Chunk t_delay = t[] - t_minus[];

		wrap_to_past(t_delay, infl.times[infl.get_circular_index(infl.curr_state)]);

		infl.interpolate_to_time(t_delay, infl.time_delay_alpha, infl.time_delay_a, infl.time_delay_beta, infl.time_delay_b);

		CartisianCoords coords1 = CartisianCoords(x0_1, y0_1, zero);
		CartisianCoords coords2 = CartisianCoords(x0_2, y0_2, zero);

		immutable Chunk v_f = compute_velocities_final(infl,
			infl.time_delay_a[0..infl.total_states],
			infl.time_delay_alpha[0..infl.total_states],
			infl.time_delay_a[infl.total_states..$],
			infl.time_delay_alpha[infl.total_states..$],

			infl.time_delay_b[0..infl.total_sin_states],
			infl.time_delay_beta[0..infl.total_sin_states],
			infl.time_delay_b[infl.total_sin_states..$],
			infl.time_delay_beta[infl.total_sin_states..$],

			coords1,
			t_delay,
			x,
			z,
			false
		);

		immutable Chunk v_f_a_1 = compute_velocities_final_adjoint(infl,
			infl.time_delay_a[0..infl.total_states],
			infl.time_delay_alpha[0..infl.total_states],
			infl.time_delay_a[infl.total_states..$],
			infl.time_delay_alpha[infl.total_states..$],
			
			infl.time_delay_b[0..infl.total_sin_states],
			infl.time_delay_beta[0..infl.total_sin_states],
			infl.time_delay_b[infl.total_sin_states..$],
			infl.time_delay_beta[infl.total_sin_states..$],

			coords2,
			t_delay,
			x,
			z
		);

		immutable Chunk neg_z = -z[];
		
		immutable Chunk x3 = -x[];

		CartisianCoords coords3 = CartisianCoords(x3, y0_2, neg_z);

		immutable Chunk v_f_a_2 = compute_velocities_final_adjoint(infl,
			infl.swing_a,
			infl.swing_alpha,
			infl.swing_delta,
			infl.swing_lambda,

			infl.swing_b,
			infl.swing_beta,
			infl.swing_delta_s,
			infl.swing_lambda_s,

			coords3,
			t,
			x,
			z
		);

		V_below = v_f[] + v_f_a_1[] - v_f_a_2[];
		
		if(all_below_disk && !all_somewhere) {
			return V_below;
		}
	}

	// Merge results
	if(all_somewhere) {
		Chunk V = 0;
		foreach(c_idx; 0..chunk_size) {
			if(z[c_idx] > 0) {
				V[c_idx] = V_below[c_idx];
			} else {
				V[c_idx] = V_above[c_idx];
			}
		}
		return V;
	}

	assert(false);
}

unittest {
	import std.math : cos, sin, isFinite, PI, abs;
	// The off-disk blend past a 90 deg wake skew (the wake leaving the disk
	// upward) is finite, and is the blend of the mirrored skew 180 deg - chi:
	// the wake's inclination to the disk is what sets it.
	Chunk y, sigma, z, x, s_0;
	foreach(i; 0..Chunk.length) {
		y[i] = -1.2 + 0.35*i;
		sigma[i] = 0.1 + 0.4*i;
		z[i] = 0.05*i;
		x[i] = -0.5;
		s_0[i] = 0.0;
	}
	foreach(chi_deg; [95.0, 120.0, 150.0, 179.0]) {
		immutable double chi = chi_deg*PI/180.0;
		immutable double mirrored = PI - chi;
		immutable Chunk f = final_blend(cos(chi), sin(chi), y, sigma, z, x, s_0);
		immutable Chunk f_m = final_blend(cos(mirrored), sin(mirrored), y, sigma, z, x, s_0);
		foreach(i; 0..Chunk.length) {
			assert(isFinite(f[i]));
			assert(abs(f[i] - f_m[i]) <= 1.0e-12);
		}
	}
}

// ---------------------------------------------------------------------------
// In-plane (x, y) induced velocity.
//
// The MD states are the coefficients of velocity potentials (Morillo and
// Peters, J. Aircraft 39(5), 2002; Yu and Peters, 29th European Rotorcraft
// Forum, 2003; Fei and Peters, AHS 69th Forum, 2013): above and on the disk
//
//     v = sum a_n^m grad(sigma_n^m Phi_(n+1)^m + varsigma_n^m Phi_(n-1)^m),
//     Phi_n^m = P_n^m(nu) Q_n^m(i eta) cos(m psi)   (sin for the sine states),
//
// whose z component is what compute_velocities_md sums. The functions below
// take the x and y components of the same gradient and put them through the
// same compositions as the axial component. They leave the axial path alone.
// ---------------------------------------------------------------------------

/// p and dp/dx of the polynomial c[0]*(c[1] + c[2] x + c[3] x^2 + ...).
@nogc private void polynomial_and_derivative(const double[] c, immutable Chunk x, ref Chunk p, ref Chunk dp) {
	// Point by point: LDC 1.43 at -O2 and -O3 compiles the same recurrence
	// written with whole chunks to a slope of zero in all but the first.
	foreach(e; 0..chunk_size) {
		double value = 0.0;
		double slope = 0.0;
		foreach_reverse(j; 1..c.length) {
			slope = slope*x[e] + value;
			value = value*x[e] + c[j];
		}
		p[e] = value*c[0];
		dp[e] = slope*c[0];
	}
}

unittest {
	// Every point of a chunk, also in an optimized build.
	double[5] c = [2.0, 0.3, -1.1, 0.7, 2.2];
	Chunk x, p, dp;
	foreach(e; 0..chunk_size) x[e] = -0.8 + 0.2*e;
	polynomial_and_derivative(c, x, p, dp);
	foreach(e; 0..chunk_size) {
		immutable double t = x[e];
		assert(abs(p[e] - 2.0*(0.3 + t*(-1.1 + t*(0.7 + t*2.2)))) < 1.0e-12);
		assert(abs(dp[e] - 2.0*(-1.1 + t*(1.4 + t*6.6))) < 1.0e-12);
	}
}

/// nu^2 + eta^2 is zero on the disk rim, where the gradient is singular. It is
/// held above this value, which only matters within about 0.005 R of the rim.
private immutable double in_plane_rim_floor = 0.01;

/// The x and y components of sum a_n^m grad(Psi_n^m) at points on or above the
/// disk (z <= 0), for the cosine coefficients and the sine ones.
///
/// Each Phi is written as p(nu) q(eta) C_m(x, y), with p the polynomial factor
/// of P_n^m, q = Q_n^m/(1 + eta^2)^(m/2) and C_m = Re or Im of (x + i y)^m, so
/// that nothing is divided by the distance from the rotor axis: the m = 1
/// terms have a finite, non-zero in-plane velocity there.
package Chunk[2] compute_velocities_md_in_plane(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] coefficients, T[] coefficients_sin, immutable CartisianCoords ccoords, immutable ElipticalCoords coords) {

	immutable long M = cast(long)infl.Q_ip.length - 1;

	Chunk eta_bounded = coords.eta;
	foreach(i; 0..eta_bounded.length) {
		if(eta_bounded[i] > Q_eta_max) {
			eta_bounded[i] = Q_eta_max;
		}
	}
	immutable Chunk eta = eta_bounded;
	immutable Chunk nu = coords.nu;

	associated_legendre_function(eta, infl.Q_ip, infl.K_table_ip, infl.Q0_coefficients_ip, infl.Q0_split_eta_ip);

	immutable Chunk ope = 1.0 + eta[]*eta[];
	immutable Chunk sqrt_ope = sqrt(ope);
	immutable Chunk rope = 1.0/sqrt_ope[];
	immutable Chunk inv_ope = 1.0/ope[];

	// The diagonal Q_m^m, which associated_legendre_function leaves out: the
	// same recurrence in m, taken at n = m.
	foreach(m; 1..M + 1) {
		immutable double k = infl.K_table_ip[m - 1][m];
		infl.Q_ip[m][m][] = rope[]*(infl.Q_ip[m - 1][m - 1][] - k*eta[]*infl.Q_ip[m - 1][m][]);
	}

	Chunk D = nu[]*nu[] + eta[]*eta[];
	foreach(i; 0..D.length) {
		if(D[i] < in_plane_rim_floor) {
			D[i] = in_plane_rim_floor;
		}
	}
	immutable Chunk inv_D = 1.0/D[];

	// Re and Im of (x + i y)^m, and (1 + eta^2)^(-m/2).
	infl.re_ip[0][] = 1.0;
	infl.im_ip[0][] = 0.0;
	infl.rope_ip[0][] = 1.0;
	foreach(m; 1..M + 1) {
		infl.re_ip[m][] = infl.re_ip[m - 1][]*ccoords.x[] - infl.im_ip[m - 1][]*ccoords.y[];
		infl.im_ip[m][] = infl.re_ip[m - 1][]*ccoords.y[] + infl.im_ip[m - 1][]*ccoords.x[];
		infl.rope_ip[m][] = infl.rope_ip[m - 1][]*rope[];
	}

	Chunk vx = 0.0;
	Chunk vy = 0.0;

	size_t sin_idx = 0;

	void add_state(long m, long n, size_t idx) {
		// SR (x, y) C_m + SF grad(C_m) is the in-plane gradient of Psi_n^m.
		Chunk SR = 0.0;
		Chunk SF = 0.0;
		Chunk p, dp, dQ;
		immutable double md = m.to!double;
		foreach(pass; 0..2) {
			immutable long k = pass == 0 ? n + 1 : n - 1;
			immutable double w = pass == 0 ? infl.sigma_ip[idx] : infl.varsigma_ip[idx];
			polynomial_and_derivative(pass == 0 ? infl.P_ip_upper[idx] : infl.P_ip_lower[idx], nu, p, dp);

			immutable Chunk Q = infl.Q_ip[m][k];
			immutable double kd = k.to!double;
			if(k > m) {
				immutable double inv_K = 1.0/infl.K_table_ip[m][k];
				immutable Chunk Q_lower = infl.Q_ip[m][k - 1];
				immutable Chunk dQ_num = eta[]*Q[]*kd - Q_lower[]*inv_K;
				dQ[] = inv_ope[]*dQ_num[];
			} else {
				immutable double inv_K = 1.0/K(m, m);
				immutable Chunk Q_upper = infl.Q_ip[m][k + 1];
				immutable Chunk dQ_num = eta[]*Q[]*(kd + 1.0) + Q_upper[]*inv_K;
				dQ[] = -inv_ope[]*dQ_num[];
			}

			immutable Chunk q = Q[]*infl.rope_ip[m][];
			immutable Chunk dq = infl.rope_ip[m][]*(dQ[] - md*eta[]*Q[]*inv_ope[]);

			SR[] += inv_D[]*(eta[]*p[]*dq[] - nu[]*dp[]*q[])*w;
			SF[] += p[]*q[]*w;
		}

		immutable Chunk a = coefficients[idx];
		if(m == 0) {
			vx[] += a[]*SR[]*ccoords.x[];
			vy[] += a[]*SR[]*ccoords.y[];
		} else {
			immutable Chunk b = coefficients_sin[sin_idx];
			sin_idx++;
			immutable Chunk C = a[]*infl.re_ip[m][] + b[]*infl.im_ip[m][];
			immutable Chunk C_x = md*(a[]*infl.re_ip[m - 1][] + b[]*infl.im_ip[m - 1][]);
			immutable Chunk C_y = md*(b[]*infl.re_ip[m - 1][] - a[]*infl.im_ip[m - 1][]);
			vx[] += C[]*SR[]*ccoords.x[] + SF[]*C_x[];
			vy[] += C[]*SR[]*ccoords.y[] + SF[]*C_y[];
		}
	}

	auto _idx = iterate_odds!((m, n, idx) => add_state(m, n, idx))(infl.Mo, 0);
	iterate_evens!((m, n, idx) => add_state(m, n, idx))(infl.Me, _idx);

	Chunk[2] V;
	V[0] = vx;
	V[1] = vy;
	return V;
}

/// The in-plane counterpart of compute_velocities_final, after Huang,
/// "Potential-flow Inflow Model Including Wake Distortion and Contraction"
/// (Ph.D. dissertation, Washington University in St. Louis, 2015), eqs. (4.7),
/// (4.10)-(4.13), (4.16) and (4.17). The downstream composition of the axial
/// form is v(a) = v(b) + v*(R b) - v*(R a), with R the half turn about the
/// rotor axis. R reverses the in-plane components of a gradient, so here the
/// two reflected terms change sign. It is exact at a 90 deg skew and is
/// blended in below that with a fitted weight. The thesis's change of
/// variable for the in-plane velocity on the disk (its eq. 3.38) is not used:
/// the blended field is the Morillo-Duffy one throughout.
package Chunk[2] compute_velocities_final_in_plane(ArrayContainer AC, T)(HuangPetersInflowT!AC infl, T[] a, T[] delta, T[] b, T[] delta_s, immutable CartisianCoords ccoords, Chunk t, bool adjoint) {

	immutable auto coords = to_eliptical(ccoords);

	// cos_chi is of the mirrored skew past 90 deg, so not negative. The
	// known point b lies on a sphere of radius rho = sqrt(cos chi), not on
	// the unit sphere of the axial form: that keeps it off the disk rim,
	// where the in-plane gradient is singular.
	immutable double cos_incl = infl.cos_chi;
	immutable double sin_chi_sq = infl.sin_chi*infl.sin_chi;
	immutable double g = blend_weight(cos_incl);
	immutable double f_0 = (1.0 - cos_incl)^^(5.0/3.0)*sin_chi_sq;

	Chunk s_0_m, sigma_m, f_m;
	foreach(c_idx; 0..chunk_size) {
		immutable double x = ccoords.x[c_idx];
		immutable double y2z2 = ccoords.y[c_idx]*ccoords.y[c_idx] + ccoords.z[c_idx]*ccoords.z[c_idx];
		immutable bool inside = y2z2 < cos_incl;
		s_0_m[c_idx] = inside ? sqrt(cos_incl - y2z2) : 0.0;
		sigma_m[c_idx] = -x - s_0_m[c_idx];

		// The distance the blend is measured over, eq. (4.17).
		double sigma_prime = -x;
		if(inside) {
			sigma_prime = (x*x + y2z2 < 1.0) ? 0.0 : -x - sqrt(1.0 - y2z2);
		}

		// isNaN: a point that is not there (the padding of a chunk).
		if(!(sigma_m[c_idx] >= 0.0) || (sin_chi_sq <= 1.0e-14)) {
			f_m[c_idx] = 0.0;
			if(sigma_m[c_idx].isNaN) {
				s_0_m[c_idx] = 0.0;
			}
		} else {
			f_m[c_idx] = f_0/(sin_chi_sq + fmax(sigma_prime, 0.0)*g);
		}
	}
	immutable Chunk s_0 = s_0_m;
	immutable Chunk sigma = sigma_m;
	immutable Chunk f = f_m;

	immutable Chunk neg_s_0 = -s_0[];
	immutable Chunk neg_y = -ccoords.y[];
	immutable Chunk sigma_p_s = sigma[] + s_0[];

	immutable bool compute_ds = f[].map!(v => !v.isClose(0.0)).fold!((res, v) => res |= v)(false);

	// The field asked for: the velocity's, or with adjoint set its adjoint's.
	immutable Chunk[2] V_bl = adjoint
		? compute_velocities_md_in_plane(infl, delta, delta_s, ccoords, coords)
		: compute_velocities_md_in_plane(infl, a, b, ccoords, coords);

	Chunk[2] V = V_bl;

	if(compute_ds) {
		immutable double delay_sign = adjoint ? 1.0 : -1.0;
		Chunk t_delay = t[] + sigma[]*(delay_sign*infl.sin_chi/infl.convection_speed);

		wrap_to_past(t_delay, infl.times[infl.get_circular_index(infl.curr_state)]);

		infl.interpolate_to_time(t_delay, infl.time_delay_alpha_2, infl.time_delay_a_2, infl.time_delay_beta_2, infl.time_delay_b_2);

		immutable CartisianCoords c_b = CartisianCoords(neg_s_0, ccoords.y, ccoords.z);
		immutable CartisianCoords c_Rb = CartisianCoords(s_0, neg_y, ccoords.z);
		immutable CartisianCoords c_Ra = CartisianCoords(sigma_p_s, neg_y, ccoords.z);

		auto a_delayed = infl.time_delay_a_2[0..infl.total_states];
		auto delta_delayed = infl.time_delay_a_2[infl.total_states..$];
		auto b_delayed = infl.time_delay_b_2[0..infl.total_sin_states];
		auto delta_s_delayed = infl.time_delay_b_2[infl.total_sin_states..$];

		// The adjoint field takes the two coefficient sets the other way round.
		immutable Chunk[2] v_b = compute_velocities_md_in_plane(infl, adjoint ? delta_delayed : a_delayed, adjoint ? delta_s_delayed : b_delayed, c_b, to_eliptical(c_b));
		immutable Chunk[2] v_Rb = compute_velocities_md_in_plane(infl, adjoint ? a_delayed : delta_delayed, adjoint ? b_delayed : delta_s_delayed, c_Rb, to_eliptical(c_Rb));
		immutable Chunk[2] v_Ra = compute_velocities_md_in_plane(infl, adjoint ? a : delta, adjoint ? b : delta_s, c_Ra, to_eliptical(c_Ra));

		immutable Chunk one_m_f = 1.0 - f[];
		foreach(k; 0..2) {
			immutable Chunk V_ds = v_b[k][] - v_Rb[k][] + v_Ra[k][];
			V[k][] = V_bl[k][]*one_m_f[] + V_ds[]*f[];
		}
	}

	return V;
}

/// The in-plane counterpart of inflow_at_impl, in the inflow frame and in tip
/// speeds. Below the disk the adjoint theorem v(a) = v(b) + v*(-b) - v*(-a)
/// holds for the whole vector as it stands: the reflection through the hub
/// leaves a gradient's components unchanged.
/++
 +	delayed_states_ready: the delayed states (time_delay_a and friends) were
 +	just interpolated for these points' delay by inflow_at_impl at the same
 +	z, so they are not interpolated again. The delay depends on z only.
 +/
private Chunk[2] swing_in_plane_inflow_at_impl(ArrayContainer AC, C)(HuangPetersInflowT!AC infl, auto ref C x, auto ref C y, auto ref C z, bool delayed_states_ready = false) {

	Chunk[2] V;
	V[0][] = 0.0;
	V[1][] = 0.0;

	immutable bool all_nan = x[].map!(v => v.isNaN).fold!((res, v) => res && v)(true);
	if(all_nan) {
		return V;
	}

	immutable any_below = z[].map!(v => v > 0).fold!((res, v) => res || v)(false);
	immutable any_above = z[].map!(v => !(v > 0)).fold!((res, v) => res || v)(false);

	Chunk[2] V_above = V;
	Chunk[2] V_below = V;

	if(any_above) {
		Chunk t = infl.times[infl.get_circular_index(infl.curr_state)];
		V_above = compute_velocities_final_in_plane(infl, infl.swing_a, infl.swing_delta, infl.swing_b, infl.swing_delta_s, CartisianCoords(x, y, z), t, false);
	}

	if(any_below) {
		immutable Chunk x_offset = z[]*infl.tan_chi;
		immutable Chunk x_b = x[] + x_offset[];
		immutable Chunk neg_x_b = -x_b[];
		immutable Chunk neg_x = -x[];
		immutable Chunk neg_y = -y[];
		immutable Chunk neg_z = -z[];
		immutable Chunk zero = 0;

		immutable double t_now = infl.times[infl.get_circular_index(infl.curr_state)];
		immutable Chunk t = t_now;
		immutable Chunk s_sq = z[]*z[] + x_offset[]*x_offset[];
		immutable Chunk s = sqrt(s_sq);
		Chunk t_delay = t[] - s[]/infl.convection_speed;
		wrap_to_past(t_delay, t_now);

		if(!delayed_states_ready) {
			infl.interpolate_to_time(t_delay, infl.time_delay_alpha, infl.time_delay_a, infl.time_delay_beta, infl.time_delay_b);
		}

		auto a_delayed = infl.time_delay_a[0..infl.total_states];
		auto delta_delayed = infl.time_delay_a[infl.total_states..$];
		auto b_delayed = infl.time_delay_b[0..infl.total_sin_states];
		auto delta_s_delayed = infl.time_delay_b[infl.total_sin_states..$];

		immutable v_b = compute_velocities_final_in_plane(infl, a_delayed, delta_delayed, b_delayed, delta_s_delayed, CartisianCoords(x_b, y, zero), t_delay, false);
		immutable v_c = compute_velocities_final_in_plane(infl, a_delayed, delta_delayed, b_delayed, delta_s_delayed, CartisianCoords(neg_x_b, neg_y, zero), t_delay, true);
		immutable v_d = compute_velocities_final_in_plane(infl, infl.swing_a, infl.swing_delta, infl.swing_b, infl.swing_delta_s, CartisianCoords(neg_x, neg_y, neg_z), t, true);

		foreach(k; 0..2) {
			V_below[k][] = v_b[k][] + v_c[k][] - v_d[k][];
		}
	}

	foreach(k; 0..2) {
		foreach(c_idx; 0..chunk_size) {
			V[k][c_idx] = z[c_idx] > 0 ? V_below[k][c_idx] : V_above[k][c_idx];
		}
	}

	return V;
}

/// The axial induced velocity: the exact linear field of the steady part of the
/// states (linearfield.d), and the model's of the rest.
package Chunk inflow_at_impl(ArrayContainer AC, C)(HuangPetersInflowT!AC infl, auto ref C x, auto ref C y, auto ref C z) {
	Chunk V = swing_inflow_at_impl(infl, x, y, z);
	foreach(e; 0..chunk_size) {
		if(x[e].isNaN || y[e].isNaN || z[e].isNaN) continue;
		double[3] v = void;
		infl.linear_field.velocity!(2, 3)(x[e], y[e], z[e], v);
		V[e] += v[2];
	}
	return V;
}

/// ditto, the x and y components
package Chunk[2] in_plane_inflow_at_impl(ArrayContainer AC, C)(HuangPetersInflowT!AC infl, auto ref C x, auto ref C y, auto ref C z, bool delayed_states_ready = false) {
	Chunk[2] V = swing_in_plane_inflow_at_impl(infl, x, y, z, delayed_states_ready);
	foreach(e; 0..chunk_size) {
		if(x[e].isNaN || y[e].isNaN || z[e].isNaN) continue;
		double[3] v = void;
		infl.linear_field.velocity!(0, 2)(x[e], y[e], z[e], v);
		V[0][e] += v[0];
		V[1][e] += v[1];
	}
	return V;
}

unittest {
	// Delayed times are taken back to the past in whole revolutions, however
	// far ahead they are, and those not far ahead exactly as one revolution
	// at a time takes them.
	import std.math : isNaN;
	foreach(ahead; [0.0, 1.0, 7.0, 1.0e3, 9.99e5]) {
		Chunk t_delay = 2.5 + ahead;
		double expected = 2.5 + ahead;
		while(expected > 2.5) expected -= 2.0*PI;
		if(expected < 0.0) expected = 0.0;
		wrap_to_past(t_delay, 2.5);
		assert(t_delay[0] == expected);
	}
	foreach(ahead; [1.0e7, 1.0e22, 1.0e30, 1.0e34, 1.0e300]) {
		Chunk t_delay = 40.0 + ahead;
		wrap_to_past(t_delay, 40.0);
		assert(t_delay[0] <= 40.0 && t_delay[0] > 40.0 - 2.0*PI - 1.0e-9);
	}
	Chunk never = double.infinity;
	wrap_to_past(never, 40.0);
	assert(isNaN(never[0]));
}
