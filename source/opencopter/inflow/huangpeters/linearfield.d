/// The steady linear field of a disk loading, in closed form.
///
/// The acceleration potential of the loading is a sum of the modes
/// P_n^m(nu) Q_n^m(i eta) cos or sin(m psi), m + n odd, and the velocity is
/// the integral of its gradient along the straight streamlines of the wake
/// skew. Over the disk (at a height h above it) a mode is also
///
///     C_n^m/(2 pi) times the integral over a from 0 to 2 pi of
///     Q_n(w) cos or sin(m a),  w = x cos a + y sin a - i h,
///
/// of which the streamline integral, from far upstream, is elementary. The
/// potential is odd across the disk, so the field below it is the integral
/// along the whole streamline less that of the part beyond the point, which by
/// symmetry is the integral at the opposite point, above the disk.
///
/// The integral along the whole streamline is twice the one above the disk at
/// h = 0, with X where the streamline crosses the disk's plane for x and the
/// real Q_n(w). Its denominator is then sin(chi)^2 cos(a)^2 + cos(chi)^2. With
/// Q_n(w) the integral over xi from -1 to 1 of P_n(xi)/(2 (w - xi)), and |w|
/// reaching 1, the residues in exp(i a) leave of it only what the zeros of
/// that denominator give, which is in closed form (see beside): those of
/// w = xi are imaginary, and that at exp(i a) = 0 is a polynomial in xi of a
/// degree below m < n.
///
/// The other integrals are sums over angles, whose error is in closed form too
/// but for a short integral (see correct_sum).
///
/// The solution itself is that of J. T. Conway, "Analytical Solutions for the
/// General Non-Axisymmetric Linearized Actuator Disk," AIAA Paper 2003-3521,
/// who leaves the integral along the wake to be done numerically.
module opencopter.inflow.huangpeters.linearfield;

import std.math : PI;


/// x is positive upstream, z positive below the disk, as in the inflow model;
/// lengths are in radii.
///
/// angle_count is the number of angles of the two integrals, a power of 2.
struct LinearFieldT(int angle_count) {
	/// Equally spaced angles of the two integrals. Both integrands repeat,
	/// conjugated, over the second half circle, so half of each is evaluated.
	enum int angles = angle_count;
	enum int half = angles/2; /// ditto

	/// The field is singular at the disk's edge and along the wake from it.
	/// The height above the disk is at least this, in radii, and the
	/// logarithms of the streamline integral are smoothed by as much.
	enum double smoothing = 0.001;

	/// The skew is kept this far from 90 deg, for the tangent.
	private enum double least_cos = 1.0e-9;

	private int N; // the highest n
	private double[half] cos_a, sin_a;
	// [n][angle] of Q_n in the integral above the disk, for each component, the
	// real and the imaginary part; and the same for the opposite point.
	private double[half][] up_re, up_im;
	/// Of it in the integral along the whole streamline, and the wake skew that
	/// goes with them.
	private static struct Line {
		double sin_chi, cos_chi, tan_chi;
		// [n][angle] for each component
		double[half][] rows;
		// [n, m] of the loads of cos(m a) and of sin(m a)
		double[] load_c, load_s;
		// [n] of the loads summed over m at the zero of the denominator
		double[highest_n + 1] pole_re = 0, pole_im = 0;

		@nogc void set(ref const Line l) {
			sin_chi = l.sin_chi; cos_chi = l.cos_chi; tan_chi = l.tan_chi;
			rows[] = l.rows[];
			pole_re = l.pole_re; pole_im = l.pole_im;
			load_c[] = l.load_c[]; load_s[] = l.load_s[];
		}
	}
	private Line line;
	// line of each past step, for the loads that the wake carries past a point
	private Line[] past;
	private long count = 0;
	private double step_angle = 1.0, speed = 1.0;

	/// Keep the loading just added, h radians of rotation after the last one;
	/// the wake is carried at `carried` tip speeds.
	void keep(double h, double carried, double revolutions) {
		import std.math : lround;
		if(past.length == 0) {
			past = new Line[cast(size_t)(lround(revolutions*2.0*PI/h) + 1)];
			foreach(ref l; past) {
				l.rows = new double[half][](line.rows.length);
				l.load_c = new double[line.load_c.length];
				l.load_s = new double[line.load_s.length];
			}
		}
		past[cast(size_t)(count % $)].set(line);
		count++;
		step_angle = h;
		speed = carried;
	}

	/// The loading that the air a distance s down the wake left the disk with:
	/// from beyond the history, that of the last whole revolution of it at the
	/// same azimuth.
	private @nogc ref const(Line) loading_past(double s) const return {
		if(count == 0) return line;
		immutable long kept = count < past.length ? count : past.length;
		double steps = s/(speed*step_angle) + 0.5;
		immutable double revolution = 2.0*PI/step_angle;
		if(!(steps < kept)) {
			import std.math : floor;
			if(kept <= revolution || !(steps < 1.0e9)) return past[cast(size_t)((count - kept) % past.length)];
			steps -= floor((steps - kept)/revolution + 1.0)*revolution;
		}
		return past[cast(size_t)((count - 1 - cast(long)steps) % past.length)];
	}

	/// The largest n of the loads.
	this(long highest) {
		import std.math : cos, sin;
		N = cast(int)highest;
		up_re = new double[half][](2*3*(N + 1));
		up_im = new double[half][](2*3*(N + 1));
		line.rows = new double[half][](3*(N + 1));
		line.load_c = new double[(N + 1)*(N + 1)];
		line.load_s = new double[(N + 1)*(N + 1)];
		line.load_c[] = 0;
		line.load_s[] = 0;
		foreach(ref row; line.rows) row[] = 0;
		foreach(ref row; up_re) row[] = 0;
		foreach(ref row; up_im) row[] = 0;
		foreach(j; 0..half) {
			cos_a[j] = cos((j + 0.5)*2.0*PI/angles);
			sin_a[j] = sin((j + 0.5)*2.0*PI/angles);
		}
	}

	/// Start a new loading at a wake skew: call add for each mode after it.
	@nogc void reset(double sin_skew, double cos_skew) {
		import std.math : sqrt, fmax;
		immutable double cos_chi = fmax(cos_skew, least_cos);
		immutable double sin_chi = sqrt(1.0 - cos_chi*cos_chi);
		foreach(ref row; up_re) row[] = 0;
		foreach(ref row; up_im) row[] = 0;
		foreach(ref row; line.rows) row[] = 0;
		line.load_c[] = 0;
		line.load_s[] = 0;
		line.pole_re[] = 0;
		line.pole_im[] = 0;

		// The streamline integral of Q_n'(w) above the disk is Q_n(w) over
		// cos(chi) + i sin(chi) cos(a), which peaks at a = 90 deg as the skew
		// nears it. These are its quadrature weights, exact for as many
		// harmonics of the rest of the integrand as there are angles.
		line.sin_chi = sin_chi;
		line.cos_chi = cos_chi;
		line.tan_chi = sin_chi/cos_chi;

		foreach(j; 0..half) {
			immutable double t = sin_chi/(1.0 + cos_chi); // tan(chi/2)
			double re = 1.0, im = 0.0, power = 1.0;
			immutable double c1 = cos_a[j], s1 = sin_a[j];
			double c = 1.0, s = 0.0;
			foreach(k; 1..half + 1) {
				immutable double c_next = c*c1 - s*s1;
				s = s*c1 + c*s1;
				c = c_next;
				power *= t;
				// 2 (-i t)^k cos(k a), the last harmonic once
				immutable double term = (k == half ? 1.0 : 2.0)*power*c;
				final switch(k % 4) {
					case 0: re += term; break;
					case 1: im -= term; break;
					case 2: re -= term; break;
					case 3: im += term; break;
				}
			}
			weight_re[j] = 2.0*re/angles;
			weight_im[j] = 2.0*im/angles;
		}
	}
	private double[half] weight_re, weight_im;

	/// Add the load tau_c cos(m psi) + tau_s sin(m psi) of the mode (m, n),
	/// over the speed that carries it (in tip speeds, as the velocities).
	@nogc void add(long m, long n, double tau_c, double tau_s) {
		if(tau_c == 0.0 && tau_s == 0.0) return;
		immutable double scale = 1.0/mode_constant(m, n);
		immutable double opposite = n % 2 == 0 ? -1.0 : 1.0;
		line.load_c[n*(N + 1) + m] += scale*tau_c;
		line.load_s[n*(N + 1) + m] += scale*tau_s;
		if(line.sin_chi > least_pole_sin) {
			// cos(m b) and sin(m b) of exp(i b) = i tan(chi/2)
			immutable double t = line.sin_chi/(1.0 + line.cos_chi);
			immutable double inside = t^^m, outside = 1.0/inside;
			// i^m inside, and (-i)^m outside
			static immutable double[4] re_i = [1, 0, -1, 0], im_i = [0, 1, 0, -1];
			immutable double cr = 0.5*re_i[m % 4]*(inside + outside), ci = 0.5*im_i[m % 4]*(inside - outside);
			immutable double sr = 0.5*im_i[m % 4]*(inside + outside), si = -0.5*re_i[m % 4]*(inside - outside);
			line.pole_re[n] += 2.0*scale*(tau_c*cr + tau_s*sr);
			line.pole_im[n] += 2.0*scale*(tau_c*ci + tau_s*si);
		}
		foreach(j; 0..half) {
			immutable double g = scale*harmonic(m, cos_a[j], sin_a[j], tau_c, tau_s);
			// -i cos(a), -i sin(a) and 1 for the x, y and z components
			immutable double[3] re = [cos_a[j]*weight_im[j], sin_a[j]*weight_im[j], weight_re[j]];
			immutable double[3] im = [-cos_a[j]*weight_re[j], -sin_a[j]*weight_re[j], weight_im[j]];
			foreach(k; 0..3) {
				up_re[k*(N + 1) + n][j] += g*re[k];
				up_im[k*(N + 1) + n][j] += g*im[k];
				up_re[(3 + k)*(N + 1) + n][j] += opposite*g*re[k];
				up_im[(3 + k)*(N + 1) + n][j] += opposite*g*im[k];
				line.rows[k*(N + 1) + n][j] += 2.0*g*re[k];
			}
		}
	}

	/// The components from first up to last (x, y, z) at a point.
	@nogc void velocity(int first, int last)(double x, double y, double z, ref double[3] v) const {
		import std.math : fmax;
		v[] = 0;
		if(!(z > 0)) {
			above!(first, last)(x, y, fmax(-z, smoothing), 0, 1.0, v);
		} else {
			// The air keeps the wake skew that its loads left the disk with.
			const l = &loading_past(since_disk(x, y, z));
			whole!(first, last)(x, y, z, *l, v);
			above!(first, last)(-x, -y, fmax(z, smoothing), 3, -1.0, v);
		}
	}

	/// How far down the wake a point below the disk is from where its
	/// streamline crossed the disk or, if it passed under the disk's upstream
	/// edge, from below that edge; past the sides, from abreast of the hub.
	private @nogc double since_disk(double x, double y, double z) const {
		import std.math : sqrt, fmin, fmax;
		immutable double edge = y*y < 1.0 ? sqrt(1.0 - y*y) : 0.0;
		return fmin(z/line.cos_chi, fmax(edge - x, 0.0)/fmax(line.sin_chi, 1.0e-12));
	}

	private @nogc void above(int first, int last)(double x, double y, double h, int set, double sign, ref double[3] v) const {
		double[3] sum = 0;
		immutable double wi = -h;
		double[lanes][highest_n + 1] qr = void, qi = void;
		for(int j0 = 0; j0 < half; j0 += lanes) {
			double[lanes] wr = void, w2 = void;
			foreach(e; 0..lanes) {
				wr[e] = x*cos_a[j0 + e] + y*sin_a[j0 + e];
				w2[e] = wr[e]*wr[e] + wi*wi;
			}
			double least = w2[0], most = w2[0];
			foreach(e; 1..lanes) {
				least = w2[e] < least ? w2[e] : least;
				most = w2[e] > most ? w2[e] : most;
			}
			if(most < recurrence_limit) {
				upward(wr, wi, w2, qr, qi);
			} else if(!(least < recurrence_limit)) {
				downward(wr, wi, least, qr, qi);
			} else {
				double[lanes][highest_n + 1] far_r = void, far_i = void;
				double[lanes] far = void;
				foreach(e; 0..lanes) far[e] = w2[e] < recurrence_limit ? 2.0 : wr[e];
				upward(wr, wi, w2, qr, qi);
				downward(far, wi, recurrence_limit, far_r, far_i);
				foreach(n; 1..N + 1) foreach(e; 0..lanes) {
					qr[n][e] = w2[e] < recurrence_limit ? qr[n][e] : far_r[n][e];
					qi[n][e] = w2[e] < recurrence_limit ? qi[n][e] : far_i[n][e];
				}
			}
			static foreach(k; first..last) {{
				double[lanes] part = 0;
				foreach(n; 1..N + 1) {
					auto re = &up_re[(set + k)*(N + 1) + n][j0], im = &up_im[(set + k)*(N + 1) + n][j0];
					foreach(e; 0..lanes) part[e] += qr[n][e]*re[e] - qi[n][e]*im[e];
				}
				foreach(e; 0..lanes) sum[k] += part[e];
			}}
		}
		static foreach(k; first..last) v[k] += sign*sum[k];
		correct_sum!(first, last)(x, y, h, line, set == 3, sign, v);
	}

	/// Q_n(w) upward from Q_0 = log((w + 1)/(w - 1))/2.
	private @nogc void upward(ref const double[lanes] wr, double wi, ref const double[lanes] w2, ref double[lanes][highest_n + 1] qr, ref double[lanes][highest_n + 1] qi) const {
		double[lanes] ratio = void, across = void, along = void;
		foreach(e; 0..lanes) {
			ratio[e] = (w2[e] + 1.0 + 2.0*wr[e])/(w2[e] + 1.0 - 2.0*wr[e]);
			across[e] = -2.0*wi;
			along[e] = w2[e] - 1.0;
		}
		fast_log(ratio);
		fast_angle(across, along);
		foreach(e; 0..lanes) {
			qr[0][e] = 0.25*ratio[e];
			qi[0][e] = 0.5*across[e];
			qr[1][e] = wr[e]*qr[0][e] - wi*qi[0][e] - 1.0;
			qi[1][e] = wr[e]*qi[0][e] + wi*qr[0][e];
		}
		foreach(n; 1..N) {
			immutable double f = (2.0*n + 1.0)*inverse[n + 1], g = n*inverse[n + 1];
			foreach(e; 0..lanes) {
				qr[n + 1][e] = f*(wr[e]*qr[n][e] - wi*qi[n][e]) - g*qr[n - 1][e];
				qi[n + 1][e] = f*(wr[e]*qi[n][e] + wi*qr[n][e]) - g*qi[n - 1][e];
			}
		}
	}

	/// Q_n(w) downward from far enough up for any start to do, by |w|^2 of at
	/// least `least`; the sum of (2 n + 1) Q_n is 1/(w - 1).
	private @nogc void downward(ref const double[lanes] wr, double wi, double least, ref double[lanes][highest_n + 1] qr, ref double[lanes][highest_n + 1] qi) const {
		immutable int top = N + (least < 6.0 ? 9 : least < 20.0 ? 6 : 4);
		double[lanes] r2 = 0, i2 = 0, r1 = 1.0e-30, i1 = 0, sr = (2.0*top + 1.0)*1.0e-30, si = 0;
		for(int n = top; n > 0; n--) {
			immutable double f = (2.0*n + 1.0)*inverse[n], g = (n + 1.0)*inverse[n], c = 2.0*n - 1.0;
			foreach(e; 0..lanes) {
				immutable double r0 = f*(wr[e]*r1[e] - wi*i1[e]) - g*r2[e], i0 = f*(wr[e]*i1[e] + wi*r1[e]) - g*i2[e];
				r2[e] = r1[e]; i2[e] = i1[e]; r1[e] = r0; i1[e] = i0;
				sr[e] += c*r0; si[e] += c*i0;
			}
			if(n - 1 <= N) { qr[n - 1] = r1; qi[n - 1] = i1; }
		}
		foreach(e; 0..lanes) {
			// 1/((w - 1) s)
			immutable double dr = (wr[e] - 1.0)*sr[e] - wi*si[e], di = (wr[e] - 1.0)*si[e] + wi*sr[e], d = 1.0/(dr*dr + di*di);
			sr[e] = dr*d; si[e] = di*d;
		}
		foreach(n; 1..N + 1) foreach(e; 0..lanes) {
			immutable double r = qr[n][e]*sr[e] + qi[n][e]*si[e];
			qi[n][e] = qi[n][e]*sr[e] - qr[n][e]*si[e];
			qr[n][e] = r;
		}
	}

	/// Q_n(w) of real w, its logarithms smoothed.
	private @nogc void on_line(ref const double[lanes] w, ref double[lanes][highest_n + 1] q) const {
		enum double e2 = smoothing*smoothing;
		double[lanes] ratio = void;
		double[lanes] near = void; // 1 where Q_n is taken upward
		double least = double.infinity, some_near = 0;
		foreach(e; 0..lanes) {
			immutable double w2 = w[e]*w[e];
			near[e] = w2 < recurrence_limit ? 1.0 : 0.0;
			some_near += near[e];
			least = w2 < least ? w2 : least;
		}
		if(some_near > 0) {
			double[lanes] u = void;
			foreach(e; 0..lanes) {
				u[e] = near[e] > 0 ? w[e] : 0.0;
				ratio[e] = ((u[e] + 1.0)*(u[e] + 1.0) + e2)/((u[e] - 1.0)*(u[e] - 1.0) + e2);
			}
			fast_log(ratio);
			foreach(e; 0..lanes) {
				q[0][e] = 0.25*ratio[e];
				q[1][e] = u[e]*q[0][e] - 1.0;
			}
			foreach(n; 1..N) {
				immutable double f = (2.0*n + 1.0)*inverse[n + 1], g = n*inverse[n + 1];
				foreach(e; 0..lanes) q[n + 1][e] = f*u[e]*q[n][e] - g*q[n - 1][e];
			}
		}
		if(some_near < lanes) {
			double[lanes][highest_n + 1] far = void;
			double[lanes] u = void, q2 = 0, q1 = 1.0e-30;
			immutable int top = N + (least < 6.0 ? 9 : least < 20.0 ? 6 : 4);
			double[lanes] s = (2.0*top + 1.0)*1.0e-30;
			foreach(e; 0..lanes) u[e] = near[e] > 0 ? 2.0 : w[e];
			for(int n = top; n > 0; n--) {
				immutable double f = (2.0*n + 1.0)*inverse[n], g = (n + 1.0)*inverse[n], c = 2.0*n - 1.0;
				foreach(e; 0..lanes) {
					immutable double q0 = f*u[e]*q1[e] - g*q2[e];
					q2[e] = q1[e]; q1[e] = q0; s[e] += c*q0;
				}
				if(n - 1 <= N) far[n - 1] = q1;
			}
			foreach(e; 0..lanes) s[e] = 1.0/((u[e] - 1.0)*s[e]);
			foreach(n; 1..N + 1) foreach(e; 0..lanes) q[n][e] = near[e] > 0 && some_near > 0 ? q[n][e] : far[n][e]*s[e];
		}
	}

	/// The loads at the zero of the denominator are kept above this sine of the
	/// skew; they go to infinity as the wake turns straight down.
	private enum double least_pole_sin = 1.0e-4;

	/// The integral along the whole streamline of a point (x, y, z), below the
	/// disk.
	private @nogc void whole(int first, int last)(double x, double y, double z, ref const Line line, ref double[3] v) const {
		import std.math : sqrt;
		immutable double crossing = x + z*line.tan_chi;
		if(crossing*crossing + y*y > 1.0) {
			// Straight down, no such streamline meets a load.
			if(line.sin_chi > least_pole_sin) beside!(first, last)(x, y, z, line, v);
		} else {
			by_angles!(first, last)(crossing, y, line, v);
		}
	}

	/// Where the streamline passes the disk by: the real part of Q_n(w) times
	/// the loads and (cot(chi), i/sin(chi), 1), at w = y/sin(chi) - i (z + x cot(chi)).
	/// At 90 deg of skew it is the potential flow across the wake far downstream.
	private @nogc void beside(int first, int last)(double x, double y, double z, ref const Line line, ref double[3] v) const {
		import std.math : fmax, abs;
		immutable double cot_chi = line.cos_chi/line.sin_chi;
		immutable double down = z + x*cot_chi;
		// upward and downward take w below the real axis.
		immutable double wi = -fmax(abs(down), smoothing), mirrored = down < 0 ? -1.0 : 1.0;
		double[lanes] wr = y/line.sin_chi;
		double[lanes] w2 = wr[0]*wr[0] + wi*wi;
		double[lanes][highest_n + 1] qr = void, qi = void;
		if(w2[0] < recurrence_limit) upward(wr, wi, w2, qr, qi);
		else downward(wr, wi, w2[0], qr, qi);
		double sum_re = 0, sum_im = 0;
		foreach(n; 1..N + 1) {
			immutable double q_im = mirrored*qi[n][0];
			sum_re += qr[n][0]*line.pole_re[n] - q_im*line.pole_im[n];
			sum_im += qr[n][0]*line.pole_im[n] + q_im*line.pole_re[n];
		}
		static if(first == 0) v[0] += cot_chi*sum_re;
		static if(first <= 1 && last > 1) v[1] -= sum_im/line.sin_chi;
		static if(last > 2) v[2] += sum_re;
	}

	private @nogc void by_angles(int first, int last)(double x, double y, ref const Line line, ref double[3] v) const {
		double[lanes][highest_n + 1] q = void;
		for(int j0 = 0; j0 < half; j0 += lanes) {
			double[lanes] w = void;
			foreach(e; 0..lanes) w[e] = x*cos_a[j0 + e] + y*sin_a[j0 + e];
			on_line(w, q);
			static foreach(k; first..last) {{
				double[lanes] part = 0;
				foreach(n; 1..N + 1) {
					auto along = &line.rows[k*(N + 1) + n][j0];
					foreach(e; 0..lanes) part[e] += q[n][e]*along[e];
				}
				foreach(e; 0..lanes) v[k] += part[e];
			}}
		}
		// The logarithms' smoothing is that of the mean of Q_n on either side.
		correct_sum!(first, last)(x, y, smoothing, line, false, 1.0, v);
		correct_sum!(first, last)(x, y, -smoothing, line, false, 1.0, v);
	}

	/// Take from a sum over the angles its error, which is that at the
	/// logarithms of Q_n(w), at w = 1 and -1. Outside the disk near its plane
	/// they are close to the real angles. Over the disk nothing is left of it.
	///
	/// The coefficient of log(w - 1) in Q_n(w) is -P_n(w)/2, and Q_n jumps by as
	/// much times 2 pi i across a cut from where w = 1 to exp(i a) = 0 (or to
	/// infinity, from the one of the two that is outside the unit circle; w = -1
	/// gives the conjugate). A sum over the N = `angles` angles, with weights
	/// that have the first N/2 harmonics K_k = (-i tan(chi/2))^k of
	/// 1/(cos(chi) + i sin(chi) cos(a)), is off by the integral along the cut,
	/// over the logarithm of Z = exp(i a), of the jump times
	///
	///     K(Z) Z^N/(1 + Z^N) + the sum of (K_1 Z)^k over k > N/2,
	///
	/// K(Z) with those harmonics alone: the ones that the angles take for others
	/// and the ones left out, half of each at k = N/2. It falls as Z^(N/2) along
	/// the cut, so a few points of Gauss and Laguerre's rule do, once what is
	/// singular near Z^N = -1 and K_1 Z = 1 is integrated with the rest held at
	/// the start of the cut.
	private @nogc void correct_sum(int first, int last)(double x, double y, double h, ref const Line line, bool opposite, double part, ref double[3] v) const {
		import std.math : sqrt, log, atan2, abs;
		static assert(half % 4 == 0 && (half & (half - 1)) == 0);
		immutable double r2 = x*x + y*y;
		// Nothing is left of it here.
		if(r2 < 0.8) return;
		// exp(i theta) = u + i sqrt(1 - u^2), cos(theta) = u = (1 + i h)/r, of
		// the one inside the unit circle, times exp(i beta) and exp(-i beta)
		immutable double r = sqrt(r2), ur = 1.0/r, ui = h/r;
		immutable double dr = 1.0 - ur*ur + ui*ui, di = -2.0*ur*ui, d = sqrt(dr*dr + di*di);
		immutable double root_r = sqrt(0.5*(d + dr > 0 ? d + dr : 0.0)), root_i = (di < 0 ? -1.0 : 1.0)*sqrt(0.5*(d - dr > 0 ? d - dr : 0.0));
		double er = ur - root_i, ei = ui + root_r;
		if(er*er + ei*ei > 1.0) { er = ur + root_i; ei = ui - root_r; }
		immutable double size2 = er*er + ei*ei;
		if(size2 < negligible) return;

		// Sixteen points on each of the two cuts, the first at its start
		double[cut_lanes] zr = void, zi = void, side = void;
		foreach(e; 0..cut_lanes) {
			side[e] = e < cut_lanes/2 ? 1.0 : -1.0;
			immutable double cb = x/r, sb = side[e]*y/r, shrink = cut_shrink[e % (cut_lanes/2)];
			zr[e] = shrink*(er*cb - ei*sb);
			zi[e] = shrink*(er*sb + ei*cb);
		}
		immutable double t = line.sin_chi/(1.0 + line.cos_chi);
		double t_half = t;
		for(int k = 1; k < half; k *= 2) t_half *= t_half;

		double[cut_lanes] cr = void, ci = void, sr = void, si = void, wr = void, wi = void;
		// The kernel: K(Z), Z^N/(1 + Z^N), and the harmonics left out
		double[cut_lanes] kr = void, ki = void, ar = void, ai = void, or = void, oi = void;
		double[cut_lanes] nr = void, ni = void;
		foreach(e; 0..cut_lanes) {
			immutable double over = 1.0/(zr[e]*zr[e] + zi[e]*zi[e]);
			immutable double ir = zr[e]*over, ii = -zi[e]*over; // 1/Z
			cr[e] = 0.5*(zr[e] + ir);
			ci[e] = 0.5*(zi[e] + ii);
			sr[e] = 0.5*side[e]*(zi[e] - ii);
			si[e] = -0.5*side[e]*(zr[e] - ir);
			wr[e] = x*cr[e] + y*sr[e];
			wi[e] = x*ci[e] + y*si[e] - h;

			double hr = zr[e], hi = zi[e]; // Z^(N/2)
			for(int k = 1; k < half; k *= 2) {
				immutable double next = hr*hr - hi*hi;
				hi = 2.0*hr*hi;
				hr = next;
			}
			immutable double h_over = 1.0/(hr*hr + hi*hi);
			// p = K_1 Z and q = K_1/Z, and their powers of N/2
			immutable double pr = t*zi[e], pi = -t*zr[e], qr = t*ii, qi = -t*ir;
			immutable double phr = t_half*hr, phi = t_half*hi, qhr = t_half*hr*h_over, qhi = -t_half*hi*h_over;
			// (p - p^(N/2))/(1 - p), and of q; |p| < 1
			immutable double p1 = 1.0/((1.0 - pr)*(1.0 - pr) + pi*pi);
			immutable double pgr = ((pr - phr)*(1.0 - pr) - (pi - phi)*pi)*p1, pgi = ((pi - phi)*(1.0 - pr) + (pr - phr)*pi)*p1;
			immutable double q1 = (1.0 - qr)*(1.0 - qr) + qi*qi;
			immutable bool one = q1 < 1.0e-18;
			immutable double q_over = 1.0/(one ? 1.0 : q1);
			immutable double qgr = one ? half - 1.0 : ((qr - qhr)*(1.0 - qr) - (qi - qhi)*qi)*q_over;
			immutable double qgi = one ? 0.0 : ((qi - qhi)*(1.0 - qr) + (qr - qhr)*qi)*q_over;
			kr[e] = 1.0 + pgr + qgr + 0.5*(phr + qhr);
			ki[e] = pgi + qgi + 0.5*(phi + qhi);

			nr[e] = hr*hr - hi*hi;
			ni[e] = 2.0*hr*hi;
			immutable double n1 = 1.0/((1.0 + nr[e])*(1.0 + nr[e]) + ni[e]*ni[e]);
			ar[e] = (nr[e]*(1.0 + nr[e]) + ni[e]*ni[e])*n1;
			ai[e] = ni[e]*n1;

			immutable double fr = (pr*(1.0 - pr) - pi*pi)*p1 + 0.5, fi = pi*p1;
			or[e] = phr*fr - phi*fi;
			oi[e] = phr*fi + phi*fr;
		}

		// The loads times -P_n(w)/2
		double[cut_lanes] gr = 0, gi = 0;
		double[cut_lanes][highest_n + 1] cmr = void, cmi = void, smr = void, smi = void;
		cmr[0][] = 1.0; cmi[0][] = 0.0; smr[0][] = 0.0; smi[0][] = 0.0;
		foreach(m; 0..N) foreach(e; 0..cut_lanes) {
			cmr[m + 1][e] = cmr[m][e]*cr[e] - cmi[m][e]*ci[e] - smr[m][e]*sr[e] + smi[m][e]*si[e];
			cmi[m + 1][e] = cmr[m][e]*ci[e] + cmi[m][e]*cr[e] - smr[m][e]*si[e] - smi[m][e]*sr[e];
			smr[m + 1][e] = smr[m][e]*cr[e] - smi[m][e]*ci[e] + cmr[m][e]*sr[e] - cmi[m][e]*si[e];
			smi[m + 1][e] = smr[m][e]*ci[e] + smi[m][e]*cr[e] + cmr[m][e]*si[e] + cmi[m][e]*sr[e];
		}
		double[cut_lanes] pr0 = 1.0, pi0 = 0.0, pr1 = wr, pi1 = wi; // P_(n-1), P_n
		foreach(n; 1..N + 1) {
			double[cut_lanes] lr = 0, li = 0;
			for(int m = (n + 1) % 2; m < n; m += 2) {
				immutable double sign = opposite && m % 2 == 1 ? 0.5 : -0.5;
				immutable double tc = sign*line.load_c[n*(N + 1) + m], ts = sign*line.load_s[n*(N + 1) + m];
				if(tc == 0.0 && ts == 0.0) continue;
				foreach(e; 0..cut_lanes) {
					lr[e] += tc*cmr[m][e] + ts*smr[m][e];
					li[e] += tc*cmi[m][e] + ts*smi[m][e];
				}
			}
			immutable double f = n < N ? (2.0*n + 1.0)*inverse[n + 1] : 0.0, g = n < N ? n*inverse[n + 1] : 0.0;
			foreach(e; 0..cut_lanes) {
				gr[e] += pr1[e]*lr[e] - pi1[e]*li[e];
				gi[e] += pr1[e]*li[e] + pi1[e]*lr[e];
				immutable double next_r = f*(wr[e]*pr1[e] - wi[e]*pi1[e]) - g*pr0[e], next_i = f*(wr[e]*pi1[e] + wi[e]*pr1[e]) - g*pi0[e];
				pr0[e] = pr1[e]; pi0[e] = pi1[e];
				pr1[e] = next_r; pi1[e] = next_i;
			}
		}

		// At the start of each cut, the integrals of Z^N/(1 + Z^N) and of the
		// harmonics left out
		double[2] log_r = void, log_i = void, out_r = 0, out_i = 0;
		foreach(c; 0..2) {
			immutable int e = c*cut_lanes/2;
			log_r[c] = 0.5*log((1.0 + nr[e])*(1.0 + nr[e]) + ni[e]*ni[e])/angles;
			log_i[c] = atan2(ni[e], 1.0 + nr[e])/angles;
			if(t_half*t_half*size2^^half > 1.0e-14) {
				immutable double pr = t*zi[e], pi = -t*zr[e];
				double powr = 1.0, powi = 0.0;
				foreach(k; 1..half + 1) {
					immutable double next = powr*pr - powi*pi;
					powi = powr*pi + powi*pr;
					powr = next;
					immutable double over = k == half ? 0.5/half : 1.0/k;
					out_r[c] -= powr*over;
					out_i[c] -= powi*over;
				}
				out_r[c] -= 0.5*log((1.0 - pr)*(1.0 - pr) + pi*pi);
				out_i[c] -= atan2(-pi, 1.0 - pr);
			}
		}

		static foreach(k; first..last) {{
			// -i cos(a), -i sin(a) or 1 times the loads
			double[cut_lanes] br = void, bi = void;
			foreach(e; 0..cut_lanes) {
				static if(k == 0) {
					br[e] = gr[e]*ci[e] + gi[e]*cr[e];
					bi[e] = gi[e]*ci[e] - gr[e]*cr[e];
				} else static if(k == 1) {
					br[e] = gr[e]*si[e] + gi[e]*sr[e];
					bi[e] = gi[e]*si[e] - gr[e]*sr[e];
				} else {
					br[e] = gr[e];
					bi[e] = gi[e];
				}
			}
			double sum = 0;
			foreach(c; 0..2) {
				immutable int s = c*cut_lanes/2;
				immutable double b0r = br[s], b0i = bi[s];
				immutable double start_r = b0r*kr[s] - b0i*ki[s], start_i = b0r*ki[s] + b0i*kr[s];
				sum += start_r*log_r[c] - start_i*log_i[c] + b0r*out_r[c] - b0i*out_i[c];
				foreach(j; 1..cut_lanes/2) {
					immutable int e = s + j;
					immutable double kbr = br[e]*kr[e] - bi[e]*ki[e] - start_r, kbi = br[e]*ki[e] + bi[e]*kr[e] - start_i;
					sum += cut_weight[j]*(kbr*ar[e] - kbi*ai[e] + (br[e] - b0r)*or[e] - (bi[e] - b0i)*oi[e]);
				}
			}
			v[k] -= 2.0*part*sum;
		}}
	}

	/// The points of the rule with fifteen points for the integral of exp(-s) f(s),
	/// after the start of the cut, as Z over that at the start, exp(-s/(N/2)), and
	/// their weights, times exp(s)/(N/2).
	///
	/// Along a cut P_n(w) grows as the power n of the distance times r, and the
	/// rule is exact for powers up to 29. With three points the field of the
	/// terms of n = 7 and 9 was far too large a few radii from an edgewise disk.
	private enum int cut_lanes = 32;
	private static immutable double[cut_lanes/2] cut_points = [0, 0.093307812017281541, 0.49269174030188406, 1.2155954120709493, 2.2699495262037437, 3.667622721751437, 5.4253366274135537, 7.5659162266130675, 10.120228568019114, 13.130282482175724, 16.654407708329959, 20.776478899448769, 25.62389422672878, 31.40751916975394, 38.530683306486011, 48.026085572685794];
	private static immutable double[cut_lanes/2] cut_shrink = () {
		import std.math : exp;
		double[cut_lanes/2] f;
		foreach(j; 0..cut_lanes/2) f[j] = exp(-cut_points[j]/half);
		return f;
	}();
	private static immutable double[cut_lanes/2] cut_weight = () { // ditto
		import std.math : exp;
		immutable double[cut_lanes/2] w = [0, 0.21823488594008333, 0.34221017792288433, 0.26302757794168119, 0.12642581810593195, 0.040206864921001007, 0.0085638778036118864, 0.0012124361472142645, 0.00011167439234425276, 6.4599267620229182e-06, 2.226316907096285e-07, 4.227430384979369e-09, 3.9218972670411439e-11, 1.4565152640731088e-13, 1.4830270511132705e-16, 1.6005949062111299e-20];
		double[cut_lanes/2] f;
		foreach(j; 0..cut_lanes/2) f[j] = w[j]*exp(cut_points[j])/half;
		return f;
	}();
	/// |Z|^2 at which Z^(N/2) is 1e-7
	private static immutable double negligible = () {
		import std.math : exp;
		return exp(-2.0*16.0/half);
	}();

	private enum int lanes = 8;
	/// The largest n of the model's modes (see odd_states).
	private enum int highest_n = 13;

	/// |w|^2 up to which Q_n(w) is taken upward from Q_0: further out that
	/// loses digits, and downward converges.
	private enum double recurrence_limit = 3.0;
	private static immutable double[40] inverse = () {
		double[40] v = 0;
		foreach(n; 1..40) v[n] = 1.0/n;
		return v;
	}();
}

alias LinearField = LinearFieldT!64;

/// tau_c cos(m a) + tau_s sin(m a)
private @nogc double harmonic(long m, double cos_a, double sin_a, double tau_c, double tau_s) {
	double c = 1.0, s = 0.0;
	foreach(k; 0..m) {
		immutable double c_next = c*cos_a - s*sin_a;
		s = s*cos_a + c*sin_a;
		c = c_next;
	}
	return tau_c*c + tau_s*s;
}

/// The mean of Q_n(w) cos(m a) over a, in the model's normalised mode (m, n),
/// m + n odd: from the addition theorem of the Legendre functions.
package @nogc double mode_constant(long m, long n) {
	import std.math : sqrt;
	double c = 1.0;
	for(long k = n + m - 1; k > 1; k -= 2) c *= k;
	for(long k = n - m; k > 1; k -= 2) c /= k;
	double f = 2.0*n + 1.0;
	foreach(k; n - m + 1..n + m + 1) f *= k;
	return (((n - m - 1)/2) % 2 == 0 ? -1.0 : 1.0)*c/sqrt(f);
}

/// The logarithms of positive numbers, to 1e-11: the library's do not vectorise.
private @nogc void fast_log(size_t L)(ref double[L] x) {
	foreach(e; 0..L) {
		immutable long bits = *cast(long*)&x[e];
		// x = 2^k m with m from sqrt(1/2) to sqrt(2)
		immutable long k = (bits - 0x3FE6A09E667F3BCD) >> 52;
		immutable long m_bits = bits - (k << 52);
		immutable double m = *cast(double*)&m_bits;
		immutable double f = (m - 1.0)/(m + 1.0), f2 = f*f;
		immutable double p = 1.0 + f2*(1.0/3 + f2*(1.0/5 + f2*(1.0/7 + f2*(1.0/9 + f2*(1.0/11 + f2*(1.0/13))))));
		x[e] = k*0.693147180559945309 + 2.0*f*p;
	}
}

/// The angle from 0 to pi of the points (x, y), y > 0, into y.
private @nogc void fast_angle(size_t L)(ref double[L] y, ref const double[L] x) {
	foreach(e; 0..L) {
		// The arctangent of the smaller over the larger, a turn of pi/8 less
		immutable double ax = x[e] < 0 ? -x[e] : x[e];
		immutable double lo = ax < y[e] ? ax : y[e], hi = ax < y[e] ? y[e] : ax;
		enum double t = 0.414213562373095049; // tan(pi/8)
		immutable double r = (lo - t*hi)/(hi + t*lo), r2 = r*r; // |r| <= tan(pi/8)
		// Rational approximation, Moshier's Cephes atan
		immutable double p = (((-8.750608600031904122785e-1*r2 - 1.615753718733365076637e1)*r2 - 7.500855792314704667340e1)*r2 - 1.228866684490136173410e2)*r2 - 6.485021904942025371773e1;
		immutable double q = ((((r2 + 2.485846490142306297962e1)*r2 + 1.650270098316988542046e2)*r2 + 4.328810604912902668951e2)*r2 + 4.853903996359136964868e2)*r2 + 1.945506571482613964425e2;
		immutable double a = PI/8.0 + r + r*r2*p/q;
		immutable double b = ax < y[e] ? PI/2.0 - a : a;
		y[e] = x[e] < 0 ? PI - b : b;
	}
}

unittest {
	// Against the pressure gradient integrated along the streamlines by brute
	// force, for a load with three harmonics: tau_c of (0, 1) = 1, tau_s of
	// (1, 2) = 1/2 and tau_c of (2, 3) = 1/2.
	import std.math : abs, cos, sin;
	// [x, y, z, v_x, v_y, v_z]
	immutable double[6][6][3] reference = [
		[
			[0.5, 0.3, -0.2, -0.41418, -0.22691, 1.25788],
			[-0.4, 0.6, -0.05, 0.40704, -0.91621, 1.35119],
			[0.7, -0.4, 0.05, -0.55167, 0.86945, 1.19684],
			[-0.3, 0.5, 0.2, 0.23186, -0.50564, 2.29290],
			[-1.4, -0.6, 0.1, 0.24778, 0.15184, -0.02676],
			[0.2, 1.2, 0.3, -0.06668, -0.43671, -0.18624]
		],
		[
			[0.5, 0.3, -0.2, -0.95507, -0.31751, 0.86154],
			[-0.4, 0.6, -0.05, -0.46141, -1.50850, 1.90319],
			[0.7, -0.4, 0.05, -1.00932, 0.44172, 0.22011],
			[-0.3, 0.5, 0.2, -0.92505, -0.66672, 2.87872],
			[-1.4, -0.6, 0.1, 0.11752, 1.23531, 0.15003],
			[0.2, 1.2, 0.3, -0.10132, 0.08129, -0.54797]
		],
		[
			[0.5, 0.3, -0.2, -1.20614, -0.43604, 0.64638],
			[-0.4, 0.6, -0.05, -1.16102, -2.72146, 2.23266],
			[0.7, -0.4, 0.05, 0.87689, -0.72720, -0.43839],
			[-0.3, 0.5, 0.2, 1.34162, 2.02561, 1.99235],
			[-1.4, -0.6, 0.1, -0.67221, 1.25033, -1.41735],
			[0.2, 1.2, 0.3, 0.14933, 0.32533, -0.42998]
		]
	];
	auto field = LinearField(5);
	foreach(k, chi; [0.0, 60.0, 85.0]) {
		field.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
		field.add(0, 1, 1.0, 0.0);
		field.add(1, 2, 0.0, 0.5);
		field.add(2, 3, 0.5, 0.0);
		foreach(point; reference[k]) {
			double[3] v;
			field.velocity!(0, 3)(point[0], point[1], point[2], v);
			// The largest are where a streamline just clears the disk's edge.
			foreach(c; 0..3) assert(abs(v[c] - point[3 + c]) < (chi > 80.0 ? 0.07 : 0.012));
		}
	}
}

unittest {
	// The velocity is continuous through the disk, the actuator disk's, and
	// through the plane of the disk outside it. Far down the wake it is twice
	// that at the disk in axial flow.
	import std.math : abs, cos, sin;
	auto field = LinearField(3);
	foreach(chi; [0.0, 0.7, 1.4]) {
		field.reset(sin(chi), cos(chi));
		field.add(0, 1, 1.0, 0.0);
		field.add(1, 2, 0.3, -0.2);
		foreach(point; [[0.3, 0.2], [-0.5, 0.6], [0.0, 0.0], [0.4, 1.2]]) {
			double[3] above, below;
			field.velocity!(0, 3)(point[0], point[1], -1.0e-6, above);
			field.velocity!(0, 3)(point[0], point[1], 1.0e-6, below);
			foreach(c; 0..3) assert(abs(above[c] - below[c]) < 0.01);
		}
	}
	field.reset(0.0, 1.0);
	field.add(0, 1, 1.0, 0.0);
	double[3] disk, wake;
	field.velocity!(0, 3)(0.4, 0.0, 0.0, disk);
	field.velocity!(0, 3)(0.4, 0.0, 40.0, wake);
	assert(abs(wake[2] - 2.0*disk[2]) < 0.01*wake[2]);
}

unittest {
	// The closed form of the integral along the whole streamline, and what
	// it adds for the streamlines that cross the disk, against the sum over
	// so many angles that it needs neither.
	import std.algorithm : max;
	import std.math : abs, cos, sin;
	auto fine = LinearFieldT!8192(5);
	auto field = LinearField(5);
	size_t crossing = 0, beside = 0;
	foreach(chi; [5.0, 45.0, 80.0, 89.0, 89.9]) {
		void load(F)(ref F f) {
			f.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
			f.add(0, 1, 1.0, 0.0);
			f.add(1, 4, 0.5, 0.4);
			f.add(2, 3, -0.3, 0.6);
			f.add(4, 5, 0.3, 0.2);
		}
		load(fine);
		load(field);
		foreach(z; [0.001, 0.02, 0.3]) foreach(x; [-1.7, -0.3, 0.4]) foreach(y; [-1.3, -0.4, 0.7]) {
			double[3] sum = 0, v = 0;
			immutable double X = x + z*fine.line.tan_chi;
			fine.by_angles!(0, 3)(X, y, fine.line, sum);
			field.whole!(0, 3)(x, y, z, field.line, v);
			(X*X + y*y < 1.0 ? crossing : beside)++;
			// Of velocities of the order of 1; the sum's logarithms are smoothed.
			foreach(c; 0..3) assert(abs(v[c] - sum[c]) < 0.05);
		}
	}
	assert(crossing > 20 && beside > 20);
}

unittest {
	// Against sums over 4096 angles, for each term of order (4, 2) alone: over
	// the disk, as far above and below it as the wake's first revolution, and
	// downstream near its plane, also where the tip vortices trail.
	import std.algorithm : max;
	import std.math : cos, sin, sqrt;
	static immutable long[2][9] terms = [[0, 1], [0, 3], [0, 5], [1, 2], [1, 4], [2, 3], [2, 5], [3, 4], [4, 5]];
	auto exact = LinearFieldT!4096(5);
	auto field = LinearField(5);
	static immutable double[][3][2] places = [
		[[-0.8, -0.4, 0.1, 0.6], [-0.6, 0.25, 0.7], [-0.1, 0.05, 0.15]],
		[[-2.4, -1.5, -1.1, -0.3], [-1.02, -0.95, 0.4, 0.98], [-0.1, -0.01, 0.005, 0.03]]
	];
	foreach(chi; [30.0, 60.0, 80.0, 88.0, 89.5, 90.0]) foreach(place, points; places) {
		double worst_axial = 0, worst_in_plane = 0;
		foreach(term; terms) {
			void load(F)(ref F f) {
				f.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
				f.add(term[0], term[1], 1.0, 0.4);
			}
			load(exact);
			load(field);
			double[2] error = 0, size = 0;
			foreach(x; points[0]) foreach(y; points[1]) foreach(z; points[2]) {
				double[3] e, v;
				exact.velocity!(0, 3)(x, y, z, e);
				field.velocity!(0, 3)(x, y, z, v);
				error[0] += (v[2] - e[2])^^2;
				size[0] += e[2]^^2;
				error[1] += (v[0] - e[0])^^2 + (v[1] - e[1])^^2;
				size[1] += e[0]^^2 + e[1]^^2;
			}
			worst_axial = max(worst_axial, sqrt(error[0]/size[0]));
			worst_in_plane = max(worst_in_plane, sqrt(error[1]/size[1]));
		}
		debug(accuracy) { import std.stdio; writefln("LFACC chi %2.0f %s axial %.4f in-plane %.4f", chi, place == 0 ? "disk" : "edge", worst_axial, worst_in_plane); }
		assert(worst_axial < (place == 0 ? 0.001 : 0.025));
		assert(worst_in_plane < (place == 0 ? 0.001 : 0.025));
	}
}

unittest {
	// Against the downwash on the disk in closed form, for an elliptic loading
	// and for one that is zero at the centre too: K. W. Mangler and H. B. Squire,
	// "The Induced Velocity Field of a Rotor," ARC R&M-2642, 1953, Eqs. (9)-(15).
	// Their mean downwash is 1/4; that of the first term here is 2/sqrt(3) times
	// its load.
	import std.math : abs, cos, sin, sqrt, tan;
	auto field = LinearField(3);
	foreach(chi_deg; [0.0, 30.0, 60.0, 80.0, 89.0, 90.0]) foreach(loading; 0..2) {
		immutable double chi = chi_deg*PI/180.0, t = tan(0.5*chi);
		field.reset(sin(chi), cos(chi));
		field.add(0, 1, sqrt(3.0)/8.0, 0.0);
		if(loading == 1) field.add(0, 3, -3.0/(8.0*sqrt(7.0)), 0.0);
		double error = 0, size = 0;
		foreach(r; [0.2, 0.5, 0.8, 0.95]) foreach(psi; [0.0, 0.7, 1.6, 2.5, 3.1]) {
			immutable double mu = sqrt(1.0 - r*r);
			double exact = void;
			if(loading == 0) {
				exact = 0.375*mu - 3.0*PI/16.0*r*t*cos(psi);
			} else {
				exact = 15.0/16.0*mu*(1.0 - mu*mu) - 15.0*PI/256.0*(5.0 - 9.0*mu*mu)*r*t*cos(psi)
					+ 45.0*PI/256.0*(r*t)^^3*cos(3.0*psi);
			}
			// ((1 - mu)/(1 + mu))^(n/2) tan(chi/2)^n
			immutable double q = (1.0 - mu)/(1.0 + mu)*t*t;
			double power = q;
			for(int n = 2; n < 200; n += 2) {
				immutable double sign = n % 4 == 2 ? 1.0 : -1.0, n2 = n*n;
				exact += sign*power*cos(n*psi)*(loading == 0
					? 0.75*(n + mu)/(n2 - 1.0)
					: 15.0/8.0*((n + mu)/(n2 - 1.0)*(9.0*mu*mu + n2 - 6.0)/(n2 - 9.0) + 3.0*mu/(n2 - 9.0)));
				power *= q;
			}
			double[3] v;
			field.velocity!(0, 3)(r*cos(psi), r*sin(psi), 0.0, v);
			error += (v[2] - exact)^^2;
			size += exact^^2;
		}
		debug(accuracy) { import std.stdio; writefln("LFACC Mangler %d chi %2.0f %.4f", loading, chi_deg, sqrt(error/size)); }
		// It is 0.2% and 0.6%, in proportion to the smoothing: 0.02% and 0.06%
		// with a tenth of it.
		assert(sqrt(error/size) < 0.008);
	}
}

unittest {
	// The velocity is continuous through the centre of the disk at any skew,
	// though the integrand below it peaks ever more sharply towards 90 deg.
	import std.math : abs, cos, sin;
	auto field = LinearField(1);
	double[3] below, above;
	foreach(chi; [0.0, 80.0, 89.0, 89.5, 89.9, 90.0]) {
		field.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
		field.add(0, 1, 1.0, 0.0);
		field.velocity!(0, 3)(0.0, 0.0, 1.0e-9, below);
		field.velocity!(0, 3)(0.0, 0.0, -1.0e-9, above);
		// The smoothing at the disk is worth 0.3%.
		assert(abs(below[2] - above[2]) < 5.0e-3*above[2]);
	}
}

unittest {
	// Air keeps the skew it left the disk with: a load kept at one skew gives
	// the same field after the skew has changed, as far as the wake below.
	import std.math : abs, cos, sin;
	auto field = LinearField(3), old = LinearField(3);
	void load(F)(ref F f, double chi) {
		f.reset(sin(chi), cos(chi));
		f.add(0, 1, 1.0, 0.0);
		f.add(1, 2, 0.3, -0.2);
	}
	load(old, 1.0);
	load(field, 1.0);
	foreach(k; 0..400) field.keep(PI/180.0, 0.1, 3.0);
	load(field, 1.02);
	field.keep(PI/180.0, 0.1, 3.0);
	double[3] now = 0, then = 0;
	// The part along the whole streamline alone, twenty steps down the wake
	const kept = &field.loading_past(20.0*0.1*PI/180.0);
	field.whole!(0, 3)(0.2, 0.3, 0.1, *kept, now);
	old.whole!(0, 3)(0.2, 0.3, 0.1, old.line, then);
	foreach(c; 0..3) assert(abs(now[c] - then[c]) < 1.0e-12);
}

unittest {
	// The terms of n = 7 and 9 alone a few radii from an edgewise disk, and all
	// round a wake that is all but straight down, against 8192 angles.
	import std.algorithm : max;
	import std.math : cos, sin, sqrt;
	auto exact = LinearFieldT!8192(9);
	auto field = LinearField(9);
	static immutable double[3][] beside = [[-1.5, 0.3, 0.1], [-3.0, 1.2, -0.2], [-2.5, -0.6, 0.02], [2.0, 1.5, 0.4], [-6.0, 0.5, 0.6]];
	static immutable double[3][] around = [[1.05, 0.1, 0.3], [-0.8, 0.8, 1.0], [0.2, -1.2, 0.1], [-1.3, 0.0, 2.0]];
	foreach(chi; [0.5, 2.0, 86.0, 89.0]) foreach(term; [[0, 1], [0, 7], [3, 4], [6, 7], [1, 8], [8, 9]]) {
		void load(F)(ref F f) {
			f.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
			f.add(term[0], term[1], 1.0, 0.4);
		}
		load(exact);
		load(field);
		double error = 0;
		foreach(x; chi > 45.0 ? beside : around) {
			double[3] e, v;
			exact.velocity!(0, 3)(x[0], x[1], x[2], e);
			field.velocity!(0, 3)(x[0], x[1], x[2], v);
			foreach(c; 0..3) error = max(error, (v[c] - e[c])^^2);
		}
		debug(accuracy) { import std.stdio; writefln("LFACC n %s chi %4.1f %.5f", term, chi, sqrt(error)); }
		assert(sqrt(error) < 0.002);
	}
}
