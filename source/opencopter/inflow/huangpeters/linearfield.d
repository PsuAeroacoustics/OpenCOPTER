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
module opencopter.inflow.huangpeters.linearfield;

import std.math : PI;


/// x is positive upstream, z positive below the disk, as in the inflow model;
/// lengths are in radii.
///
/// angle_count is the number of angles of the two integrals, a power of 2.
/// The angles b of the one along the whole streamline are tan(b) = tan(a)/f of
/// equally spaced ones a, f = cos(chi)^^gathering: the greater it is, the
/// closer they gather about 90 deg at high skew.
struct LinearFieldT(int angle_count, double gathering) {
	/// Angles of the two integrals. Both integrands repeat, conjugated, over
	/// the second half circle, so half of each is evaluated.
	enum int angles = angle_count;
	enum int half = angles/2; /// ditto

	/// The field is singular at the disk's edge and along the wake from it.
	/// The height above the disk is at least this, in radii, and the
	/// logarithms of the streamline integral are smoothed by as much.
	enum double smoothing = 0.001;

	/// The largest wake skew the field is evaluated for, as its cosine.
	enum double least_cos = 1.0e-3;

	private double sin_chi, cos_chi, tan_chi, skew_f;
	private int N; // the highest n
	private double[half] cos_a, sin_a, cos_b, sin_b;
	// [n][angle] of Q_n in the integral above the disk, for each component, the
	// real and the imaginary part; and the same for the opposite point.
	private double[half][] up_re, up_im;
	// ... and of it in the integral along the whole streamline, with a last row
	// for the loads summed over n: harmonics of cos(m a), then of sin(m a).
	private double[half][] line;
	// line of each past step, for the loads that the wake carries past a point
	private double[half][][] past;
	private long count = 0;
	private double step_angle = 1.0, speed = 1.0;

	/// Keep the loading just added, h radians of rotation after the last one;
	/// the wake is carried at `carried` tip speeds.
	void keep(double h, double carried, double revolutions) {
		import std.math : lround;
		if(past.length == 0) {
			past = new double[half][][](cast(size_t)(lround(revolutions*2.0*PI/h) + 1), line.length);
		}
		foreach(i, ref row; past[cast(size_t)(count % $)]) row[] = line[i][];
		count++;
		step_angle = h;
		speed = carried;
	}

	/// The loading that the air a distance s down the wake left the disk with:
	/// from beyond the history, that of the last whole revolution of it at the
	/// same azimuth.
	private @nogc const(double[half])[] loading_past(double s) const {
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
		line = new double[half][](3*(N + 1) + 1);
		foreach(ref row; line) row[] = 0;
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
		cos_chi = fmax(cos_skew, least_cos);
		sin_chi = sqrt(1.0 - cos_chi*cos_chi);
		tan_chi = sin_chi/cos_chi;
		foreach(ref row; up_re) row[] = 0;
		foreach(ref row; up_im) row[] = 0;
		foreach(ref row; line) row[] = 0;

		// The streamline integral of Q_n'(w) above the disk is Q_n(w) over
		// cos(chi) + i sin(chi) cos(a), which peaks at a = 90 deg as the skew
		// nears it. These are its quadrature weights, exact for as many
		// harmonics of the rest of the integrand as there are angles.
		skew_f = gathering == 0.5 ? sqrt(cos_chi) : cos_chi^^gathering;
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

			// For the whole streamline the peak is resolved by angles spaced
			// more closely about it.
			immutable double f = skew_f;
			immutable double d2 = f*f*cos_a[j]*cos_a[j] + sin_a[j]*sin_a[j];
			cos_b[j] = f*cos_a[j]/sqrt(d2);
			sin_b[j] = sin_a[j]/sqrt(d2);
			immutable double peak = sin_chi*sin_chi*cos_b[j]*cos_b[j] + cos_chi*cos_chi;
			line_weight[j] = 4.0*f/(d2*angles*peak);
		}
	}
	private double[half] weight_re, weight_im, line_weight;

	/// Add the load tau_c cos(m psi) + tau_s sin(m psi) of the mode (m, n),
	/// over the speed that carries it (in tip speeds, as the velocities).
	@nogc void add(long m, long n, double tau_c, double tau_s) {
		if(tau_c == 0.0 && tau_s == 0.0) return;
		immutable double scale = 1.0/mode_constant(m, n);
		immutable double opposite = n % 2 == 0 ? -1.0 : 1.0;
		line[$ - 1][m] += scale*tau_c;
		line[$ - 1][half/2 + m] += scale*tau_s;
		foreach(j; 0..half) {
			immutable double g = scale*harmonic(m, cos_a[j], sin_a[j], tau_c, tau_s);
			// -i cos(a), -i sin(a) and 1 for the x, y and z components
			immutable double[3] re = [cos_a[j]*weight_im[j], sin_a[j]*weight_im[j], weight_re[j]];
			immutable double[3] im = [-cos_a[j]*weight_re[j], -sin_a[j]*weight_re[j], weight_im[j]];
			immutable double g_line = scale*line_weight[j]*harmonic(m, cos_b[j], sin_b[j], tau_c, tau_s);
			immutable double[3] along = [-sin_chi*cos_b[j]*cos_b[j], -sin_chi*cos_b[j]*sin_b[j], cos_chi];
			foreach(k; 0..3) {
				up_re[k*(N + 1) + n][j] += g*re[k];
				up_im[k*(N + 1) + n][j] += g*im[k];
				up_re[(3 + k)*(N + 1) + n][j] += opposite*g*re[k];
				up_im[(3 + k)*(N + 1) + n][j] += opposite*g*im[k];
				line[k*(N + 1) + n][j] += g_line*along[k];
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
			whole!(first, last)(x + z*tan_chi, y, loading_past(since_disk(x, y, z)), v);
			above!(first, last)(-x, -y, fmax(z, smoothing), 3, -1.0, v);
		}
	}

	/// How far down the wake a point below the disk is from where its
	/// streamline crossed the disk or, if it passed under the disk's upstream
	/// edge, from below that edge; past the sides, from abreast of the hub.
	private @nogc double since_disk(double x, double y, double z) const {
		import std.math : sqrt, fmin, fmax;
		immutable double edge = y*y < 1.0 ? sqrt(1.0 - y*y) : 0.0;
		return fmin(z/cos_chi, fmax(edge - x, 0.0)/fmax(sin_chi, 1.0e-12));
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

	private @nogc void whole(int first, int last)(double x, double y, const(double[half])[] line, ref double[3] v) const {
		enum double e2 = smoothing*smoothing;
		double[lanes][highest_n + 1] q = void;
		for(int j0 = 0; j0 < half; j0 += lanes) {
			double[lanes] w = void, ratio = void;
			double[lanes] near = void; // 1 where Q_n is taken upward
			double least = double.infinity, some_near = 0;
			foreach(e; 0..lanes) {
				w[e] = x*cos_b[j0 + e] + y*sin_b[j0 + e];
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
			static foreach(k; first..last) {{
				double[lanes] part = 0;
				foreach(n; 1..N + 1) {
					auto along = &line[k*(N + 1) + n][j0];
					foreach(e; 0..lanes) part[e] += q[n][e]*along[e];
				}
				foreach(e; 0..lanes) v[k] += part[e];
			}}
		}
		correct_logarithms!(first, last)(x, y, line, v);
	}

	/// Take from the integral along the whole streamline the error its angles
	/// make at the logarithms of Q_n(w), where w = 1 or -1: a streamline that
	/// passes the disk by has them on the circle, one that crosses it near
	/// the edge has them close to it.
	///
	/// Equally spaced angles a_j, half a space from 0, sum log(1 - exp(i(a_0 - a_j)))
	/// to log(1 + exp(i N a_0)), Im a_0 > 0, where the integral is zero. The
	/// coefficient of the logarithm in Q_n(w) is -P_n(1)/2 = -1/2 at w = 1, and
	/// w = -1 is the same on the other half of the circle.
	private @nogc void correct_logarithms(int first, int last)(double x, double y, const(double[half])[] line, ref double[3] v) const {
		import std.math : sqrt, log, fmax, fmin;
		immutable double r = sqrt(x*x + y*y);
		// The error falls as exp(-N Im a_0): nothing is left of it here.
		if(r*r < 0.5) return;
		immutable double c0 = x/r, s0 = y/r;
		// cos(b - beta) = u = (1 + i smoothing)/r, and q the sine
		immutable double ur = 1.0/r, ui = smoothing/r;
		immutable double dr = 1.0 - ur*ur + ui*ui, di = -2.0*ur*ui, d = sqrt(dr*dr + di*di);
		immutable double qr = sqrt(fmax(0.5*(d + dr), 0.0)), qi = -sqrt(fmax(0.5*(d - dr), 0.0));
		foreach(side; 0..2) {
			immutable double t = side == 0 ? 1.0 : -1.0;
			immutable double cr = c0*ur - t*s0*qr, ci = c0*ui - t*s0*qi;
			immutable double sr = s0*ur + t*c0*qr, si = s0*ui + t*c0*qi;
			// exp(2 i a), tan(a) = f tan(b)
			immutable double nr = cr - skew_f*si, ni = ci + skew_f*sr, mr = cr + skew_f*si, mi = ci - skew_f*sr;
			immutable double n2 = nr*nr + ni*ni, m2 = mr*mr + mi*mi;
			double pr = nr*mr + ni*mi, pi = ni*mr - nr*mi;
			immutable double over = 1.0/fmax(n2, m2); // inside the unit circle
			pr *= over; pi *= over;
			for(int k = 1; k < half; k *= 2) {
				immutable double next = pr*pr - pi*pi;
				pi = 2.0*pr*pi;
				pr = next;
			}
			immutable double z2 = pr*pr + pi*pi;
			if(z2 < 1.0e-14) continue;
			immutable double part = 0.25*log(fmax(1.0 + 2.0*pr + z2, 1.0e-300));

			// The rest of the integrand, there.
			immutable double size = 1.0/sqrt(cr*cr + sr*sr), cos_b = cr*size, sin_b = sr*size;
			double load = 0, c = 1.0, s = 0.0;
			foreach(m; 0..N + 1) {
				load += line[3*(N + 1)][m]*c + line[3*(N + 1)][half/2 + m]*s;
				immutable double c_next = c*cos_b - s*sin_b;
				s = s*cos_b + c*sin_b;
				c = c_next;
			}
			load *= part*4.0*(cos_b*cos_b + cos_chi*sin_b*sin_b)/(skew_f*angles*(sin_chi*sin_chi*cos_b*cos_b + cos_chi*cos_chi));
			immutable double[3] along = [-sin_chi*cos_b*cos_b, -sin_chi*cos_b*sin_b, cos_chi];
			static foreach(k; first..last) v[k] += load*along[k];
		}
	}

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

/// For the axial component. At high skew its integrand along the whole
/// streamline is nearly all in a peak at 90 deg.
alias LinearField = LinearFieldT!(64, 0.5);

/// For the in-plane components, whose integrand is spread around the circle
/// besides: the angles above leave 5 to 13% at 80 to 86 deg of skew.
alias InPlaneLinearField = LinearFieldT!(128, 0.45);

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
			// Outside the disk, in its plane, the angles do not resolve the
			// logarithms: 2 to 3% of the largest velocity.
			foreach(c; 0..3) assert(abs(above[c] - below[c]) < (point[1] > 1.0 ? 0.1 : 0.01));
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
	// Against sums over 2048 angles, for each term of order (4, 2) alone, over
	// the disk and as far above and below it as the wake's first revolution.
	import std.algorithm : max;
	import std.math : cos, sin, sqrt;
	static immutable long[2][9] terms = [[0, 1], [0, 3], [0, 5], [1, 2], [1, 4], [2, 3], [2, 5], [3, 4], [4, 5]];
	auto exact = LinearFieldT!(2048, 0.5)(5);
	auto axial = LinearField(5);
	auto in_plane = InPlaneLinearField(5);
	foreach(chi; [0.0, 60.0, 80.0, 84.0, 86.0, 88.0]) {
		double worst_axial = 0, worst_in_plane = 0;
		foreach(term; terms) {
			void load(F)(ref F field) {
				field.reset(sin(chi*PI/180.0), cos(chi*PI/180.0));
				field.add(term[0], term[1], 1.0, 0.4);
			}
			load(exact);
			load(axial);
			load(in_plane);
			double[2] error = 0, size = 0;
			foreach(x; [-0.8, -0.4, 0.1, 0.6]) foreach(y; [-0.6, 0.25, 0.7]) foreach(z; [-0.1, 0.05, 0.15]) {
				double[3] e, a, p;
				exact.velocity!(0, 3)(x, y, z, e);
				axial.velocity!(2, 3)(x, y, z, a);
				in_plane.velocity!(0, 2)(x, y, z, p);
				error[0] += (a[2] - e[2])^^2;
				size[0] += e[2]^^2;
				error[1] += (p[0] - e[0])^^2 + (p[1] - e[1])^^2;
				size[1] += e[0]^^2 + e[1]^^2;
			}
			worst_axial = max(worst_axial, sqrt(error[0]/size[0]));
			worst_in_plane = max(worst_in_plane, sqrt(error[1]/size[1]));
		}
		debug(accuracy) { import std.stdio; writefln("LFACC chi %2.0f axial %.4f in-plane %.4f", chi, worst_axial, worst_in_plane); }
		assert(worst_axial < 0.05);
		assert(worst_in_plane < 0.05);
	}
}
