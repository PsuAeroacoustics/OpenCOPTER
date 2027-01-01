/// Two-dimensional roll-up of the vortex sheet a blade trails outboard of its
/// circulation peak.
///
/// The sheet does not leave the blade as one vortex: it winds up over about a
/// revolution, and a blade that meets it earlier meets a spread of vorticity.
/// Each time step the bound circulation outboard of the peak is cut into
/// particles, and their motion under their own velocity is followed in the
/// plane of the blade's span and the shaft, a two-dimensional, time-dependent problem solved
/// once at release. The wake then carries the sheet as a few filaments, groups
/// of equal circulation: roll_up gives where each group's centre goes and how
/// far it spreads with age, relative to the flow that convects the wake. There
/// is nothing to tune: the only inputs are the blade's circulation and the
/// core of the vortices.
module opencopter.sheetrollup;

version(LDC) import ldc.attributes : fastmath; else private enum fastmath;

/// The ages, in time steps, at which the roll-up is solved. The steps grow
/// with age, from half a degree of rotation to 8 deg, and 12 past a
/// revolution, up to two revolutions, by which the sheet has rolled up.
struct RollupGrid {
	double[] age;
	/// By whole age in time steps: the node before it, and the part of the way to the next.
	size_t[] node;
	/// ditto
	double[] part;

	/// steps_per_rev time steps make a revolution; ages past max_age are not needed.
	this(double steps_per_rev, double max_age = double.infinity) {
		import std.algorithm : max, min;
		assert(steps_per_rev > 0);
		immutable double degree = steps_per_rev/360.0;
		immutable double last = min(2.0*steps_per_rev, max_age);
		double a = 0;
		age = [0.0];
		while(a < last) {
			a += min(max(0.08*a, 0.5*degree), (a < steps_per_rev ? 8.0 : 12.0)*degree);
			age ~= a;
		}
		size_t k = 0;
		foreach(i; 0..cast(size_t)a + 1) {
			while(k + 2 < age.length && age[k + 1] <= i) k++;
			node ~= k;
			part ~= age.length > 1 ? (i - age[k])/(age[k + 1] - age[k]) : 0.0;
		}
	}
}

/// The rolled-up sheet of one release, as groups of vorticity: those of the
/// peak's sign, outermost first, and last the reversed tip's.
struct Rollup {
	/// Circulation of each group, in the units roll_up was given.
	double[] gamma;
	/// Radius each group's centre leaves the blade at, over the rotor radius.
	double[] r_release;
	/// By node of the grid and group: outboard and normal offsets of the
	/// centre from the release point, and rms radius, over the rotor radius.
	float[] table;

	/// The offsets and rms radius of a group at an age in time steps, held
	/// past the end of the grid. Zero for a release without circulation.
	double[3] at(ref const RollupGrid grid, size_t group, size_t age) const {
		double[3] v = 0;
		if(table.length == 0 || grid.age.length < 2) return v;
		immutable size_t last = grid.node.length - 1;
		immutable size_t i = age < last ? age : last;
		immutable size_t k = grid.node[i], n = gamma.length;
		immutable double w = grid.part[i] > 1 ? 1 : grid.part[i];
		foreach(c; 0..3) v[c] = (1 - w)*table[(k*n + group)*3 + c] + w*table[((k + 1)*n + group)*3 + c];
		return v;
	}
}

/// What one blade's outboard sheet did at each release, newest first, and the
/// ages the next roll-up is solved at.
struct SheetHistory {
	/// One release: the roll-up, the ages it was solved at, and the global
	/// directions of its offsets.
	static struct Release {
		Rollup roll;
		RollupGrid grid;
		double[3] outboard = 0;
		double[3] up = 0;
	}

	RollupGrid grid;
	Release[] releases;
	private double grid_steps;
	private size_t grid_points;

	/// Age every release by one step, and make the newest an empty one of
	/// num_groups groups at radius r_release. The history is as long as the
	/// filaments, points; steps_per_rev time steps make a revolution.
	ref Release push(size_t points, double steps_per_rev, size_t num_groups, double r_release) return {
		import std.math : isClose;
		if(releases.length != points) releases = new Release[points];
		if(grid.age.length == 0 || grid_points != points || !isClose(grid_steps, steps_per_rev, 1.0e-9)) {
			// The sheets already released keep the ages they were solved at.
			grid = RollupGrid(steps_per_rev, points);
			grid_steps = steps_per_rev;
			grid_points = points;
		}
		auto oldest = releases[$ - 1];
		foreach_reverse(i; 1..points) releases[i] = releases[i - 1];
		// The oldest's arrays are used again.
		oldest.roll.gamma.length = num_groups;
		oldest.roll.r_release.length = num_groups;
		oldest.roll.gamma[] = 0;
		oldest.roll.r_release[] = r_release;
		oldest.roll.table = null;
		oldest.grid = grid;
		releases[0] = oldest;
		return releases[0];
	}
}

/// The velocities of N vortices of strength q (circulation over 2 pi) on each
/// other, with a squared core d2.
@fastmath private void particle_velocity(size_t N)(ref const double[N] y, ref const double[N] z, ref const double[N] q, double d2, ref double[N] v_y, ref double[N] v_z) {
	// Single precision, a block of vortices at a time: a few times faster,
	// and as good to a part in a million of the velocity.
	enum size_t block = 16;
	static assert(N%block == 0);
	float[N] f_y, f_z, f_q;
	foreach(j; 0..N) {
		f_y[j] = y[j];
		f_z[j] = z[j];
		f_q[j] = q[j];
	}
	immutable float f_d2 = d2;
	for(size_t i = 0; i < N; i += block) {
		float[block] a = 0, b = 0;
		foreach(j; 0..N) {
			immutable float y_j = f_y[j], z_j = f_z[j], q_j = f_q[j];
			foreach(k; 0..block) {
				immutable float dy = f_y[i + k] - y_j, dz = f_z[i + k] - z_j;
				immutable float w = q_j/(dy*dy + dz*dz + f_d2);
				a[k] -= w*dz;
				b[k] += w*dy;
			}
		}
		foreach(k; 0..block) {
			v_y[i + k] = a[k];
			v_z[i + k] = b[k];
		}
	}
}

/++
 +	Roll up the sheet between the circulation peak and the tip.
 +
 +	Params:
 +		grid = The ages to solve at.
 +		r = Element radii over the rotor radius, increasing.
 +		gamma = Bound circulation of the elements, times the time step over R^2.
 +		peak = Element of the circulation peak.
 +		extreme = Element of a reversed tip's extreme, or r.length without one.
 +		core = Core radius of the particles, over the rotor radius.
 +		num_groups = Groups of the peak's sign; the reversed tip has one more.
 +/
Rollup roll_up(ref const RollupGrid grid, const double[] r, const double[] gamma, size_t peak, size_t extreme, double core, size_t num_groups) {
	import std.exception : enforce;
	import std.math : PI, abs, cos, sqrt;
	enum size_t N = 64;
	enforce(core > 0, "the vortex sheet needs a core radius, r_0, above zero to roll up");
	assert(r.length == gamma.length && peak < r.length && num_groups > 0);

	// The bound circulation, falling to zero at the tip.
	double gamma_at(double x) {
		if(x >= 1.0) return 0.0;
		if(x >= r[$ - 1]) return gamma[$ - 1]*(1.0 - x)/(1.0 - r[$ - 1]);
		size_t e = peak;
		while(e + 1 < r.length && r[e + 1] <= x) e++;
		return e + 1 < r.length ? gamma[e] + (gamma[e + 1] - gamma[e])*(x - r[e])/(r[e + 1] - r[e]) : gamma[e];
	}

	// Particles from the tip in, closest together at the tip, where the
	// circulation falls fastest.
	double[N] y, z, q;
	immutable double r_peak = r[peak];
	immutable double r_reversed = extreme < r.length ? r[extreme] : 2.0;
	double outer = 1.0, gamma_outer = 0.0, total = 0;
	foreach(j; 0..N) {
		immutable double inner = r_peak + (1.0 - r_peak)*cos(0.5*PI*(j + 1)/N);
		immutable double gamma_inner = j + 1 == N ? gamma[peak] : gamma_at(inner);
		y[j] = 0.5*(outer + inner);
		z[j] = 0;
		q[j] = gamma_inner - gamma_outer;
		if(y[j] < r_reversed) total += abs(q[j]);
		outer = inner;
		gamma_outer = gamma_inner;
	}

	// Groups of equal circulation from the tip in; past the reversed extreme,
	// where the sheet has the other sign, a group of its own.
	Rollup roll;
	roll.gamma = new double[num_groups + 1];
	roll.r_release = new double[num_groups + 1];
	roll.gamma[] = 0;
	roll.r_release[] = 1.0;
	size_t[N] group;
	double sum = 0;
	foreach(j; 0..N) {
		if(y[j] >= r_reversed) {
			group[j] = num_groups;
		} else {
			immutable double middle = sum + 0.5*abs(q[j]);
			immutable size_t k = total > 0 ? cast(size_t)(num_groups*middle/total) : 0;
			group[j] = k < num_groups ? k : num_groups - 1;
			sum += abs(q[j]);
		}
		roll.gamma[group[j]] += q[j];
	}

	roll.table = new float[grid.age.length*(num_groups + 1)*3];
	void store(size_t node) {
		foreach(k; 0..num_groups + 1) {
			double w = 0, a = 0, b = 0, s = 0;
			// The small part keeps a group without circulation at its middle.
			foreach(j; 0..N) if(group[j] == k) {
				immutable double m = abs(q[j]) + 1.0e-30;
				w += m;
				a += m*y[j];
				b += m*z[j];
			}
			if(w > 0) {
				a /= w;
				b /= w;
				foreach(j; 0..N) if(group[j] == k) s += (abs(q[j]) + 1.0e-30)*((y[j] - a)^^2 + (z[j] - b)^^2);
				s = sqrt(s/w);
			} else {
				a = 1.0;
			}
			if(node == 0) roll.r_release[k] = a;
			auto row = roll.table[(node*(num_groups + 1) + k)*3..$];
			row[0] = a - roll.r_release[k];
			row[1] = b;
			row[2] = s;
		}
	}
	store(0);

	// Fourth-order Runge-Kutta between the nodes.
	double[N] strength, k_y, k_z, y_mid, z_mid, sum_y, sum_z;
	foreach(j; 0..N) strength[j] = q[j]/(2*PI);
	immutable double d2 = core*core;
	foreach(n; 1..grid.age.length) {
		immutable double h = grid.age[n] - grid.age[n - 1];
		particle_velocity(y, z, strength, d2, k_y, k_z);
		sum_y[] = k_y[];
		sum_z[] = k_z[];
		y_mid[] = y[] + 0.5*h*k_y[];
		z_mid[] = z[] + 0.5*h*k_z[];
		particle_velocity(y_mid, z_mid, strength, d2, k_y, k_z);
		sum_y[] += 2*k_y[];
		sum_z[] += 2*k_z[];
		y_mid[] = y[] + 0.5*h*k_y[];
		z_mid[] = z[] + 0.5*h*k_z[];
		particle_velocity(y_mid, z_mid, strength, d2, k_y, k_z);
		sum_y[] += 2*k_y[];
		sum_z[] += 2*k_z[];
		y_mid[] = y[] + h*k_y[];
		z_mid[] = z[] + h*k_z[];
		particle_velocity(y_mid, z_mid, strength, d2, k_y, k_z);
		y[] += h/6*(sum_y[] + k_y[]);
		z[] += h/6*(sum_z[] + k_z[]);
		store(n);
	}
	return roll;
}

unittest {
	// Circulation and its first moment, the impulse of the sheet, are
	// conserved as it rolls up, for either sign and with a reversed tip.
	import std.math : abs, sqrt;
	auto grid = RollupGrid(360);
	assert(grid.age[$ - 1] >= 720 && grid.node.length >= 720);
	enum size_t ne = 48;
	auto r = new double[ne], g = new double[ne];
	foreach(reversed; [false, true]) foreach(sign; [1.0, -1.0]) {
		foreach(e; 0..ne) {
			immutable double x = (e + 0.5)/ne;
			r[e] = 0.22 + 0.78*x;
			g[e] = sign*3.0e-4*sqrt(x*(1 - x))*(reversed ? 1 - 1.2*x*x*x : 1);
		}
		size_t peak = 0, extreme = ne;
		foreach(e; 0..ne) if(g[e]*sign > g[peak]*sign) peak = e;
		if(reversed) {
			extreme = peak;
			foreach(e; peak..ne) if(g[e]*sign < g[extreme]*sign) extreme = e;
			assert(g[extreme]*sign < 0);
		}
		auto roll = roll_up(grid, r, g, peak, extreme, 0.003, 4);
		double sum = 0, moment = 0;
		foreach(k; 0..5) {
			sum += roll.gamma[k];
			moment += roll.gamma[k]*roll.r_release[k];
		}
		assert(abs(sum - g[peak]) < 1.0e-12);
		if(reversed) assert(roll.gamma[4]*sign < 0);
		else assert(roll.gamma[4] == 0);
		// The groups of the peak's sign share the circulation.
		foreach(k; 0..4) assert(abs(roll.gamma[k]/(sum - roll.gamma[4]) - 0.25) < 0.05);
		foreach(age; [0, 30, 200, 700]) {
			double m_y = 0, m_z = 0;
			foreach(k; 0..5) {
				immutable v = roll.at(grid, k, age);
				m_y += roll.gamma[k]*(roll.r_release[k] + v[0]);
				m_z += roll.gamma[k]*v[1];
				assert(v[2] >= 0);
			}
			if(!reversed) assert(abs(m_y - moment) < 2.0e-3*abs(moment) && abs(m_z) < 2.0e-3*abs(moment));
		}
		// The tip rolls up inboard and over the sheet, in the direction the
		// circulation's sign gives it.
		if(!reversed) {
			immutable v = roll.at(grid, 0, 60);
			assert(v[0] < 0 && v[1]*sign > 0);
		}
	}
}

unittest {
	// The history keeps each release with its age, and with the ages it was
	// solved at when the time step changes.
	SheetHistory h;
	foreach(i; 0..5) h.push(16, 360, 3, 0.9).roll.gamma[0] = i;
	foreach(i; 0..5) assert(h.releases[i].roll.gamma[0] == 4 - i && h.releases[i].roll.gamma.length == 3);
	foreach(i; 0..20) h.push(16, 360, 3, 0.9).roll.gamma[0] = i;
	foreach(i; 0..16) assert(h.releases[i].roll.gamma[0] == 19 - i);
	assert(h.grid.age[$ - 1] >= 16 && h.grid.age[$ - 1] < 32);
	h.push(16, 180, 3, 0.9);
	assert(h.releases[1].roll.gamma[0] == 19 && h.releases[1].grid.age[1] == 0.5 && h.releases[0].grid.age[1] == 0.25);
	// Rounding does not make new ages, and another length starts again.
	const ages = h.grid.age.ptr;
	h.push(16, 180*(1 + 1.0e-15), 3, 0.9);
	assert(h.grid.age.ptr == ages);
	h.push(8, 180, 3, 0.9);
	assert(h.releases[1].roll.gamma.length == 0);
}
