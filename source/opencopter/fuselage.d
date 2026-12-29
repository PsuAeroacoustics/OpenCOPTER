module opencopter.fuselage;

version(LDC) import ldc.attributes : fastmath; else private enum fastmath;
import opencopter.aircraft.geometry : Frame;
import opencopter.config : chunk_size;
import opencopter.math : Mat4, Vec3, Vec4;
import opencopter.math.inverse : invert_checked;
import opencopter.memory : allocate_dense, Chunk;

import numd.linearalgebra.matrix;

import std.algorithm : sort;
import std.exception : enforce;
import std.format : format;
import std.math : abs, atan2, fmax, fmin, isFinite, log, PI, sqrt;

/// A flat quadrilateral source panel in its own axes: the corners in its plane,
/// counter-clockwise seen from outside, about its center.
private struct Panel {
	double[3] center, normal, tangent, binormal;
	double[4] x, y;
	double area = 0;
	/// Square of the distance past which the panel acts as a point source. With
	/// this and the groups', the velocity is within about 1% of the exact one.
	double far2 = 0;
}

/// Velocity and potential at a point of a source of unit strength per unit area
/// spread evenly over a panel (Hess and Smith 1967). On the panel itself the
/// velocity is that of the outer side.
private struct SourceFlow {
	double[3] velocity = [0.0, 0.0, 0.0];
	double potential = 0;
}

private SourceFlow source_panel(const ref Panel p, double[3] point) {
	double X = 0, Y = 0, Z = 0;
	foreach(i; 0..3) {
		immutable double d = point[i] - p.center[i];
		X += d*p.tangent[i];
		Y += d*p.binormal[i];
		Z += d*p.normal[i];
	}
	immutable double size = sqrt(p.area);
	if(abs(Z) < 1e-9*size) Z = 0;
	immutable double h = abs(Z);

	double v_x = 0, v_y = 0, solid_angle = 0, integral = 0;
	foreach(i; 0..4) {
		immutable size_t j = (i + 1)%4;
		immutable double e_x = p.x[j] - p.x[i], e_y = p.y[j] - p.y[i];
		immutable double d = sqrt(e_x*e_x + e_y*e_y);
		// A triangle has two corners at one point.
		if(d < 1e-9*size) continue;
		immutable double a_x = p.x[i] - X, a_y = p.y[i] - Y, b_x = p.x[j] - X, b_y = p.y[j] - Y;
		immutable double r_a = sqrt(a_x*a_x + a_y*a_y + h*h), r_b = sqrt(b_x*b_x + b_y*b_y + h*h);
		// The edge's normal, out of the panel, and how far inside of the edge the point is.
		immutable double m_x = e_y/d, m_y = -e_x/d;
		immutable double inside = a_x*m_x + a_y*m_y;
		immutable double l = log((r_a + r_b + d)/fmax(r_a + r_b - d, 1e-12*size));
		v_x += m_x*l;
		v_y += m_y*l;
		integral += inside*l;
		immutable double s_a = (a_x*e_x + a_y*e_y)/d, s_b = (b_x*e_x + b_y*e_y)/d;
		immutable double q = inside*inside + h*h;
		if(q > 0) solid_angle += atan2(inside*s_b, q + h*r_b) - atan2(inside*s_a, q + h*r_a);
	}
	immutable double v_z = Z < 0 ? -solid_angle : solid_angle;
	SourceFlow flow;
	foreach(i; 0..3) flow.velocity[i] = (v_x*p.tangent[i] + v_y*p.binormal[i] + v_z*p.normal[i])/(4*PI);
	flow.potential = -(integral - h*solid_angle)/(4*PI);
	return flow;
}

/// Centers and strengths of chunk_size panels, for points far from them.
private struct PanelChunk {
	Chunk x, y, z, far2, strength;
	/// Which panels they are.
	size_t[chunk_size] panel = no_panel;
}
private enum size_t no_panel = size_t.max;

/// Groups of neighbouring panels, chunk_size of them, as a source and a dipole
/// each, for points far from the whole group. Single precision: most of the
/// wake is far from all of them.
private struct GroupChunk {
	float[chunk_size] x, y, z, far2, source, dipole_x, dipole_y, dipole_z;
	/// The panel chunks first[k]..first[k] + count[k].
	size_t[chunk_size] first = 0, count = 0;
}
/// Panel chunks in a group at most.
private enum size_t group_size = 2;

/++
 +	The flow around a fuselage, in potential flow: a source panel on each facet
 +	of its surface, with the strengths that let no air through any of them.
 +
 +	The air arriving at the fuselage is the freestream and the velocity of the
 +	rotors' blades and wake and of the wings (solve), so the fuselage answers the rotor. Its own
 +	velocity (velocity_at) acts on the blades and the wings and moves the wake.
 +	Pressures on the surface come with it. There is no boundary layer and no
 +	separation, and the thickness of the blades is left out.
 +
 +	All of it works in the axes of `frame`, in m and m/s.
 +/
class Fuselage {
	Frame* frame;
	/// Steps from one solution to the next. The strengths stay as they are in between.
	size_t steps_per_update = 1;

	private {
		size_t steps_since = 0;
		double time_since = 0;
		Panel[] panels;
		PanelChunk[] chunks;
		GroupChunk[] groups;
		double[][] inverse;
		// Velocity (a component at a time) and potential at the centers of unit strengths.
		double[][][3] influence;
		double[][] potentials;

		double[] strength, last_strength;
		double[3][] onset;
		// The part of it that is the wings'.
		double[3][] wing_onset;
		double[] rotor_pressure;
		double[3] freestream = [0.0, 0.0, 0.0];
		// Time between the last two sets of strengths; 0 before there are two.
		double interval = 0;
		bool solved = false;
	}

	/++
	 +	Params:
	 +		_frame = The axes the corners are in. Must outlive the fuselage.
	 +		corners = x, y and z of the four corners of each panel, m,
	 +			counter-clockwise seen from outside. A triangle repeats a corner.
	 +			Together the panels must close the surface.
	 +/
	this(Frame* _frame, const double[] corners) {
		enforce(_frame !is null, "a fuselage needs a frame");
		enforce(corners.length >= 4*12 && corners.length%12 == 0, "a fuselage needs at least four panels of four corners, x, y and z each");
		frame = _frame;
		immutable size_t n = corners.length/12;
		panels = new Panel[n];

		double total_area = 0, volume = 0;
		double[3] open = [0.0, 0.0, 0.0];
		foreach(i, ref p; panels) {
			auto c = corners[12*i..12*(i + 1)];
			double[3] diagonal_1, diagonal_2;
			foreach(k; 0..3) {
				foreach(j; 0..4) {
					enforce(isFinite(c[3*j + k]), format!"corner %s of fuselage panel %s is not finite"(j, i));
					p.center[k] = (j == 0 ? 0 : p.center[k]) + 0.25*c[3*j + k];
				}
				diagonal_1[k] = c[6 + k] - c[k];
				diagonal_2[k] = c[9 + k] - c[3 + k];
			}
			double[3] n_a = cross(diagonal_1, diagonal_2);
			immutable double twice_area = norm(n_a);
			immutable double across = fmax(norm(diagonal_1), norm(diagonal_2));
			enforce(twice_area > 1e-9*across*across, format!"fuselage panel %s has no area"(i));
			p.area = 0.5*twice_area;
			p.normal[] = n_a[]/twice_area;
			p.tangent[] = diagonal_1[]/norm(diagonal_1);
			p.binormal = cross(p.normal, p.tangent);
			foreach(j; 0..4) {
				double[3] d = c[3*j..3*j + 3][] - p.center[];
				p.x[j] = dot(d, p.tangent);
				p.y[j] = dot(d, p.binormal);
			}
			p.far2 = (2*across)^^2;
			total_area += p.area;
			open[] += 0.5*n_a[];
			volume += 0.5*dot(p.center, n_a)/3;
		}
		enforce(norm(open) < 1e-3*total_area, "the fuselage's panels do not close its surface");
		enforce(volume > 0, "the fuselage's panels face inward: their corners must run counter-clockwise seen from outside");

		auto normal_velocity = allocate_dense(n, n);
		inverse = allocate_dense(n, n);
		potentials = allocate_dense(n, n);
		foreach(ref component; influence) component = allocate_dense(n, n);
		foreach(i, ref at; panels) {
			foreach(j, ref of; panels) {
				immutable flow = source_panel(of, at.center);
				foreach(k; 0..3) influence[k][i][j] = flow.velocity[k];
				potentials[i][j] = flow.potential;
				normal_velocity[i][j] = dot(flow.velocity, at.normal);
			}
		}
		invert_checked(inverse, normal_velocity, "fuselage panels");

		make_groups();

		strength = new double[n];
		last_strength = new double[n];
		rotor_pressure = new double[n];
		onset = new double[3][n];
		wing_onset = new double[3][n];
		strength[] = 0;
		last_strength[] = 0;
		rotor_pressure[] = 0;
	}

	/// Sort the panels into chunks and groups of neighbours.
	private void make_groups() {
		auto order = new size_t[panels.length];
		foreach(i, ref o; order) o = i;
		size_t num_groups = 0;

		void divide(size_t[] some) {
			if(some.length > group_size*chunk_size) {
				double[3] low = panels[some[0]].center, high = low;
				foreach(i; some) foreach(k; 0..3) {
					low[k] = fmin(low[k], panels[i].center[k]);
					high[k] = fmax(high[k], panels[i].center[k]);
				}
				size_t axis = 0;
				foreach(k; 1..3) if(high[k] - low[k] > high[axis] - low[axis]) axis = k;
				sort!((a, b) => panels[a].center[axis] < panels[b].center[axis])(some);
				// Only the last chunk of all is not full.
				immutable size_t middle = (some.length + 2*chunk_size - 1)/(2*chunk_size)*chunk_size;
				divide(some[0..middle]);
				divide(some[middle..$]);
				return;
			}

			if(num_groups%chunk_size == 0) {
				GroupChunk empty;
				static foreach(field; ["x", "y", "z", "source", "dipole_x", "dipole_y", "dipole_z"]) {
					__traits(getMember, empty, field)[] = 0;
				}
				// Never far, and without panels to add near it.
				empty.far2[] = float.max;
				groups ~= empty;
			}
			auto group = &groups[$ - 1];
			immutable size_t g = num_groups++%chunk_size;
			group.first[g] = chunks.length;
			double[3] middle = [0.0, 0.0, 0.0];
			foreach(i; some) middle[] += panels[i].center[]/some.length;
			double reach = 0, panel_far = 0;
			foreach(n, i; some) {
				if(n%chunk_size == 0) {
					PanelChunk empty;
					empty.x[] = middle[0]; empty.y[] = middle[1]; empty.z[] = middle[2];
					empty.far2[] = -1; empty.strength[] = 0;
					chunks ~= empty;
				}
				auto c = &chunks[$ - 1];
				immutable size_t k = n%chunk_size;
				c.panel[k] = i;
				c.x[k] = panels[i].center[0];
				c.y[k] = panels[i].center[1];
				c.z[k] = panels[i].center[2];
				c.far2[k] = panels[i].far2;
				double[3] d = panels[i].center[] - middle[];
				reach = fmax(reach, norm(d));
				panel_far = fmax(panel_far, sqrt(panels[i].far2));
			}
			group.count[g] = chunks.length - group.first[g];
			group.x[g] = middle[0]; group.y[g] = middle[1]; group.z[g] = middle[2];
			group.far2[g] = fmax(3.5*reach, reach + panel_far)^^2;
		}
		divide(order);
	}

	/// The strengths as point sources, and those of the groups.
	private void spread_strengths() {
		foreach(ref c; chunks) foreach(k; 0..chunk_size) {
			if(c.panel[k] != no_panel) c.strength[k] = strength[c.panel[k]]*panels[c.panel[k]].area/(4*PI);
		}
		foreach(ref group; groups) foreach(g; 0..chunk_size) {
			double q = 0, d_x = 0, d_y = 0, d_z = 0;
			foreach(ref c; chunks[group.first[g]..group.first[g] + group.count[g]]) foreach(k; 0..chunk_size) {
				q += c.strength[k];
				d_x += c.strength[k]*(c.x[k] - group.x[g]);
				d_y += c.strength[k]*(c.y[k] - group.y[g]);
				d_z += c.strength[k]*(c.z[k] - group.z[g]);
			}
			group.source[g] = q;
			group.dipole_x[g] = d_x; group.dipole_y[g] = d_y; group.dipole_z[g] = d_z;
		}
	}

	@property size_t length() const { return panels.length; }

	/// Center of panel i, in `frame`.
	double[3] center(size_t i) const { return panels[i].center; }

	/// Counts a step of dt, and whether the strengths are due for an update after it.
	bool due(double dt) {
		steps_since++;
		time_since += dt;
		return !solved || steps_since >= steps_per_update;
	}

	/++
	 +	The strengths for air arriving at the panels.
	 +
	 +	Params:
	 +		global_freestream = The freestream, in global axes.
	 +		rotor_velocity = Velocity of the blades and the wake at the center of
	 +			a panel, in global axes: void delegate(Chunk x, Chunk y, Chunk z,
	 +			out Chunk v_x, out Chunk v_y, out Chunk v_z).
	 +		rotor_pressure_at = Pressure of the blades' loads over density at a
	 +			point of `frame`: double delegate(double[3]).
	 +		wing_velocity = Velocity of the wings, like rotor_velocity. Null for
	 +			none.
	 +/
	void solve(RV, RP, WV = typeof(null))(Vec4 global_freestream, scope RV rotor_velocity, scope RP rotor_pressure_at, scope WV wing_velocity = null) {
		auto flow = Vec4(global_freestream[0], global_freestream[1], global_freestream[2], 0);
		immutable local_freestream = frame.inverse_global_matrix*flow;
		foreach(k; 0..3) freestream[k] = local_freestream[k];

		foreach(ref chunk; chunks) {
			auto position = Vector!(4, Chunk)(1);
			position[0][] = chunk.x[];
			position[1][] = chunk.y[];
			position[2][] = chunk.z[];
			immutable global = frame.global_matrix*position;
			auto velocity = Vector!(4, Chunk)(0);
			immutable Chunk x = global[0], y = global[1], z = global[2];
			Chunk v_x = 0, v_y = 0, v_z = 0;
			rotor_velocity(x, y, z, v_x, v_y, v_z);
			velocity[0][] = v_x[];
			velocity[1][] = v_y[];
			velocity[2][] = v_z[];
			immutable local = frame.inverse_global_matrix*velocity;
			auto local_wing = Vector!(4, Chunk)(0);
			static if(!is(WV == typeof(null))) {
				Chunk w_x = 0, w_y = 0, w_z = 0;
				wing_velocity(x, y, z, w_x, w_y, w_z);
				velocity[0][] = w_x[];
				velocity[1][] = w_y[];
				velocity[2][] = w_z[];
				local_wing = frame.inverse_global_matrix*velocity;
			}
			foreach(e; 0..chunk_size) {
				immutable size_t i = chunk.panel[e];
				if(i == no_panel) continue;
				foreach(k; 0..3) {
					enforce(isFinite(local[k][e]), format!"the wake's velocity at fuselage panel %s is not finite"(i));
					enforce(isFinite(local_wing[k][e]), format!"the wings' velocity at fuselage panel %s is not finite"(i));
					wing_onset[i][k] = local_wing[k][e];
					onset[i][k] = freestream[k] + local[k][e] + local_wing[k][e];
				}
			}
		}

		last_strength[] = strength[];
		strength[] = 0;
		foreach(i, ref s; strength) {
			foreach(j, ref p; panels) s -= inverse[i][j]*dot(onset[j], p.normal);
		}
		spread_strengths();
		foreach(i, ref p; panels) rotor_pressure[i] = rotor_pressure_at(p.center);
		interval = solved ? time_since : 0;
		solved = true;
		steps_since = 0;
		time_since = 0;
	}

	private void add_panels(const ref PanelChunk c, const double[3] point, ref Chunk v_x, ref Chunk v_y, ref Chunk v_z) const {
		immutable Chunk dx = point[0] - c.x[], dy = point[1] - c.y[], dz = point[2] - c.z[];
		immutable Chunk r2 = dx[]*dx[] + dy[]*dy[] + dz[]*dz[];
		immutable Chunk i3 = inverse_cube(r2);
		// Near and far in loops of their own: with both in one, LDC 1.43 at -O3
		// made every far panel's velocity NaN.
		bool any_near = false;
		foreach(k; 0..chunk_size) {
			immutable bool far = r2[k] > c.far2[k];
			immutable double q = far ? c.strength[k]*i3[k] : 0.0;
			v_x[k] += q*dx[k];
			v_y[k] += q*dy[k];
			v_z[k] += q*dz[k];
			any_near |= !far;
		}
		if(!any_near) return;
		foreach(k; 0..chunk_size) {
			if(r2[k] > c.far2[k] || c.panel[k] == no_panel) continue;
			immutable near = source_panel(panels[c.panel[k]], point);
			immutable double s = strength[c.panel[k]];
			v_x[k] += s*near.velocity[0];
			v_y[k] += s*near.velocity[1];
			v_z[k] += s*near.velocity[2];
		}
	}

	/// The velocity at a point of the groups it is far from; near is set to 1 for the others.
	@fastmath private static float[3] far_velocity(const GroupChunk[] groups, float x, float y, float z, float[chunk_size][] near) {
		import core.math : sqrt;
		float[chunk_size] v_x = 0, v_y = 0, v_z = 0;
		foreach(i, ref g; groups) foreach(k; 0..chunk_size) {
			immutable float dx = x - g.x[k], dy = y - g.y[k], dz = z - g.z[k];
			immutable float r2 = dx*dx + dy*dy + dz*dz;
			immutable bool far = r2 > g.far2[k];
			near[i][k] = far ? 0.0f : 1.0f;
			immutable float i2 = 1.0f/(far ? r2 : 1.0f);
			immutable float i3 = far ? i2*sqrt(i2) : 0.0f;
			immutable float q = i3*(g.source[k] + 3.0f*i2*(g.dipole_x[k]*dx + g.dipole_y[k]*dy + g.dipole_z[k]*dz));
			v_x[k] += q*dx - i3*g.dipole_x[k];
			v_y[k] += q*dy - i3*g.dipole_y[k];
			v_z[k] += q*dz - i3*g.dipole_z[k];
		}
		float[3] v = 0;
		foreach(k; 0..chunk_size) {
			v[0] += v_x[k];
			v[1] += v_y[k];
			v[2] += v_z[k];
		}
		return v;
	}

	/// The fuselage's velocity at global points, in global axes. Nothing at points without a position.
	Vector!(4, Chunk) velocity_at(const ref Chunk x, const ref Chunk y, const ref Chunk z) const {
		auto global = Vector!(4, Chunk)(1);
		global.mData[0][] = x[];
		global.mData[1][] = y[];
		global.mData[2][] = z[];
		immutable local = frame.inverse_global_matrix*global;
		auto velocity = Vector!(4, Chunk)(0);
		scope near_groups = new float[chunk_size][groups.length];

		foreach(e; 0..chunk_size) {
			immutable double[3] point = [local[0][e], local[1][e], local[2][e]];
			// Wake elements that do not exist yet can have any position.
			if(!isFinite(point[0]) || !isFinite(point[1]) || !isFinite(point[2])) continue;
			Chunk v_x = 0, v_y = 0, v_z = 0;
			auto near = near_groups[];
			immutable float[3] far = far_velocity(groups, point[0], point[1], point[2], near);
			foreach(i, ref g; groups) foreach(k; 0..chunk_size) {
				if(near[i][k] == 0) continue;
				foreach(ref c; chunks[g.first[k]..g.first[k] + g.count[k]]) add_panels(c, point, v_x, v_y, v_z);
			}
			velocity[0][e] += far[0];
			velocity[1][e] += far[1];
			velocity[2][e] += far[2];
			foreach(k; 0..chunk_size) {
				velocity[0][e] += v_x[k];
				velocity[1][e] += v_y[k];
				velocity[2][e] += v_z[k];
			}
		}
		return frame.global_matrix*velocity;
	}

	/// Velocity of the air along the surface at each panel's center: x, y and z in `frame` for each.
	double[] surface_velocities() const {
		auto u = new double[3*panels.length];
		foreach(i; 0..panels.length) {
			foreach(k; 0..3) u[3*i + k] = onset[i][k] + sum_product(influence[k][i], strength);
		}
		return u;
	}

	/++
	 +	Pressure at each panel's center less that far upstream, over density, m^2/s^2.
	 +
	 +	With U the freestream, v the velocity of the rotors and u the whole
	 +	velocity, the unsteady Bernoulli equation gives
	 +
	 +		p/rho = (U^2 - u^2)/2 - d(phi_rotors)/dt - d(phi_fuselage)/dt,
	 +
	 +	and the rotors' own pressure, p_r/rho = -d(phi_rotors)/dt - U.v, is that
	 +	of the blades' forces. Their potential is not used: the wake keeps the shed
	 +	vorticity for part of a revolution only, and dropping it makes a
	 +	d(phi_rotors)/dt far too large.
	 +
	 +	A wing needs neither term. Its lattice stays where it is, so the pressure
	 +	field of its lift is -U.v_wing and the two cancel: in steady flow what is
	 +	left is Bernoulli's equation with its velocity in u. The pressure of a
	 +	change of its lift, d(phi_wing)/dt less U.v of the vorticity it sheds, is
	 +	left out, as the lattice sheds none.
	 +/
	double[] surface_pressures() const {
		auto p = new double[panels.length];
		auto change = new double[panels.length];
		change[] = strength[] - last_strength[];
		const u = surface_velocities();
		foreach(i; 0..panels.length) {
			double[3] rotor = onset[i][] - freestream[] - wing_onset[i][];
			double[3] total = u[3*i..3*i + 3];
			p[i] = 0.5*(dot(freestream, freestream) - dot(total, total)) + rotor_pressure[i] + dot(freestream, rotor);
			if(interval > 0) p[i] -= sum_product(potentials[i], change)/interval;
		}
		return p;
	}
}

private {
	/// 1/r^3 from r^2.
	Chunk inverse_cube(const Chunk r2) {
		Chunk i3;
		foreach(k; 0..chunk_size) i3[k] = 1.0/(r2[k]*sqrt(r2[k]));
		return i3;
	}
	double dot(const double[3] a, const double[3] b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
	double norm(const double[3] a) { return sqrt(dot(a, a)); }
	double[3] cross(const double[3] a, const double[3] b) {
		return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]];
	}
	double sum_product(const double[] a, const double[] b) {
		double s = 0;
		foreach(i; 0..a.length) s += a[i]*b[i];
		return s;
	}
}

version(unittest) {
	/// Corners of a sphere's panels.
	private double[] sphere(double radius, double[3] middle, size_t around, size_t along) {
		import std.math : cos, sin;
		double[] corners;
		double[3] at(size_t i, size_t j) {
			immutable double t = PI*i/along, p = 2*PI*(j%around)/around;
			// The exact pole, so that the panels there are triangles.
			immutable double s = i == 0 || i == along ? 0.0 : sin(t);
			return [middle[0] + radius*s*cos(p), middle[1] + radius*s*sin(p), middle[2] + radius*cos(t)];
		}
		foreach(i; 0..along) foreach(j; 0..around) {
			corners ~= at(i, j)[] ~ at(i + 1, j)[] ~ at(i + 1, j + 1)[] ~ at(i, j + 1)[];
		}
		return corners;
	}
	private Frame* still_frame(double angle = 0) {
		auto frame = new Frame(Vec3(0, 1, 0), angle, Vec3(0, 0, 0), null, "fuselage", "aircraft");
		frame.update(Mat4.identity);
		return frame;
	}
	private void no_rotor(const ref Chunk, const ref Chunk, const ref Chunk, ref Chunk, ref Chunk, ref Chunk) {}
}

// One panel against points spread over it, and as a point source far away.
unittest {
	Panel p;
	p.normal = [0.0, 0.0, 1.0]; p.tangent = [1.0, 0.0, 0.0]; p.binormal = [0.0, 1.0, 0.0];
	p.center = [0.0, 0.0, 0.0];
	p.x = [-0.5, 0.6, 0.4, -0.5]; p.y = [-0.3, -0.4, 0.5, 0.2];
	double area = 0;
	foreach(i; 0..4) area += 0.5*(p.x[i]*p.y[(i + 1)%4] - p.x[(i + 1)%4]*p.y[i]);
	p.area = area;
	foreach(point; [[0.3, 0.2, 0.4], [0.9, -0.2, -0.3], [-0.2, 1.1, 0.1]]) {
		double[3] v = [0.0, 0.0, 0.0];
		double phi = 0;
		enum m = 400;
		foreach(a; 0..m) foreach(b; 0..m) {
			immutable double s = (a + 0.5)/m, t = (b + 0.5)/m;
			immutable double[4] w = [(1 - s)*(1 - t), s*(1 - t), s*t, (1 - s)*t];
			double x = 0, y = 0, x_s = 0, y_s = 0, x_t = 0, y_t = 0;
			immutable double[4] w_s = [-(1 - t), 1 - t, t, -t], w_t = [-(1 - s), -s, s, 1 - s];
			foreach(i; 0..4) {
				x += w[i]*p.x[i]; y += w[i]*p.y[i];
				x_s += w_s[i]*p.x[i]; y_s += w_s[i]*p.y[i];
				x_t += w_t[i]*p.x[i]; y_t += w_t[i]*p.y[i];
			}
			immutable double dA = (x_s*y_t - x_t*y_s)/(m*m);
			double[3] d = [point[0] - x, point[1] - y, point[2]];
			immutable double r = norm(d);
			v[] += d[]*(dA/(4*PI*r^^3));
			phi -= dA/(4*PI*r);
		}
		double[3] at = point[0..3];
		immutable flow = source_panel(p, at);
		foreach(k; 0..3) assert(abs(flow.velocity[k] - v[k]) < 1e-5, format!"%s %s"(flow.velocity, v));
		assert(abs(flow.potential - phi) < 1e-5);
	}
	// Half the strength leaves on each side.
	assert(abs(source_panel(p, [0.0, 0.0, 0.0]).velocity[2] - 0.5) < 1e-12);
	assert(abs(source_panel(p, [0.0, 0.0, -1e-6]).velocity[2] + 0.5) < 1e-4);
}

// A sphere in an even flow, in axes turned from the global ones: the velocity
// outside is a dipole's and Cp = 1 - 9/4 sin^2.
unittest {
	import std.math : cos, sin;
	enum double a = 0.8, V = 30.0, turn = 0.3;
	auto body_ = new Fuselage(still_frame(turn), sphere(a, [0.0, 0.0, 0.0], 24, 16));
	assert(body_.length == 24*16);
	Chunk x = 2.0, y = 0.0, z = 0.0;
	x[1] = 0; y[1] = 1.5;
	x[2] = double.nan;
	x[3] = -0.9; y[3] = 0.1; z[3] = 0.1;	// close to the surface
	// No strengths, no velocity.
	assert(body_.velocity_at(x, y, z)[0][0] == 0);
	body_.solve(Vec4(V, 0, 0, 0), &no_rotor, (double[3]) => 0.0);
	auto v = body_.velocity_at(x, y, z);
	void near(double got, double expected, double tolerance = 0.02*V) {
		assert(abs(got - expected) < tolerance, format!"%s instead of %s"(got, expected));
	}
	// phi = V a^3 x/(2 r^3)
	near(v[0][0], -V*(a/2)^^3);
	near(v[0][1], 0.5*V*(a/1.5)^^3);
	near(v[1][1], 0);
	assert(v[0][2] == 0 && v[1][2] == 0 && v[2][2] == 0);
	immutable double r2 = 0.81 + 0.02, r = sqrt(r2);
	near(v[0][3], 0.5*V*a^^3*(1/r^^3 - 3*0.81/r^^5), 0.04*V);

	const u = body_.surface_velocities();
	foreach(i; 0..body_.length) assert(abs(dot(u[3*i..3*i + 3][0..3], body_.panels[i].normal)) < 1e-9*V);

	// Near and far, the same as every panel on its own.
	foreach(at; [[-0.9, 0.1, 0.1], [0.0, 1.0, 0.5], [2.0, 1.0, -1.0], [5.0, 0.0, 3.0]]) {
		double[3] point = at[0..3], exact = [0.0, 0.0, 0.0];
		foreach(i, ref panel; body_.panels) {
			immutable flow = source_panel(panel, point);
			exact[] += body_.strength[i]*flow.velocity[];
		}
		auto global = body_.frame.global_matrix*Vec4(point[0], point[1], point[2], 1);
		x[] = global[0]; y[] = global[1]; z[] = global[2];
		auto local = body_.frame.inverse_global_matrix*body_.velocity_at(x, y, z);
		double[3] error = [local[0][0] - exact[0], local[1][0] - exact[1], local[2][0] - exact[2]];
		assert(norm(error) < 0.02*norm(exact), format!"%s of %s at %s"(error, exact, point));
	}

	// RMS error of Cp, which falls with the panels' size.
	double pressure_error(size_t around, size_t along) {
		auto ball = new Fuselage(still_frame(turn), sphere(a, [0.0, 0.0, 0.0], around, along));
		ball.solve(Vec4(V, 0, 0, 0), &no_rotor, (double[3]) => 0.0);
		const p = ball.surface_pressures();
		double sum = 0, area = 0;
		foreach(i, ref panel; ball.panels) {
			// The flow's direction in the body's axes.
			immutable double along_flow = panel.normal[0]*cos(turn) + panel.normal[2]*sin(turn);
			sum += panel.area*(p[i]/(0.5*V*V) - (1 - 2.25*(1 - along_flow*along_flow)))^^2;
			area += panel.area;
		}
		return sqrt(sum/area);
	}
	immutable double coarse = pressure_error(12, 8), fine = pressure_error(24, 16);
	assert(fine < 0.02 && fine < 0.5*coarse, format!"%s, %s"(coarse, fine));
}

// Air at rest set moving: the sphere's reaction is that of its added mass, and
// the pressure of the air's own acceleration is the rotor's to give.
unittest {
	enum double a = 0.5, acceleration = 4.0, dt = 0.01;
	auto body_ = new Fuselage(still_frame, sphere(a, [0.2, 0.1, 0.0], 24, 16));
	double speed = 0;
	void gust(const ref Chunk, const ref Chunk, const ref Chunk, ref Chunk v_x, ref Chunk v_y, ref Chunk v_z) {
		v_x[] = speed; v_y[] = 0; v_z[] = 0;
	}
	// -d(phi)/dt of the even flow phi = speed*x
	double pressure(double[3] at) { return -acceleration*at[0]; }
	assert(body_.due(dt));
	body_.solve(Vec4(0, 0, 0, 0), &gust, &pressure);
	speed = acceleration*dt;
	body_.steps_per_update = 2;
	assert(!body_.due(dt/2) && body_.due(dt/2));
	body_.solve(Vec4(0, 0, 0, 0), &gust, &pressure);
	const p = body_.surface_pressures();
	double force = 0;
	foreach(i, ref panel; body_.panels) force -= p[i]*panel.normal[0]*panel.area;
	// 3/2 of the mass of the air the sphere displaces.
	immutable double expected = 1.5*4.0/3.0*PI*a^^3*acceleration;
	assert(abs(force/expected - 1) < 0.04, format!"%s instead of %s"(force, expected));
}

// A horseshoe vortex over a sphere: as a wing, it gives the pressures it gives
// as a rotor, whose lift's pressure field is given with it, while its
// circulation changes too.
unittest {
	enum double a = 0.5, V = 20.0, dt = 0.01, far = 4000.0;
	double[3] left = [0.1, -1.5, 0.8], right = [0.1, 1.5, 0.8];
	double gamma = 0;
	// Straight vortex from p to q, circulation gamma from p to q.
	void add_vortex(double[3] p, double[3] q, double[3] at, ref double[3] v) {
		double[3] e = q[] - p[], d_p = at[] - p[], d_q = at[] - q[];
		double[3] c = [d_p[1]*d_q[2] - d_p[2]*d_q[1], d_p[2]*d_q[0] - d_p[0]*d_q[2], d_p[0]*d_q[1] - d_p[1]*d_q[0]];
		immutable double k = gamma/(4*PI)*(dot(e, d_p)/norm(d_p) - dot(e, d_q)/norm(d_q))/dot(c, c);
		v[] += k*c[];
	}
	void horseshoe(const ref Chunk x, const ref Chunk y, const ref Chunk z, ref Chunk v_x, ref Chunk v_y, ref Chunk v_z) {
		foreach(k; 0..chunk_size) {
			double[3] at = [x[k], y[k], z[k]], v = [0.0, 0.0, 0.0];
			add_vortex([far, left[1], left[2]], left, at, v);
			add_vortex(left, right, at, v);
			add_vortex(right, [far, right[1], right[2]], at, v);
			v_x[k] = v[0]; v_y[k] = v[1]; v_z[k] = v[2];
		}
	}
	// The air's share of the lift, -rho U x gamma dl = -rho V gamma dy along z.
	double lift_pressure(double[3] at) {
		enum size_t n = 400;
		immutable double dy = (right[1] - left[1])/n;
		double p = 0;
		foreach(i; 0..n) {
			double[3] d = [at[0] - left[0], at[1] - left[1] - (i + 0.5)*dy, at[2] - left[2]];
			p -= V*gamma*dy*d[2]/(4*PI*norm(d)^^3);
		}
		return p;
	}
	void still(const ref Chunk, const ref Chunk, const ref Chunk, ref Chunk v_x, ref Chunk v_y, ref Chunk v_z) {
		v_x[] = 0; v_y[] = 0; v_z[] = 0;
	}
	auto corners = sphere(a, [0.0, 0.0, 0.0], 16, 12);
	auto as_wing = new Fuselage(still_frame, corners), as_rotor = new Fuselage(still_frame, corners);
	auto wrong = new Fuselage(still_frame, corners);
	immutable freestream = Vec4(V, 0, 0, 0);
	foreach(circulation; [6.0, 9.0]) {
		gamma = circulation;
		foreach(b; [as_wing, as_rotor, wrong]) b.due(dt);
		as_wing.solve(freestream, &still, (double[3]) => 0.0, &horseshoe);
		as_rotor.solve(freestream, &horseshoe, &lift_pressure);
		wrong.solve(freestream, &horseshoe, (double[3]) => 0.0);
		assert(as_wing.surface_velocities() == as_rotor.surface_velocities());
		const p = as_wing.surface_pressures(), q = as_rotor.surface_pressures(), w = wrong.surface_pressures();
		double largest = 0, without = 0;
		foreach(i; 0..p.length) {
			largest = fmax(largest, abs(p[i] - q[i]));
			without = fmax(without, abs(w[i] - q[i]));
		}
		// What a rotor without its lift's pressure is out by.
		assert(without > 0.02*V*V/2, format!"%s"(without));
		assert(largest < 1e-3*without, format!"%s of %s"(largest, without));
	}
}

unittest {
	import std.exception : assertThrown;
	auto corners = sphere(1.0, [0.0, 0.0, 0.0], 8, 6);
	assertThrown(new Fuselage(null, corners));
	assertThrown(new Fuselage(still_frame, corners[0..24]));
	assertThrown(new Fuselage(still_frame, corners[0..$ - 1]));
	assertThrown(new Fuselage(still_frame, corners[12*8..$]));	// a hole
	auto inward = corners.dup;
	foreach(i; 0..corners.length/12) foreach(j; 0..4) inward[12*i + 3*j..12*i + 3*j + 3] = corners[12*i + 3*(3 - j)..12*i + 3*(3 - j) + 3];
	assertThrown(new Fuselage(still_frame, inward));
	corners[5] = double.nan;
	assertThrown(new Fuselage(still_frame, corners));
}
