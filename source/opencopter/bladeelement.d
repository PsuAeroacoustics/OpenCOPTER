module opencopter.bladeelement;

import opencopter.aircraft;
import opencopter.airfoilmodels : ChunkFlowConditions;
import opencopter.atmosphere;
import opencopter.inflow;
import opencopter.liftmodels;
import opencopter.math;
import opencopter.memory;
import opencopter.trim;
import opencopter.wake : WakeHistoryT, WakeT, is_wake, update_wake, compute_wake_induced_velocities, InducedVelocities, near_wake_skip_chunks;
import opencopter.bwi;
import opencopter.config : chunk_size;

import numd.linearalgebra.matrix;

import std.algorithm;
import std.array;
import std.conv;
import std.math;
import std.traits;
import std.typecons;

import core.memory;

/++
 +	Wake that gives the blade the dynamic-inflow velocity directly, instead of
 +	the vortex wake's Biot-Savart velocity. The blade's near wake is then part
 +	of that inflow, so compute_blade_properties uses the legacy bound
 +	circulation with it whatever the blade's near_wake settings say.
 +/
struct DynamicInflowWake(RS) {

	RS[] rotor_states;
}

InducedVelocities compute_wake_induced_velocities(W, AS)(auto ref W wake, immutable Chunk x, immutable Chunk y, immutable Chunk z, auto ref AS ac_state, size_t rotor_idx, size_t blade_idx, size_t blade_chunk_idx = 0, bool single_rotor = false, bool shed_only = false, bool tip_only = false, bool trackBWIevents = false, size_t own_trailer_skip_chunks = 0)
	if(isInstanceOf!(DynamicInflowWake, W))
{
	import std.stdio : writeln;
	InducedVelocities ret;
	
	ret.v_x[] = 0.0;
	ret.v_y[] = 0.0;
	ret.v_z[] = 0.0;
	
	if(!shed_only) {
		auto global_infow = Vector!(4, Chunk)(0);
		foreach(i_rotor_idx, ref interacting_rotor; wake.rotor_states) {
			auto xyz_chunk = Vector!(4, Chunk)(1);

			xyz_chunk.mData[0][] = x[];
			xyz_chunk.mData[1][] = y[];
			xyz_chunk.mData[2][] = z[];

			//writeln("\t\tglobal_x = ", x[]);
			//writeln("\t\tglobal_y = ", y[]);
			//writeln("\t\tglobal_z = ", z[]);
			auto xyz_tpp = interacting_rotor.inflow_model.frame.inverse_global_matrix * xyz_chunk;  // back currected!!
			
			//writeln("\t\ttpp_x = ", xyz_tpp[0][]);
			//writeln("\t\ttpp_y = ", xyz_tpp[1][]);
			//writeln("\t\ttpp_z = ", xyz_tpp[2][]);
			immutable Chunk lambda_i = interacting_rotor.inflow_model.inflow_at(xyz_tpp)[];

			//writeln("\t\tinduced inflow from rotor ", i_rotor_idx, " = ", lambda_i[]);
			auto local_inflow = Vector!(4, Chunk)(0);
			
			local_inflow[2][] = lambda_i[];
			local_inflow[3][] = 0.0;
			global_infow += interacting_rotor.inflow_model.frame.global_matrix * local_inflow;  // back currected!!
			//writeln("\t\tx global inflow from rotor ", i_rotor_idx, " = ", global_infow[0][]);
			//writeln("\t\ty global inflow from rotor ", i_rotor_idx, " = ", global_infow[1][]);
			//writeln("\t\tz global inflow from rotor ", i_rotor_idx, " = ", global_infow[2][]);
		}

		ret.v_x[] = global_infow[0][];
		ret.v_y[] = global_infow[1][];
		ret.v_z[] = global_infow[2][];
	}

	return ret;
}
/++
 +	Bound circulation and effective angle of attack of every section of a
 +	blade with the near_wake model.
 +
 +	With the circulation normalised as G = Gamma/((b/2) Omega R), b the blade
 +	length, and u the section speed over Omega R, the Weissinger-L condition
 +	with near-wake trailers is
 +
 +		A G = u (alpha - alpha_0 + delta/(2 pi)),
 +
 +	where alpha is the section angle from the blade-element kinematics, which
 +	already includes the free wake beyond the near wake. The section lift of
 +	the circulation is cl_KJ = (b/c) G/u, and the effective angle is the one
 +	at which a 2 pi section with offset delta gives it,
 +	alpha_eff = alpha_0 + (cl_KJ - delta)/(2 pi). delta is iterated to
 +	cl_table(alpha_eff) - 2 pi (alpha_eff - alpha_0), so at convergence the
 +	table lift equals the Kutta-Joukowski lift: camber, the Mach and Reynolds
 +	dependence of the slope and stall all reach the circulation and the wake.
 +	The previous step's delta starts the iteration.
 +
 +	Writes aoa_eff and cl_offset in blade_state, and the dimensional
 +	circulation to circulation_model.solved_gamma.
 +/
/// An angle wrapped to [-pi, pi].
double wrap_angle(double a) @nogc nothrow @safe {
	import std.math : PI, remainder;
	return remainder(a, 2.0*PI);
}

/// Relative velocity, inflow angle and geometric angle of attack of a section.
struct SectionKinematics {
	/// Perpendicular velocity, positive down through the disk, flapping included.
	Chunk u_p;
	/// atan2(u_p, u_t), in [-pi, pi]; zero when the section has no relative speed.
	Chunk inflow_angle;
	/// theta - inflow_angle, wrapped to [-pi, pi].
	Chunk aoa;
}

/++
 +	Section kinematics from the air's perpendicular velocity u_p_air, the
 +	tangential velocity u_t and the section's flapping velocity u_p_flap,
 +	all over the tip speed, and the pitch theta. The flapping velocity
 +	enters the relative velocity once, so the angle is exact in every
 +	quadrant, reverse flow and u_t = 0 included; for small u_p/u_t it
 +	reduces to the classical theta - u_p_air/u_t - u_p_flap/u_t.
 +/
SectionKinematics section_kinematics(const Chunk u_p_air, const Chunk u_t, const Chunk theta, const Chunk u_p_flap) @nogc nothrow @safe {
	static import std.math;
	SectionKinematics k;
	foreach(i; 0..chunk_size) {
		immutable double up = u_p_air[i] + u_p_flap[i];
		k.u_p[i] = up;
		k.inflow_angle[i] = (up == 0.0 && u_t[i] == 0.0) ? 0.0 : std.math.atan2(up, u_t[i]);
		k.aoa[i] = wrap_angle(theta[i] - k.inflow_angle[i]);
	}
	return k;
}

/// Section lift and drag, and their thrust and in-plane components.
struct SectionForces {
	Chunk dC_L, dC_D;
	/// Direction cosines of the effective relative wind.
	Chunk cos_inflow, sin_inflow;
	/// Normal (thrust) and in-plane (drag, torque) components.
	Chunk dC_T, dC_Db;
}

/++
 +	Resolve the section's lift and drag coefficients C_l, C_d into thrust
 +	and in-plane force. Lift is normal and drag parallel to the effective
 +	relative wind, at theta - aoa_eff from the hub plane; the dynamic
 +	pressure uses the same velocity, u_t and u_p with flapping included,
 +	as the angle. Continuous in every quadrant; zero at zero speed.
 +/
SectionForces section_forces(const Chunk u_p, const Chunk u_t, const Chunk C_l, const Chunk C_d, const Chunk chord, const Chunk theta, const Chunk aoa_eff) {
	SectionForces f;
	f.dC_L = steady_sectional_model(u_p, u_t, C_l, chord);
	f.dC_D = steady_sectional_model(u_p, u_t, C_d, chord);
	Chunk inflow_angle = theta[] - aoa_eff[];
	f.cos_inflow = cos(inflow_angle);
	f.sin_inflow = sin(inflow_angle);
	f.dC_T[] = f.dC_L[]*f.cos_inflow[] - f.dC_D[]*f.sin_inflow[];
	f.dC_Db[] = f.dC_L[]*f.sin_inflow[] + f.dC_D[]*f.cos_inflow[];
	return f;
}

/++
 +	Onset speed, as a fraction of the tip speed, below which a section takes
 +	no part in the near-wake solve. Near the reverse-flow boundary the
 +	section lift from the circulation, cl = (b/c) G/u, is otherwise
 +	unbounded.
 +/
enum double near_wake_min_onset_speed = 1.0e-3;

/// Bound on the near-wake lift offset delta.
enum double near_wake_max_cl_offset = 8.0*std.math.PI;

void solve_near_wake_circulation(BG, BS, RG, RIS)(auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, double near_wake_angle, scope ChunkFlowConditions delegate(size_t) conditions_of) {
	static import std.math;
	import std.math : PI, abs, sqrt, fmax, fmin;

	auto wl = blade_state.circulation_model;
	wl.ensure(blade, BoundCirculationModel.near_wake, near_wake_angle);

	immutable double omega = rotor_input.angular_velocity;
	immutable double two_pi = 2.0*PI;
	immutable double gamma_scale = std.math.sgn(omega)*0.5*blade.blade_length*rotor.radius*abs(omega);
	immutable size_t num_chunks = blade.chunks.length;
	auto rhs = wl.scratch_rhs;
	auto g = wl.scratch_g;

	double relaxation = 1.0;
	double last_residual = double.infinity;
	size_t iteration = 0;
	double residual = 0;
	for(; iteration < blade.near_wake.max_iterations; iteration++) {
		foreach(chunk_idx; 0..num_chunks) {
			immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
			immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];
			immutable Chunk alpha_0 = blade.airfoil.zero_lift_aoa(chunk_idx);
			foreach(k; 0..chunk_size) {
				immutable double u = sqrt(u_t[k]*u_t[k] + u_p[k]*u_p[k]);
				// A section with almost no onset flow does not drive the
				// circulation; see near_wake_min_onset_speed.
				rhs[chunk_idx*chunk_size + k] = u >= near_wake_min_onset_speed
					? u*(blade_state.chunks[chunk_idx].aoa[k] - alpha_0[k] + blade_state.chunks[chunk_idx].cl_offset[k]/two_pi)
					: 0.0;
			}
		}

		wl.solve(rhs, g);

		residual = 0;
		foreach(chunk_idx; 0..num_chunks) {
			immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
			immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];
			immutable Chunk alpha_0 = blade.airfoil.zero_lift_aoa(chunk_idx);
			Chunk cl_kj;
			Chunk aoa_eff;
			bool[chunk_size] slow;
			foreach(k; 0..chunk_size) {
				immutable size_t i = chunk_idx*chunk_size + k;
				immutable double u = sqrt(u_t[k]*u_t[k] + u_p[k]*u_p[k]);
				slow[k] = !(u >= near_wake_min_onset_speed);
				if(slow[k]) {
					// Its lift is negligible, and g/u would amplify the
					// neighbours' coupling into a meaningless section lift:
					// keep the kinematic angle and drop the offset.
					cl_kj[k] = 0.0;
					aoa_eff[k] = blade_state.chunks[chunk_idx].aoa[k];
					blade_state.chunks[chunk_idx].cl_offset[k] = 0.0;
				} else {
					cl_kj[k] = blade.blade_length/(blade.chunks[chunk_idx].chord[k]*rotor.radius)*g[i]/u;
					aoa_eff[k] = alpha_0[k] + (cl_kj[k] - blade_state.chunks[chunk_idx].cl_offset[k])/two_pi;
				}
				wl.solved_gamma[i] = gamma_scale*g[i];
			}
			blade_state.chunks[chunk_idx].aoa_eff[] = aoa_eff[];

			immutable ChunkFlowConditions conditions = conditions_of(chunk_idx);
			auto coefficients = blade.airfoil.compute_coefficients(chunk_idx, aoa_eff, conditions);
			foreach(k; 0..chunk_size) {
				if(slow[k]) continue;
				residual = fmax(residual, abs(coefficients.C_l[k] - cl_kj[k]));
				immutable double target = coefficients.C_l[k] - two_pi*(aoa_eff[k] - alpha_0[k]);
				immutable double offset = blade_state.chunks[chunk_idx].cl_offset[k] + relaxation*(target - blade_state.chunks[chunk_idx].cl_offset[k]);
				// The offset seeds the next step's solve, so a diverged value
				// must not persist. Its physical range is the table lift less
				// 2 pi (alpha - alpha_0) over the full circle, well inside the bound.
				blade_state.chunks[chunk_idx].cl_offset[k] = std.math.isFinite(offset)
					? fmax(-near_wake_max_cl_offset, fmin(near_wake_max_cl_offset, offset))
					: 0.0;
			}
		}

		if(residual <= blade.near_wake.tolerance) break;
		// Past stall the table slope turns negative and the plain iteration
		// can overshoot; damp it whenever the residual grows.
		if(residual > last_residual) relaxation = fmax(0.1, 0.5*relaxation);
		last_residual = residual;
	}
	wl.last_residual = residual;
	wl.last_iterations = iteration < blade.near_wake.max_iterations ? iteration + 1 : iteration;
}

//extern (C++) void compute_blade_properties(BG, BS, RG, RIS, RS, AS, I, W)(auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, auto ref RS rotor_state, auto ref AS ac_state, I inflow, auto ref W wake, double time, double dt, size_t rotor_idx, size_t blade_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
void compute_blade_properties(BG, BS, RG, RIS, RS, AS, W)   (auto ref BG blade, auto ref BS blade_state, auto ref RG rotor, auto ref RIS rotor_input, auto ref RS rotor_state, auto ref AS ac_state, auto ref W wake, double dt, size_t rotor_idx, size_t blade_idx, immutable Atmosphere atmo, size_t iteration, bool trackBWIevents, bool converged)
	if(is_blade_geometry!BG && is_blade_state!BS && is_rotor_geometry!RG && is_rotor_input_state!RIS && is_rotor_state!RS && is_aircraft_state!AS && is_wake!W)
{
	version(LDC) pragma(inline, true);
	version(GNU) pragma(inline, true);

	static import std.math;

	import std.stdio : writeln;

	debug writeln("SOS: ", atmo.speed_of_sound);
	debug writeln("density: ", atmo.density);
	debug writeln("dynamic_viscosity: ", atmo.dynamic_viscosity);

	debug writeln("rotor state frame name: ", rotor_state.inflow_model.frame.name);

	// With the near_wake model the blade's own trailers act on it only beyond
	// the near wake, which its Weissinger-L circulation represents.
	// The near-wake model needs the vortex wake: with DynamicInflowWake the
	// inflow model already covers the near wake, and its Weissinger-L
	// trailers would count it twice.
	enum bool vortex_wake = !isInstanceOf!(DynamicInflowWake, W);
	immutable bool near_wake_model = vortex_wake && blade.near_wake.model == BoundCirculationModel.near_wake;
	immutable size_t own_trailer_skip = near_wake_model
		? near_wake_skip_chunks(blade.near_wake.angle, rotor_input.angular_velocity, dt) : 0;

	// Inflow is measured in the aerodynamic frame, the blade frame without
	// feathering, because theta is measured from the hub plane. See
	// aerodynamic_frame.
	immutable AerodynamicFrame aero_frame = aerodynamic_frame(blade.frame.global_matrix, blade.frame.inverse_global_matrix, rotor.frame.global_matrix);
	
	//writeln("blade_idx = ", blade_idx);
	foreach(chunk_idx; 0..blade.chunks.length) {

		immutable Chunk effective_azimuth = blade_state.azimuth - std.math.sgn(rotor_input.angular_velocity)*blade.chunks[chunk_idx].sweep[];
		immutable Chunk cos_sweep = cos(blade.chunks[chunk_idx].sweep);
		immutable Chunk cos_azimuth = cos(effective_azimuth);
		immutable Chunk sin_azimuth = sin(effective_azimuth);
		//writeln("\t Chunk idx = ", chunk_idx);
		auto wake_velocities = wake.compute_wake_induced_velocities(blade_state.chunks[chunk_idx].x, blade_state.chunks[chunk_idx].y, blade_state.chunks[chunk_idx].z, ac_state, rotor_idx, blade_idx, chunk_idx, false, false, true, trackBWIevents, own_trailer_skip);
		//writeln("wake_velocities calculated");
		auto shed_wake_velocities = wake.compute_wake_induced_velocities(blade_state.chunks[chunk_idx].x, blade_state.chunks[chunk_idx].y, blade_state.chunks[chunk_idx].z, ac_state, rotor_idx, blade_idx, 0, false, true, false, false);
		//writeln("shed wake velocities calculated");
		//writeln("\n");
		auto wing_global_infow = Vector!(4, Chunk)(0);

		foreach(ref wing_state ; ac_state.wing_states) {

			auto xyz_chunk = Vector!(4, Chunk)(1);
			xyz_chunk.mData[0][] = blade_state.chunks[chunk_idx].x[];
			xyz_chunk.mData[1][] = blade_state.chunks[chunk_idx].y[];
			xyz_chunk.mData[2][] = blade_state.chunks[chunk_idx].z[];
			debug writeln("/n assigned xyz_chunk: x = ",blade_state.chunks[chunk_idx].x[]);

			debug writeln("wing state inflow frame name: ", wing_state.inflow_model.frame);
			
			auto xyz_tpp = wing_state.inflow_model.frame.inverse_global_matrix * xyz_chunk; // back corrected!!
			debug writeln("converted xyz to wing coordinates:", xyz_tpp);

			auto wing_ind_vel = wing_state.inflow_model.compute_wing_induced_vel_on_blade(xyz_tpp[0], xyz_tpp[1], xyz_tpp[2]);
			debug writeln("wing induced velocity calculated, V = ", wing_ind_vel);

			auto local_wing_inflow = Vector!(4, Chunk)(0);
			local_wing_inflow[0][] = wing_ind_vel.v_x[];
			local_wing_inflow[1][] = wing_ind_vel.v_y[];
			local_wing_inflow[2][] = wing_ind_vel.v_z[];

			wing_global_infow += wing_state.inflow_model.frame.global_matrix * local_wing_inflow; //back corrected!!
			debug writeln("wing inflow in the global coordinates is calculated to be,", wing_global_infow);
		}

		auto wake_global_vel = Vector!(4, Chunk)(0);
		auto shed_wake_global_vel = Vector!(4, Chunk)(0);

		wake_global_vel[0][] = wake_velocities.v_x[] + wing_global_infow[0][];
		wake_global_vel[1][] = wake_velocities.v_y[] + wing_global_infow[1][];
		wake_global_vel[2][] = wake_velocities.v_z[] + wing_global_infow[2][];

		/*writeln("wake_velocities: ");
		writeln("\tv_x = ", wake_velocities.v_x[]);
		writeln("\tv_y = ", wake_velocities.v_y[]);
		writeln("\tv_z = ", wake_velocities.v_z[]);
		writeln("wing global inflow: ");
		writeln("\tv_x = ", wing_global_infow[0][]);
		writeln("\tv_y = ", wing_global_infow[1][]);
		writeln("\tv_z = ", wing_global_infow[2][]);*/

		shed_wake_global_vel[0][] = shed_wake_velocities.v_x[];
		shed_wake_global_vel[1][] = shed_wake_velocities.v_y[];
		shed_wake_global_vel[2][] = shed_wake_velocities.v_z[];

		/*writeln("shed wake velocities: ");
		writeln("\tv_x = ", shed_wake_velocities.v_x[]);
		writeln("\tv_y = ", shed_wake_velocities.v_x[]);
		writeln("\tv_z = ", shed_wake_velocities.v_x[]);*/

		immutable total_vel_vec = aero_frame.to_local * (wake_global_vel + ac_state.freestream);  // back corrected!!
		immutable shed_vel_vec = aero_frame.to_local * shed_wake_global_vel; // back corrected!!

		blade_state.chunks[chunk_idx].blade_local_vel = total_vel_vec;

		immutable vel_dot = total_vel_vec.dot(blade.chunks[chunk_idx].af_norm);
		immutable projected_vel = total_vel_vec - blade.chunks[chunk_idx].af_norm*vel_dot;

		immutable shed_vel_dot = shed_vel_vec.dot(blade.chunks[chunk_idx].af_norm);
		immutable shed_projected_vel = shed_vel_vec - blade.chunks[chunk_idx].af_norm*shed_vel_dot;

		blade_state.chunks[chunk_idx].projected_vel = /+blade.frame.global_matrix*+/projected_vel;

		immutable Chunk wake_z = -projected_vel[2][];

		// Perpendicular velocity of the air through the section, positive
		// down through the disk, without the blade's own flapping motion.
		immutable Chunk u_p_air = (wake_z[] - shed_projected_vel[2][])/(rotor.radius*abs(rotor_input.angular_velocity));//*cos_sweep[];

		blade_state.chunks[chunk_idx].shed_u_p[] = shed_projected_vel[2][]/(rotor.radius*abs(rotor_input.angular_velocity));

		immutable Chunk mu_sin_azimuth = -rotor_state.advance_ratio*sin_azimuth[];

		immutable wing_inflow_on_blade = aero_frame.to_local * wing_global_infow;
		immutable Chunk ut_blade_due_to_wake = (total_vel_vec[1][] + shed_vel_vec[1][])/(rotor.radius*abs(rotor_input.angular_velocity));
		immutable Chunk ut_blade_due_to_wing = wing_inflow_on_blade[1][]/(rotor.radius*abs(rotor_input.angular_velocity));

		immutable Chunk u_t = (blade.chunks[chunk_idx].r[] + std.math.sgn(rotor_input.angular_velocity)*mu_sin_azimuth[] - ut_blade_due_to_wing[])*cos_sweep[];
		//immutable Chunk u_t = (-blade.chunks[chunk_idx].r[]*std.math.sgn(rotor_input.angular_velocity) - ut_blade_due_to_wake[])*cos_sweep[];
		//immutable Chunk u_t = (blade.chunks[chunk_idx].r[] - total_vel_vec[1][]) * cos_sweep[];
		
		// The section's flapping velocity, r beta_dot, moves the blade up
		// through the air, which adds to the downward relative flow.
		immutable Chunk u_p_flap = (rotor_input.blade_flapping_rate[blade_idx]/abs(rotor_input.angular_velocity))*blade.chunks[chunk_idx].r[];

		immutable Chunk theta = (rotor_input.blade_pitches[blade_idx] + blade.chunks[chunk_idx].twist[])[]*cos_sweep[];
		immutable SectionKinematics kinematics = section_kinematics(u_p_air, u_t, theta, u_p_flap);
		immutable Chunk u_p = kinematics.u_p;

		blade_state.chunks[chunk_idx].u_p[] = u_p[];
		blade_state.chunks[chunk_idx].u_t[] = u_t[];
		blade_state.chunks[chunk_idx].theta[] = theta[];
		blade_state.chunks[chunk_idx].inflow_angle[] = kinematics.inflow_angle[];
		blade_state.chunks[chunk_idx].aoa[] = kinematics.aoa[];

		debug writeln("aoa: ", blade_state.chunks[chunk_idx].aoa);
		debug writeln("inflow_angle: ", kinematics.inflow_angle);
		
		immutable Chunk u_squared = (u_t[]*u_t[] + u_p[]*u_p[]);
		immutable Chunk u_inf = sqrt(u_squared);
		immutable Chunk dimensional_u_inf = u_inf[] * rotor.radius * abs(rotor_input.angular_velocity);
		immutable Chunk M_inf = dimensional_u_inf[]/atmo.speed_of_sound;
	}

	// C callers fill Atmosphere field by field, and the bundled examples leave
	// kinematic_viscosity at zero; only the D constructor derives it. Fall back
	// to mu/rho so the section Reynolds number is still right.
	immutable double kinematic_viscosity = (atmo.kinematic_viscosity > 0.0 && isFinite(atmo.kinematic_viscosity))
		? atmo.kinematic_viscosity
		: ((atmo.density > 0.0 && atmo.dynamic_viscosity > 0.0) ? atmo.dynamic_viscosity/atmo.density : 0.0);

	// Section conditions for the airfoil model. chord and r are normalized
	// by the rotor radius.
	ChunkFlowConditions section_conditions_of(size_t chunk_idx) {
		immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
		immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];
		Chunk u_squared = u_t[]*u_t[] + u_p[]*u_p[];
		immutable Chunk u_inf = sqrt(u_squared);
		immutable Chunk dimensional_u_inf = u_inf[] * rotor.radius * abs(rotor_input.angular_velocity);

		ChunkFlowConditions conditions;
		conditions.mach[] = dimensional_u_inf[]/atmo.speed_of_sound;
		if(kinematic_viscosity > 0.0) {
			conditions.reynolds[] = dimensional_u_inf[]*blade.chunks[chunk_idx].chord[]*(rotor.radius/kinematic_viscosity);
		} else {
			// No viscosity given: Reynolds-dependent models use their reference value.
			conditions.reynolds[] = double.nan;
		}
		conditions.tip_relief_dmach = blade.airfoil.tip_relief_dmach(blade.chunks[chunk_idx].r, blade.chunks[chunk_idx].chord);
		return conditions;
	}

	if(near_wake_model) {
		// The Weissinger-L trailers end where the blade's own free-wake
		// trailers start acting on it, a whole number of wake chunks behind it.
		solve_near_wake_circulation(blade, blade_state, rotor, rotor_input, own_trailer_skip*chunk_size*abs(rotor_input.angular_velocity)*dt, &section_conditions_of);
	} else {
		// The settings may have changed since the blade state was built.
		blade_state.circulation_model.ensure(blade, BoundCirculationModel.legacy, double.infinity);
	}

	foreach(chunk_idx; 0..blade.chunks.length) {
		immutable Chunk u_p = blade_state.chunks[chunk_idx].u_p[];
		immutable Chunk u_t = blade_state.chunks[chunk_idx].u_t[];

		immutable Chunk u_squared = (u_t[]*u_t[] + u_p[]*u_p[]);
		immutable Chunk u_inf = sqrt(u_squared);
		immutable Chunk dimensional_u_inf = u_inf[] * rotor.radius * abs(rotor_input.angular_velocity);

		ChunkFlowConditions section_conditions = section_conditions_of(chunk_idx);

		Chunk gamma;
		if(near_wake_model) {
			// Circulation and effective angle from the near-wake solve above.
			gamma[] = blade_state.circulation_model.solved_gamma[chunk_idx*chunk_size..(chunk_idx + 1)*chunk_size];
		} else {
			// Legacy model. The Mach-independent slope converts the bound
			// circulation, which the Weissinger-L matrix finds for a 2 pi
			// section, back to an effective angle; the table's own slope and
			// zero-lift angle never reach the circulation.
			immutable Chunk C_l_alpha = blade.airfoil.lift_curve_slope(chunk_idx);

			gamma = blade_state.circulation_model.compute_bound_circulation_band(blade_state, chunk_idx, rotor_input.angular_velocity, C_l_alpha, blade.airfoil.zero_lift_aoa(chunk_idx));

			debug writeln("gamma_hat: ", gamma);

			// Denormalize gamma
			gamma[] *= 0.5 * blade.blade_length * dimensional_u_inf[];

			debug writeln("gamma: ", gamma);

			immutable Chunk alpha_0 = blade.airfoil.zero_lift_aoa(chunk_idx);
			foreach(k; 0..chunk_size) {
				// gamma is proportional to the section speed, so the ratio is
				// finite as the speed goes to zero; at exactly zero speed there
				// is no circulation and the section keeps its geometric angle.
				blade_state.chunks[chunk_idx].aoa_eff[k] = u_inf[k] > 0.0
					? 2.0*std.math.sgn(rotor_input.angular_velocity)*gamma[k]/(u_inf[k]*C_l_alpha[k]*blade.chunks[chunk_idx].chord[k]*std.math.abs(rotor_input.angular_velocity)*rotor.radius*rotor.radius) + alpha_0[k]
					: blade_state.chunks[chunk_idx].aoa[k];
			}
		}

		debug writeln("aoa_eff: ", blade_state.chunks[chunk_idx].aoa_eff);
		debug writeln("aoa_0: ", blade.airfoil.zero_lift_aoa(chunk_idx)[]);

		auto af_coefficients = blade.airfoil.compute_coefficients(chunk_idx, blade_state.chunks[chunk_idx].aoa_eff, section_conditions);

		blade_state.chunks[chunk_idx].d_gamma[] = blade_state.chunks[chunk_idx].gamma[] - gamma[];
		blade_state.chunks[chunk_idx].gamma[] = gamma[];

		immutable SectionForces forces = section_forces(u_p, u_t, af_coefficients.C_l, af_coefficients.C_d, blade.chunks[chunk_idx].chord, blade_state.chunks[chunk_idx].theta, blade_state.chunks[chunk_idx].aoa_eff);
		immutable Chunk dC_L = forces.dC_L;
		immutable Chunk dC_D = forces.dC_D;

		blade_state.chunks[chunk_idx].dC_l[] = af_coefficients.C_l[];
		blade_state.chunks[chunk_idx].dC_d[] = af_coefficients.C_d[];

		blade_state.chunks[chunk_idx].dC_L_dot = (dC_L[] - blade_state.chunks[chunk_idx].dC_L[])/dt;
		blade_state.chunks[chunk_idx].dC_L[] = dC_L[];
		blade_state.chunks[chunk_idx].dC_D[] = dC_D[];

		immutable Chunk cos_inflow = forces.cos_inflow;
		immutable Chunk sin_inflow = forces.sin_inflow;

		immutable Chunk cos_collective = std.math.cos(rotor_input.blade_pitches[blade_idx]);
		immutable Chunk sin_collective = std.math.sin(rotor_input.blade_pitches[blade_idx]);

		immutable Chunk dC_N = blade_state.chunks[chunk_idx].dC_L[]*cos_collective[];
		immutable Chunk dC_c = -blade_state.chunks[chunk_idx].dC_L[]*sin_collective[];

		immutable Chunk dC_T = forces.dC_T;
		immutable Chunk dC_Db = forces.dC_Db;

		blade_state.chunks[chunk_idx].dC_T_dot = (dC_T[] - blade_state.chunks[chunk_idx].dC_T[])/dt;
		blade_state.chunks[chunk_idx].dC_T[] = dC_T[];
		blade_state.chunks[chunk_idx].dC_Db[] = dC_Db[];
		blade_state.chunks[chunk_idx].dC_Db_induced[] = blade_state.chunks[chunk_idx].dC_L[]*sin_inflow[];
		blade_state.chunks[chunk_idx].dC_Db_profile[] = blade_state.chunks[chunk_idx].dC_D[]*cos_inflow[];
		blade_state.chunks[chunk_idx].dC_N[] = dC_N[];
		blade_state.chunks[chunk_idx].dC_c[] = dC_c[];

		blade_state.chunks[chunk_idx].dC_My[] = dC_T[]*blade.chunks[chunk_idx].r[];
		blade_state.chunks[chunk_idx].dC_Mz[] = dC_Db[]*blade.chunks[chunk_idx].r[];

	}

	blade_state.chunks[$-1].d_gamma[$-1] = 0;
	blade_state.chunks[0].d_gamma[0] = 0;

	blade_state.C_T = integrate_trapaziodal!"dC_T"(blade_state, blade);
	blade_state.C_Mz = integrate_trapaziodal!"dC_Mz"(blade_state, blade);
	blade_state.C_My = integrate_trapaziodal!"dC_My"(blade_state, blade);

	// Nitya, 09.14
	
	static if(!isInstanceOf!(DynamicInflowWake, W))
	{
		if(converged && trackBWIevents){
			auto normal = Vector!(4, Chunk)(0);
			normal[2][] = 1;
			auto updated_normal = blade.frame.global_matrix * normal;  // Darshan : Haven't changed, kept for Nitya
			double[3] normalVec;
			normalVec[0] = updated_normal[0][0];
			normalVec[1] = updated_normal[1][0];
			normalVec[2] = updated_normal[2][0];
			//double[] r = get_geometry_array!"r"(blade);
			//writeln("1. bladeElement, before  iteration:", iteration);
			// foreach (i_rotor_idx; 0..wake.rotor_wakes.length){
			// 	//writeln("wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length:", wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length);
			// 	foreach (i_blade_idx; 0..wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction.length) {
			// 		/*if(wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.empty){
			// 			writeln("no interaction point");
			// 		} else{
			// 			wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.clear();
			// 		}*/
			// 		wake.rotor_wakes[i_rotor_idx].interaction_perRotor[rotor_idx].blade_vortex_interaction[blade_idx].tip_vortex_interaction[i_blade_idx].interaction_pts.clear();
			// 	} 
			// }
			calculate_BWI_points(wake, blade_state, rotor_idx, blade_idx, blade, normalVec, iteration);
			// writeln("1. bladeElement, after iteration:", iteration);
		}
	}
}

/++
 +	With a given rotor angual velocity and angular acceleration, compute the lift, torque, power of the rotor.
 +	This is intended to by wrapped in some sort of trim algo.
 +/
 //extern (C++) void compute_rotor_properties(RG, RS, RIS, AS, I, W)      (auto ref RG rotor, auto ref RS rotor_state, auto ref RIS rotor_input, auto ref AS ac_state, I inflow, auto ref W wake, double C_Ti,double C_Qi, double time, double dt, size_t rotor_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
void compute_rotor_properties(RG, RS, RIS, AS, WIS, WG, W)(auto ref RG rotor, auto ref RS rotor_state, auto ref RIS rotor_input, auto ref AS ac_state,  auto ref WIS wing_input_states, auto ref WG wings, auto ref W wake, double C_Ti,double C_Qi, size_t iteration, double dt, size_t rotor_idx, immutable Atmosphere atmo, bool trackBWIevents, bool converged)
	if(is_rotor_geometry!RG && is_rotor_input_state!RIS && is_rotor_state!RS && is_aircraft_state!AS && is_wake!W)
{
	version(LDC) pragma(inline, true);
	version(GNU) pragma(inline, true);

	double C_T = 0;
	rotor_state.C_Q = 0.0;
	rotor_state.C_Mx = 0.0;
	rotor_state.C_My = 0.0;

	import std.math : cos, sin, abs;
	import std.stdio : writeln;

	//debug writeln("wing geometry frame: ", wings[0].frame);
	//debug writeln("wing geometry frame: ", wings[0].frame.name);

	foreach(blade_idx; 0..rotor.blades.length) {
		rotor_state.blade_states[blade_idx].azimuth = rotor_input.azimuth + rotor.blades[blade_idx].azimuth_offset;
		// Nitya: blade azimuth calculated here! 
	}

	static if(isPointer!RS) {
		auto dynWake = DynamicInflowWake!(PointerTarget!RS)(ac_state.rotor_states.data);
	} else {
		auto dynWake = DynamicInflowWake!(RS)(ac_state.rotor_states);
	}
	

	Chunk[] backup_CT = new Chunk[rotor.blades[0].chunks.length];
	//writeln("calculating blade properties");
	foreach(blade_idx; 0..rotor.blades.length) {
		//writeln("blade_idx = ",blade_idx);
		// if(iteration > 0) {
		// 	//debug writeln("1. iteration:", iteration);
		// 	//writeln("\n blade properites for blade ", blade_idx);
		// 	rotor.blades[blade_idx].compute_blade_properties(
		// 		rotor_state.blade_states[blade_idx],
		// 		rotor,
		// 		rotor_input,
		// 		rotor_state,
		// 		ac_state,
		// 		dynWake,
		// 		dt,
		// 		rotor_idx,
		// 		blade_idx,
		// 		atmo,
		// 		iteration,
		// 		trackBWIevents,
		// 		converged
		// 	);
		// 	//writeln("blade state calculation done: dynamic inflow wake \n");

		// 	auto blade_frame_forces = Vec4(0, 0, rotor_state.blade_states[blade_idx].C_T, 0);
		// 	auto blade_frame_moments = Vec4(0.0, rotor_state.blade_states[blade_idx].C_My, rotor_state.blade_states[blade_idx].C_Mz, 0.0);
			
		// 	auto global_frame_forces = rotor.blades[blade_idx].frame.global_matrix*blade_frame_forces; //back corrected!!
		// 	auto rotor_frame_forces = rotor.frame.parent.inverse_global_matrix*global_frame_forces; // back Corrected!!

		// 	auto global_frame_moments = rotor.blades[blade_idx].frame.global_matrix*blade_frame_moments; //back corrected!!
		// 	auto rotor_frame_moments = rotor.frame.parent.inverse_global_matrix*global_frame_moments; //back Corrected!!

		// 	C_T += rotor_frame_forces[2];
		// 	rotor_state.C_Q += rotor_frame_moments[2];

			
		// 	rotor_state.C_Mx += rotor_frame_moments[0];
		// 	rotor_state.C_My += rotor_frame_moments[1];
		// }

		// foreach(chunk_idx, ref blade_chunk; rotor_state.blade_states[blade_idx].chunks) {
		// 	backup_CT[chunk_idx][] = blade_chunk.dC_T[];
		// 	blade_chunk.dynamic_u_p[] = blade_chunk.u_p[];
		// 	blade_chunk.dynamic_dC_Db_induced[] = blade_chunk.dC_Db_induced[];
		// 	blade_chunk.dynamic_dC_Db_profile[] = blade_chunk.dC_Db_profile[];
		// 	blade_chunk.aoa_eff[] = blade_chunk.aoa[];
		// }
		//debug writeln("2. iteration:", iteration);
		//debug writeln("blade_idx:", blade_idx, "rotor_idx:", rotor_idx);
		//writeln("\n blade properites for blade ", blade_idx);
		rotor.blades[blade_idx].compute_blade_properties(
			rotor_state.blade_states[blade_idx],
			rotor,
			rotor_input,
			rotor_state,
			ac_state,
			wake,
			dt,
			rotor_idx,
			blade_idx,
			atmo, 
			iteration,
			trackBWIevents,
			converged
		);
		//writeln("blade state calculation done wake \n");

		// foreach(chunk_idx, ref blade_chunk; rotor_state.blade_states[blade_idx].chunks) {
		// 	blade_chunk.dC_T[] = backup_CT[chunk_idx][];
		// }

		// if(iteration == 0) {
			// The blade loads are components along the aerodynamic frame's
			// axes (see aerodynamic_frame), so they are taken to the hub
			// through it rather than through the blade frame: a rotation of
			// the blade frame about its span, which theta already accounts
			// for, would otherwise tilt the thrust moment into the torque.
			immutable AerodynamicFrame aero_frame = aerodynamic_frame(rotor.blades[blade_idx].frame.global_matrix, rotor.blades[blade_idx].frame.inverse_global_matrix, rotor.frame.global_matrix);

			auto blade_frame_forces = Vec4(0, 0, rotor_state.blade_states[blade_idx].C_T, 0);
			auto blade_frame_moments = Vec4(0.0, rotor_state.blade_states[blade_idx].C_My, rotor_state.blade_states[blade_idx].C_Mz, 0.0);
			
			auto global_frame_forces = aero_frame.to_global*blade_frame_forces; //back corrected!!
			auto rotor_frame_forces = rotor.frame.parent.inverse_global_matrix*global_frame_forces; //back corrected!!

			auto global_frame_moments = aero_frame.to_global*blade_frame_moments; //corrected!!
			auto rotor_frame_moments = rotor.frame.parent.inverse_global_matrix*global_frame_moments; //corrected!!

			C_T += rotor_frame_forces[2];
			rotor_state.C_Q += rotor_frame_moments[2];

			rotor_state.C_Mx += rotor_frame_moments[0];
			rotor_state.C_My += rotor_frame_moments[1];
		// }
	}

	rotor_state.C_T = C_T;

	//writeln("rotor_C_T = ", rotor_state.C_T);
}

void print_frame(F)(F frame, int depth = 0) {
	import std.stdio : writeln;
	import std.range : repeat;

	string indent = "\t".repeat(depth).join;
	writeln(indent, " ", frame.name);
	writeln(indent, " ", "local_matrix", ": ", frame.local_matrix);
	writeln(indent, " ", "global_matrix", ": ", frame.global_matrix);
	writeln(indent, " ", "inv_global_matrix", ": ", frame.inverse_global_matrix);

	foreach(ref child; frame.children) {
		print_frame(child, depth + 1);
	}
}

//void step(I, ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, I[] inflows, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
void step(ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, ref AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
	
	import opencopter.config : chunk_size;

	import std.conv : to;
	import std.math : PI, cos, sin;
	import std.numeric : findRoot;
	import std.stdio : writeln;

	//GC.collect();
	
	aircraft.root_frame.update(Mat4.identity);
	debug aircraft.root_frame.print_frame;

	foreach(rotor_idx; 0..aircraft.rotors.length) {

		auto rotor_local_freestream = aircraft.rotors[rotor_idx].frame.parent.inverse_global_matrix * ac_state.freestream;  //back corrected!!
		
		ac_state.rotor_states[rotor_idx].advance_ratio = abs(rotor_local_freestream[0])/abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity*aircraft.rotors[rotor_idx].radius);
		ac_state.rotor_states[rotor_idx].axial_advance_ratio = rotor_local_freestream[2]/abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity*aircraft.rotors[rotor_idx].radius);
		
		foreach(blade_idx, ref blade; aircraft.rotors[rotor_idx].blades) {
			//writeln("blade_idx = ", blade_idx);
			auto local_blade_pos = Vector!(4, Chunk)(0);
			
			foreach(chunk_idx, ref state_chunk; ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks) {

				immutable Chunk adjusted_r = blade.chunks[chunk_idx].r[] - blade.r_c;
				local_blade_pos[0][] = adjusted_r[]*aircraft.rotors[rotor_idx].radius;
				local_blade_pos[1][] = blade.chunks[chunk_idx].xi[]*aircraft.rotors[rotor_idx].radius;
				local_blade_pos[2][] = 0;
				local_blade_pos[3][] = 1;

				//writeln("local_blade_pos: x = ", local_blade_pos[0][], " y = ", local_blade_pos[1][], " z = ", local_blade_pos[2][]);

				//auto blade_pos_in_rotor_coordinate = blade.frame.local_matrix * local_blade_pos; // back corrected!!   //Just check if this part is still correct!!!???
				//auto global_blade_pos = blade.frame.parent.global_matrix * blade_pos_in_rotor_coordinate; //back corrected!!
				auto global_blade_pos = blade.frame.global_matrix * local_blade_pos;
 
				state_chunk.x[] = global_blade_pos[0][];
				state_chunk.y[] = global_blade_pos[1][];
				state_chunk.z[] = global_blade_pos[2][];

				//writeln("global_blade_pos: x = ", state_chunk.x[], " y = ", state_chunk.y[], " z = ", state_chunk.z[]);
			}
		}
	}
	//writeln("calculating rotor properties");
	foreach(rotor_idx; 0..aircraft.rotors.length) {
		//writeln("rotor properties for rotor ", rotor_idx);
		aircraft.rotors[rotor_idx].compute_rotor_properties(
			ac_state.rotor_states[rotor_idx],
			ac_input_state.rotor_inputs[rotor_idx],
			ac_state,
			ac_input_state.wing_inputs,
			aircraft.wings,
			wake_history[0],
			ac_state.rotor_states[rotor_idx].C_T,
			ac_state.rotor_states[rotor_idx].C_Q,
			iteration,
			dt,
			rotor_idx,
			atmo,
			trackBWIevents,
			converged
		);
	}
	
	// Nitya: HOW?? - you can call a function by referencing first argument in the function too!
	//aircraft.update_wake(ac_state, ac_input_state, wake_history, inflows, atmo, iteration, dt);
	aircraft.update_wake(ac_state, ac_input_state, wake_history, atmo, iteration, dt);
	
	debug writeln("aircraft wake updated");
	auto ac_forces = Vec4(0.0);
	//foreach(rotor_idx; 0..aircraft.rotors.length) {
	foreach(rotor_idx, ref rotor_state ; ac_state.rotor_states) {
		//inflows[rotor_idx].update(ac_state.rotor_states[rotor_idx].C_T, ac_input_state.rotor_inputs[rotor_idx], ac_state.rotor_states[rotor_idx], ac_state.rotor_states[rotor_idx].advance_ratio, ac_state.rotor_states[rotor_idx].axial_advance_ratio, &ac_state, dt);
		static if(AC == ArrayContainer.none) {
			rotor_state.inflow_model.update(ac_state, wake_history[0], dt);
		} else {
			rotor_state.inflow_model.update(ac_state, *wake_history[0], dt);
		}
		
		foreach(blade_idx, ref blade; aircraft.rotors[rotor_idx].blades) {
			foreach(chunk_idx, ref state_chunk; ac_state.rotor_states[rotor_idx].blade_states[blade_idx].chunks) {
				state_chunk.x_old[] = state_chunk.x[];
				state_chunk.y_old[] = state_chunk.y[];
				state_chunk.z_old[] = state_chunk.z[];
			}
		}

		auto rotor_forces = Vec4(0.0);

		rotor_forces[2] = rotor_state.C_T*atmo.density*PI*aircraft.rotors[rotor_idx].radius^^4.0*abs(ac_input_state.rotor_inputs[rotor_idx].angular_velocity)^^2.0;

		auto global_rotor_forces = aircraft.rotors[rotor_idx].frame.global_matrix*rotor_forces; //back corrected!!
		ac_forces += aircraft.root_frame.inverse_global_matrix * global_rotor_forces;
	}

	// debug writeln("\n rotor properties computed");
	// aircraft.update_wake(ac_state, ac_input_state, wake_history, atmo, iteration, dt);


	
	// foreach(r_idx, ref rotor_state ; ac_state.rotor_states) {
	// 	rotor_state.inflow_model.update(ac_state, dt);

	// 	auto rotor_forces = Vec4(0.0);

	// 	rotor_forces[2] = rotor_state.C_T*atmo.density*PI*aircraft.rotors[r_idx].radius^^4.0*abs(ac_input_state.rotor_inputs[r_idx].angular_velocity)^^2.0;

	// 	auto global_rotor_forces = aircraft.rotors[r_idx].frame.global_matrix*rotor_forces;
	// 	ac_forces += aircraft.root_frame.global_matrix.inverse.get * global_rotor_forces;
	// }
	debug writeln("\n rotor inflows updated");
	ac_state.forces = ac_forces;

	foreach(ref wing_state ; ac_state.wing_states) {
		static if(AC == ArrayContainer.none) {
			wing_state.inflow_model.update(ac_state, wake_history[0], dt);
		} else {
			wing_state.inflow_model.update(ac_state, *wake_history[0], dt);
		}
		
	}
	debug writeln("\n wing inflows updated");
}

unittest {
	// Section kinematics and forces through reverse flow: u_t from -0.3 to
	// 0.3 with u_t = 0 exactly, a finite perpendicular velocity of either
	// sign, and flap rates of either sign and zero.
	immutable double theta = 0.15;
	foreach(up_air; [0.05, -0.05]) {
		foreach(flap; [0.02, 0.0, -0.02]) {
			double last_T = double.nan, last_D = double.nan;
			double scale = 0;
			double largest_jump = 0;
			foreach(step; 0..601) {
				immutable double ut = -0.3 + 0.001*step;
				Chunk u_t = ut, u_p_air = up_air, fl = flap, th = theta;
				immutable kin = section_kinematics(u_p_air, u_t, th, fl);
				foreach(k; 0..chunk_size) {
					assert(isFinite(kin.inflow_angle[k]) && isFinite(kin.aoa[k]));
					assert(abs(kin.aoa[k]) <= PI);
					// The angle is theta - atan2(u_p, u_t) modulo a full turn.
					assert(abs(wrap_angle(kin.aoa[k] - (theta - atan2(up_air + flap, ut)))) < 1.0e-14);
					assert(kin.u_p[k] == up_air + flap);
				}
				Chunk cl, cd, chord = 0.06;
				foreach(k; 0..chunk_size) {
					cl[k] = 1.2*sin(2.0*kin.aoa[k]);
					cd[k] = 0.02 + (1.0 - cos(2.0*kin.aoa[k]));
				}
				immutable f = section_forces(kin.u_p, u_t, cl, cd, chord, th, kin.aoa);
				assert(isFinite(f.dC_T[0]) && isFinite(f.dC_Db[0]));
				scale = fmax(scale, fmax(abs(f.dC_T[0]), abs(f.dC_Db[0])));
				if(step > 0) largest_jump = fmax(largest_jump, fmax(abs(f.dC_T[0] - last_T), abs(f.dC_Db[0] - last_D)));
				last_T = f.dC_T[0];
				last_D = f.dC_Db[0];
			}
			// Loads are continuous through u_t = 0: no step larger than a few
			// percent of the load range for a 0.001 change in u_t.
			assert(largest_jump < 0.05*scale);
		}
	}

	// Small-angle limit in forward flight: the classical
	// theta - u_p/u_t - r beta_dot/(Omega u_t), to second order.
	{
		Chunk u_t = 0.7, u_p_air = 0.01, fl = 0.005, th = 0.1;
		immutable kin = section_kinematics(u_p_air, u_t, th, fl);
		assert(abs(kin.aoa[0] - (0.1 - 0.015/0.7)) < 2.0e-5);
		// The flapping term has the sign of the old plunging correction.
		Chunk no_flap = 0.0;
		immutable kin0 = section_kinematics(u_p_air, u_t, th, no_flap);
		assert(kin.aoa[0] < kin0.aoa[0]);
	}

	// Zero relative speed: zero inflow angle, the pitch as the angle, no load.
	{
		Chunk zero = 0.0, th = 0.1, chord = 0.06, cl = 1.0, cd = 0.1;
		immutable kin = section_kinematics(zero, zero, th, zero);
		assert(kin.inflow_angle[0] == 0.0 && kin.aoa[0] == 0.1);
		immutable f = section_forces(kin.u_p, zero, cl, cd, chord, th, kin.aoa);
		assert(f.dC_T[0] == 0.0 && f.dC_Db[0] == 0.0);
	}
}
