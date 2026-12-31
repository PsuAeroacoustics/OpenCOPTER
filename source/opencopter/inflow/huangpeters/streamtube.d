module opencopter.inflow.huangpeters.streamtube;

/++
 +	The Huang-Peters field below a hovering rotor, carried into the
 +	streamtube that the rotor's own tip vortices bound.
 +
 +	The model's field below the disk is that of linear theory: the wake is a
 +	cylinder of the disk's radius, and its axial velocity doubles from the
 +	disk to the far wake with no contraction. The real slipstream contracts,
 +	and a rotor's flux stays inside its own tip-vortex helix. The map reads
 +	the tube's radius R(z) from where the rotor's tip vortices are, and puts
 +	the field into it at each depth z:
 +
 +	- Inside the tube the axial velocity is the azimuthal mean of the model's,
 +	  at the radius r/R times peak_radius, times flux_scale, which keeps the
 +	  flux through the tube, of the axial through-flow and the induced
 +	  velocity, that through the disk. The profile outboard of its
 +	  peak is the vortex sheet that rolls up into the tip vortex within a
 +	  fraction of a revolution, so below roll_up_depth the part inboard of the
 +	  peak fills the tube, and the jet is about flat out to the vortex.
 +	- Outside the tube, the mean of the model's field as far outside the
 +	  cylinder, past the edge's half width. Beyond the table of means it falls
 +	  off as the pressure of the net thrust, a dipole, which this field is.
 +	- Across edge_width, a fraction of R(z), on either side of it the two blend, so that a tip
 +	  vortex on the edge moves at about the mean of the jet and the still air
 +	  outside it.
 +
 +	From the disk down the axial field is the map's, an azimuthal mean.
 +	Above the disk it blends back into the model's own over roll_up_depth,
 +	so the field stays continuous. The tip vortices leave the blades at the
 +	disk, and a concentrated vortex is not carried down by the harmonics of
 +	the model's field there, the pressure field of the loading under each
 +	blade: with them, a Caradonna-Tung tip vortex descends 0.070 R in the
 +	first 60 deg (measured 0.016 R), and without them 0.024 R. The in-plane
 +	components, when the wake is convected with them, leave the same
 +	harmonics out, as the field would not conserve mass with them in one
 +	part only: they are those of the steady loads, scaled as their axial
 +	velocity is, which keeps the direction of the streamlines.
 +
 +	The map gives no contraction of its own: the tube contracts only as fast
 +	as the in-plane velocities move the tip vortices inward. With the model's
 +	in-plane field that is slower than in experiment (Harrington's rotor:
 +	0.92 R a revolution below the disk, Landgrebe's 0.84 R), so a lightly
 +	loaded rotor's wake stays too wide, and its induced power too high.
 +
 +	The tube is centred on the disk's axis and the mean is taken around it, so
 +	the map is for hover, climb and slow descent. It fades out between
 +	full_skew and no_skew of wake skew, where a skewed wake's axis has moved
 +	off the disk's by about as much as the wake contracts in the first radius
 +	below it, and in fast axial flow between full_climb and no_climb times
 +	the mean inflow (see climb_weight).
 +/

import opencopter.config;
import opencopter.inflow.huangpeters;
import opencopter.inflow.huangpeters.system;
import opencopter.inflow.huangpeters.velocities;
import opencopter.math;
import opencopter.memory;

import numd.linearalgebra.matrix;

import std.math;

struct StreamtubeMap {
	enum size_t depths = 80;           /// Depths of the tables,
	enum double depth_step = 0.05;     /// this far apart, in radii, to 3.95 R.
	enum size_t radii = 24;            /// Radii of the mean-profile table,
	enum double radius_step = 0.07;    /// this far apart, to 1.61 R.
	enum size_t azimuths = 12;         /// Azimuths in each mean.
	enum double edge_width = 0.1;      /// Half width of the tube's edge, over R.
	enum double roll_up_depth = 0.1;   /// In radii; see the module comment.
	enum double far_depth = 2.0;       /// Where the profile's peak is read, in radii.
	enum double relaxation = 0.02;     /// Of R(z) towards the vortices', each step.
	enum size_t table_interval = 10;   /// Steps between rebuilds of the mean table.
	enum double min_radius = 0.5;      /// Limits on R(z), over the rotor's radius.
	enum double max_radius = 1.05;     /// ditto
	enum double min_flux_scale = 0.3;  /// Limits on flux_scale.
	enum double max_flux_scale = 2.0;  /// ditto
	enum double full_skew = 5.0*PI/180.0; /// The map is all there at this skew,
	enum double no_skew = 15.0*PI/180.0;  /// and gone at this one.
	enum double full_climb = 2.0;      /// The map is all there up to this axial through-flow, over the mean inflow,
	enum double no_climb = 5.0;        /// and gone at this one.

	double[depths] tube_radius = 1.0;  /// R(z), over the rotor's radius.
	double[depths] peak_radius = 1.0;  /// The radius in the model's field that maps to the edge.
	double[depths] flux_scale = 1.0;
	private enum double[depths] no_flow = 0.0;
	double[depths][radii] mean_axial = no_flow; /// Azimuthal mean of the model's axial velocity, in tip speeds.
	double peak = 1.0;                 /// The radius of the far wake's peak velocity.

	/// How much of the map is used, from the wake skew.
	double weight = 0.0;
	/// The rotor's tip vortices have made a revolution: the tube can be read.
	bool ready = false;
	private double age = 0.0;
	private size_t steps = 0;

	/// The weight of the map at wake skew chi; zero in up-flow.
	static double skew_weight(double chi, bool up_flow) {
		if(up_flow) return 0.0;
		return fmin(1.0, fmax(0.0, (no_skew - chi)/(no_skew - full_skew)));
	}

	/++
	 +	The weight of the map at an axial through-flow climb (the freestream's
	 +	and the other rotors', in tip speeds, positive down through the disk)
	 +	and mean inflow lambda. In fast axial flow the slipstream hardly
	 +	contracts, (R_far/R)^2 = (c + 1)/(c + 2) at c = climb/lambda (0.87 R at
	 +	c = 2, 0.93 R at 5), so the model's own field is nearly right, while
	 +	continuity makes the map's flux scale sensitive to the tube's radius:
	 +	at c = 10 an error of 1% in R changes it by about 25%.
	 +/
	static double climb_weight(double climb, double lambda) {
		if(!(lambda > 0)) return climb > 0 ? 0.0 : 1.0;
		immutable double c = climb/lambda;
		return fmin(1.0, fmax(0.0, (no_climb - c)/(no_climb - full_climb)));
	}

	/// Linear interpolation of a depth table at depth z (radii); its end
	/// values beyond it.
	static double at_depth(const ref double[depths] table, double z) {
		if(!(z > 0)) return table[0];
		immutable double q = z/depth_step;
		if(q >= depths - 1) return table[$ - 1];
		immutable size_t i = cast(size_t)q;
		return table[i] + (q - i)*(table[i + 1] - table[i]);
	}

	/// The mean axial velocity at radius r and depth z, from the table, and
	/// beyond its last radius that of a dipole at the disk, z/(r^2 + z^2)^(3/2).
	double mean_at(double r, double z) const {
		enum double last = (radii - 1)*radius_step;
		if(r > last) return at_depth(mean_axial[radii - 1], z)*((last*last + z*z)/(r*r + z*z))^^1.5;
		immutable double q = fmin(fmax(r, 0.0)/radius_step, radii - 1.0);
		immutable size_t j = q < radii - 1 ? cast(size_t)q : radii - 2;
		return at_depth(mean_axial[j], z)*(1.0 - (q - j)) + at_depth(mean_axial[j + 1], z)*(q - j);
	}

	/// The mapped axial velocity at radius r and depth z (both over the
	/// rotor's radius; above the disk, as at it), in tip speeds.
	double mapped_axial(double r, double z) const {
		immutable double R = at_depth(tube_radius, z);
		immutable double x = r/R;
		immutable double w = fmin(1.0, fmax(0.0, (x - 1.0 + edge_width)/(2.0*edge_width)));
		immutable double inside = at_depth(flux_scale, z)*mean_at(at_depth(peak_radius, z)*fmin(x, 1.0), z);
		immutable double outside = mean_at(1.0 + edge_width + fmax(0.0, r - R), z);
		return (1.0 - w)*inside + w*outside;
	}

	/// How much of the map is used at depth z, against the model's own field.
	double blend(double z) const {
		if(!ready || !isFinite(z)) return 0.0;
		return weight*fmin(1.0, fmax(0.0, 1.0 + z/roll_up_depth));
	}

	/++
	 +	Advance the map one step of d_psi radians: read R(z) from the tip
	 +	vortices of wake, which are this model's rotor's, and every
	 +	table_interval steps rebuild the mean table.
	 +/
	void update(ArrayContainer AC, W)(HuangPetersInflowT!AC infl, auto ref W wake, double d_psi) {
		weight = skew_weight(infl.chi, infl.up_flow)*climb_weight(infl.axial_advance_ratio, infl.average_inflow);
		if(weight == 0.0) return;
		age += d_psi;
		// The tube is read only once the tip vortices reach below the disk.
		if(age < 2.0*PI) return;

		if(read_tube(infl, wake) && (steps % table_interval == 0 || !ready)) {
			build_tables(infl);
			ready = true;
		}
		steps++;
	}

	/// Relax R(z) towards the mean over the blades of their tip vortices'
	/// radius at each depth. False if no vortex reached below the disk. Where
	/// a blade's outboard sheet is several filaments, its centre is followed.
	private bool read_tube(ArrayContainer AC, W)(HuangPetersInflowT!AC infl, auto ref W wake) {
		immutable double R_rotor = infl.rotor.radius;
		double[depths] sum = 0;
		size_t blades = 0;
		foreach(blade_idx, ref filament; wake.tip_vortices) {
			auto others = wake.inboard_trailers[blade_idx].trailing_filaments;
			immutable size_t first_sheet = others.length - wake.inboard_trailers[blade_idx].num_sheet;
			double[depths] path;
			double z_prev = -1, r_prev = 1;
			size_t k = 0;
			bool started = false;
			points: foreach(chunk_idx, ref chunk; filament.chunks) {
				auto p = Vector!(4, Chunk)(1);
				p[0][] = chunk.x[];
				p[1][] = chunk.y[];
				p[2][] = chunk.z[];
				if(first_sheet < others.length) foreach(e; 0..chunk_size) {
					double weight = abs(chunk.gamma[e]);
					if(!(weight > 0)) continue;
					double x = weight*chunk.x[e], y = weight*chunk.y[e], z = weight*chunk.z[e];
					foreach(other; first_sheet..others.length) {
						auto other_chunks = others[other].chunks;
						immutable double w = abs(other_chunks[chunk_idx].gamma[e]);
						if(!(w > 0) || !isFinite(other_chunks[chunk_idx].x[e])) continue;
						x += w*other_chunks[chunk_idx].x[e];
						y += w*other_chunks[chunk_idx].y[e];
						z += w*other_chunks[chunk_idx].z[e];
						weight += w;
					}
					p[0][e] = x/weight;
					p[1][e] = y/weight;
					p[2][e] = z/weight;
				}
				immutable q = infl.local_frame.inverse_global_matrix*p;
				foreach(e; 0..chunk_size) {
					immutable double z = q[2][e]/R_rotor;
					immutable double r = sqrt(q[0][e]*q[0][e] + q[1][e]*q[1][e])/R_rotor;
					// Points not yet released, or the end of the filament.
					if(!isFinite(z) || !isFinite(r) || r < 0.3 || z > depths*depth_step) break points;
					if(!started) {
						if(z < 0) continue;
						path[0] = r;
						k = 1;
						z_prev = z;
						r_prev = r;
						started = true;
						continue;
					}
					// The path rises only where a vortex is pushed back up
					// for a moment; the tube follows its lowest point so far.
					if(z <= z_prev) continue;
					while(k < depths && k*depth_step <= z) {
						path[k] = k*depth_step <= z_prev ? r_prev : r_prev + (r - r_prev)*(k*depth_step - z_prev)/(z - z_prev);
						k++;
					}
					z_prev = z;
					r_prev = r;
					if(k >= depths) break points;
				}
			}
			if(!started) continue;
			immutable double last = k > 0 ? path[k - 1] : r_prev;
			foreach(j; k..depths) path[j] = last;
			sum[] += path[];
			blades++;
		}
		if(blades == 0) return false;
		foreach(k; 0..depths) {
			immutable double target = fmin(max_radius, fmax(min_radius, sum[k]/blades));
			tube_radius[k] += (ready ? relaxation : 1.0)*(target - tube_radius[k]);
		}
		return true;
	}

	/// The azimuthal means of the model's axial velocity, the far wake's
	/// peak, and the radius and flux scales at each depth.
	package void build_tables(ArrayContainer AC)(HuangPetersInflowT!AC infl) {
		static assert(depths % chunk_size == 0);
		foreach(j; 0..radii) {
			immutable double r = fmax(0.01, j*radius_step);
			foreach(k0; 0..depths/chunk_size) {
				Chunk z_c;
				foreach(e; 0..chunk_size) {
					// Just below the disk at the first depth.
					z_c[e] = fmax(1.0e-4, (k0*chunk_size + e)*depth_step);
				}
				immutable Chunk z = z_c[];
				Chunk mean = 0;
				foreach(i; 0..azimuths) {
					immutable double psi = 2.0*PI*i/azimuths;
					Chunk x_c = r*cos(psi), y_c = r*sin(psi);
					immutable Chunk x = x_c[], y = y_c[];
					immutable Chunk v = inflow_at_impl(infl, x, y, z)[];
					mean[] += v[]/azimuths;
				}
				foreach(e; 0..chunk_size) mean_axial[j][k0*chunk_size + e] = mean[e];
			}
		}

		// The peak of the far wake's profile: where the bound circulation
		// peaks, and the sheet outboard of it rolls up into the tip vortex.
		double best = -double.infinity;
		foreach(i; 0..81) {
			immutable double r = 0.2 + 0.01*i;
			immutable double v = mean_at(r, far_depth);
			if(v > best) {
				best = v;
				peak = r;
			}
		}

		// The through-flow from outside the model: the freestream's axial
		// component and the other rotors'.
		immutable double climb = infl.axial_advance_ratio;
		enum n = 50;
		double disk_flux = climb;
		foreach(i; 0..2*n) {
			immutable double r = (i + 0.5)/(2*n);
			disk_flux += 2.0*r*mean_at(r, 0.0)/(2*n);
		}
		foreach(k; 0..depths) {
			immutable double z = k*depth_step;
			peak_radius[k] = 1.0 + (peak - 1.0)*fmin(1.0, z/roll_up_depth);
			double flux = 0;
			foreach(i; 0..n) {
				immutable double x = (i + 0.5)/n;
				flux += 2.0*x*mean_at(peak_radius[k]*x, z)/n;
			}
			// Continuity: the flux through the tube, of the through-flow and
			// the mapped induced velocity, is that through the disk.
			immutable double scale = flux > 0 ? (disk_flux/(tube_radius[k]*tube_radius[k]) - climb)/flux : 1.0;
			flux_scale[k] = fmin(max_flux_scale, fmax(min_flux_scale, scale));
		}
	}
}

unittest {
	// No tube, no map: skew weights and the blend.
	StreamtubeMap map;
	assert(StreamtubeMap.skew_weight(0.0, false) == 1.0);
	assert(StreamtubeMap.skew_weight(10.0*PI/180.0, false).isClose(0.5));
	assert(StreamtubeMap.skew_weight(20.0*PI/180.0, false) == 0.0);
	assert(StreamtubeMap.skew_weight(0.0, true) == 0.0);
	assert(StreamtubeMap.climb_weight(0.0, 0.05) == 1.0);
	assert(StreamtubeMap.climb_weight(0.1, 0.05) == 1.0);
	assert(StreamtubeMap.climb_weight(0.175, 0.05).isClose(0.5));
	assert(StreamtubeMap.climb_weight(0.3, 0.05) == 0.0);
	assert(StreamtubeMap.climb_weight(-0.01, 0.05) == 1.0);
	assert(map.blend(1.0) == 0.0);
	map.ready = true;
	map.weight = 1.0;
	assert(map.blend(-0.2) == 0.0);
	assert(map.blend(-0.05).isClose(0.5));
	assert(map.blend(0.0) == 1.0);
	assert(map.blend(1.0) == 1.0);
}

unittest {
	// A uniform jet in a tube of radius 0.75: flat inside, and the edge at
	// the mean of the jet and the still air outside it.
	StreamtubeMap map;
	foreach(j; 0..StreamtubeMap.radii) {
		immutable double r = j*StreamtubeMap.radius_step;
		map.mean_axial[j][] = r < 1.0 ? 0.05 : 0.0;
	}
	map.tube_radius[] = 0.75;
	// Inboard of the table's step from the jet to still air at r = 1.
	map.peak_radius[] = 0.9;
	map.flux_scale[] = 1.0;
	assert(map.mapped_axial(0.3, 1.0).isClose(0.05));
	assert(map.mapped_axial(0.75, 1.0).isClose(0.025));
	assert(map.mapped_axial(1.2, 1.0) == 0.0);
	assert(StreamtubeMap.at_depth(map.tube_radius, 10.0) == 0.75);
}

unittest {
	// Beyond the table the mean goes on as a dipole's: continuous, exact for a
	// dipole, and small far away.
	StreamtubeMap map;
	enum double last = (StreamtubeMap.radii - 1)*StreamtubeMap.radius_step;
	foreach(j; 0..StreamtubeMap.radii) foreach(k; 0..StreamtubeMap.depths) {
		immutable double r = j*StreamtubeMap.radius_step, z = k*StreamtubeMap.depth_step;
		map.mean_axial[j][k] = z > 0 ? z/(r*r + z*z)^^1.5 : 0.0;
	}
	assert(map.mean_at(last, 0.5).isClose(map.mean_at(last + 1.0e-9, 0.5), 1.0e-6));
	foreach(r; [1.7, 3.0, 30.0]) assert(map.mean_at(r, 0.5).isClose(0.5/(r*r + 0.25)^^1.5, 1.0e-9));
}
