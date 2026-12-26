/++
 +	Compressibility corrections for airfoil models.
 +
 +	Two corrections, applied by wrapping any AirfoilModel in a
 +	CompressibleAirfoil:
 +
 +	$(UL
 +		$(LI Prandtl-Glauert scaling of lift from the Mach number the data was
 +			produced at to the section's Mach number. It is a linear-regime
 +			result, so it is tapered out over a few degrees past stall rather than
 +			applied to separated lift, where it would wrongly inflate cl_max,
 +			and it is subcritical theory, so the Mach number it sees is held
 +			at the drag-divergence Mach number M_dd(alpha) below (the
 +			standard constants when drag divergence is off).)
 +		$(LI A compressible drag-divergence increment,
 +			dcd = k_dd (M_eff - M_dd)^3 above divergence, with
 +			M_dd = m_dd0 - k_alpha |alpha - alpha_0| (floored) and
 +			M_eff = M - tip_relief_dmach. Tip relief enters the drag channel only;
 +			the lift correction keeps the true Mach number.)
 +	)
 +
 +	Both are inactive unless asked for, so a model that is not wrapped, or is
 +	wrapped with default options, behaves exactly as before.
 +/
module opencopter.airfoilmodels.compressibility;

import opencopter.airfoilmodels;
import opencopter.config : chunk_size;
import opencopter.memory;
import opencopter.math.trigonometry : wrap_angle;

import std.exception : enforce;
import std.math;

/++
 +	Prandtl-Glauert factor beta = sqrt(1 - M^2) for a subsonic Mach number.
 +
 +	Returns 1 (no correction) for zero, non-finite and sonic or supersonic
 +	input, and floors 1 - M^2 at 1e-6.
 +/
double prandtl_glauert_beta(double mach) @nogc nothrow pure @safe {
	immutable mach_abs = abs(mach);
	if(!isFinite(mach_abs) || mach_abs <= 0.0 || mach_abs >= 1.0) {
		return 1.0;
	}
	immutable one_minus = 1.0 - mach_abs*mach_abs;
	return sqrt(one_minus > 1.0e-6 ? one_minus : 1.0e-6);
}

/++
 +	Settings for the Prandtl-Glauert lift correction.
 +/
struct PrandtlGlauertOptions {
	/// Apply the correction at all.
	bool enabled = true;

	/// Mach number the wrapped model's data was produced at. Zero for XFOIL
	/// and NeuralFoil output, which are incompressible.
	double reference_mach = 0.0;

	/// Width in degrees, past each stall angle, over which the correction is
	/// tapered to nothing.
	double stall_taper_deg = 5.0;

	/// Positive and negative stall angles in degrees. NaN (the default) means
	/// "find them": the wrapped model is scanned over +-30 degrees at the
	/// reference Mach number for its maximum and minimum lift.
	double stall_pos_deg = double.nan;
	/// ditto
	double stall_neg_deg = double.nan;
}

/++
 +	Compressible drag-divergence model, layered on an incompressible polar.
 +
 +	The standard constants are fitted to rotor profile-power data rather
 +	than a textbook: m_dd0 = 0.76, k_dd = 30 and a tip-relief decrement of
 +	0.08 from the zero-lift profile-power rise OVERFLOW-2 computed for the H-34
 +	rotor (NASA/CR-2008-215370, appendix 11.13), and k_alpha = 1.35 from
 +	Carpenter's lifting hover at a tip Mach number of 0.70. Those constants are
 +	`CompressibleDragModel.standard`. The default-constructed model is
 +	inactive.
 +/
struct CompressibleDragModel {
	/// Zero-lift 2D drag-divergence Mach number; zero disables the model.
	double m_dd0 = 0.0;
	/// Divergence-Mach reduction per radian of |alpha - alpha_0|.
	double k_alpha = 0.0;
	/// Cubic drag-rise coefficient.
	double k_dd = 0.0;
	/// Lower clamp on M_dd, so large (reverse-flow) angles stay benign.
	double m_dd_floor = 0.3;

	/// Constants calibrated against rotor profile-power data. Pair them with
	/// TipRelief.standard on the blade.
	enum CompressibleDragModel standard = CompressibleDragModel(0.76, 1.35, 30.0, 0.3);

	/// True when the model is configured to act.
	bool active() const @nogc nothrow pure @safe {
		return m_dd0 > 0.0 && k_dd > 0.0;
	}

	/++
	 +	Drag-divergence Mach number at an angle of attack: m_dd0 reduced by
	 +	k_alpha per radian of |alpha - alpha_0|, not below m_dd_floor.
	 +/
	double divergence_mach(double alpha, double alpha_0) const @nogc nothrow pure @safe {
		immutable m_dd = m_dd0 - k_alpha*abs(alpha - alpha_0);
		return m_dd < m_dd_floor ? m_dd_floor : m_dd;
	}

	/++
	 +	Drag increment for one section state; zero below divergence.
	 +
	 +	Params:
	 +		mach = Section Mach number.
	 +		alpha = Section angle of attack, radians.
	 +		alpha_0 = Section zero-lift angle, radians.
	 +		tip_relief_dmach = Effective-Mach decrement from tip relief.
	 +/
	double delta_cd(double mach, double alpha, double alpha_0, double tip_relief_dmach) const @nogc nothrow pure @safe {
		if(!active()) return 0.0;
		immutable m_eff = mach - tip_relief_dmach;
		immutable excess = m_eff - divergence_mach(alpha, alpha_0);
		if(!(excess > 0.0)) return 0.0;
		return k_dd*excess*excess*excess;
	}
}

/++
 +	Transonic tip relief: a rotating tip's three-dimensional flow delays drag
 +	divergence relative to 2D section data. Modelled as an effective-Mach
 +	decrement for drag only, ramping linearly from zero, `chords` local chords
 +	inboard of the tip, to `dmach` at the tip. The drag-divergence model and a
 +	C81 deck's drag lookup both use it.
 +/
struct TipRelief {
	/// Mach decrement at the tip; zero disables relief.
	double dmach = 0.0;
	/// Extent of the ramp in local chords.
	double chords = 1.0;

	/// The tip relief calibrated with CompressibleDragModel.standard.
	enum TipRelief standard = TipRelief(0.08, 1.0);

	/++
	 +	Params:
	 +		r = Radial station over rotor radius (1 at the tip).
	 +		chord = Local chord over rotor radius.
	 +/
	double dmach_at(double r, double chord) const @nogc nothrow pure @safe {
		if(!(dmach > 0.0) || !(chord > 0.0)) return 0.0;
		immutable extent_chords = chords*chord;
		immutable extent = extent_chords > 1.0e-6 ? extent_chords : 1.0e-6;
		immutable f = 1.0 - (1.0 - r)/extent;
		return f > 0.0 ? dmach*f : 0.0;
	}
}

/++
 +	An airfoil model with compressibility corrections applied to the
 +	coefficients of a wrapped, incompressible (or fixed-Mach) model.
 +/
class CompressibleAirfoil : AirfoilModel {
	AirfoilModel base;
	PrandtlGlauertOptions prandtl_glauert;
	CompressibleDragModel drag_divergence;

	/// The wrapped model's zero-lift angle, radians, for the divergence Mach number.
	double alpha_0;
	/// Prandtl-Glauert factor at the reference Mach number.
	double beta_reference;

	/// Stall angles, degrees, used to taper the lift correction.
	double stall_pos_deg;
	/// ditto
	double stall_neg_deg;

	/// Prandtl-Glauert from Mach 0, no drag divergence.
	this(AirfoilModel base) {
		this(base, PrandtlGlauertOptions(), CompressibleDragModel());
	}

	/// ditto
	this(AirfoilModel base, PrandtlGlauertOptions prandtl_glauert) {
		this(base, prandtl_glauert, CompressibleDragModel());
	}

	this(AirfoilModel base, PrandtlGlauertOptions prandtl_glauert, CompressibleDragModel drag_divergence) {
		enforce(base !is null, "CompressibleAirfoil needs a model to wrap.");
		enforce(!(prandtl_glauert.enabled && base.embeds_compressibility()),
			"The wrapped airfoil model already carries its Mach dependence (a C81 deck, or a model that is "
			~"already corrected); a Prandtl-Glauert correction on top would apply it twice.");
		enforce(prandtl_glauert.reference_mach >= 0.0 && prandtl_glauert.reference_mach < 1.0,
			"The Prandtl-Glauert reference Mach number must be in [0, 1).");
		enforce(prandtl_glauert.stall_taper_deg >= 0.0, "The stall taper width must not be negative.");

		this.base = base;
		this.prandtl_glauert = prandtl_glauert;
		this.drag_divergence = drag_divergence;
		this.alpha_0 = base.zero_lift_aoa();
		this.beta_reference = prandtl_glauert_beta(prandtl_glauert.reference_mach);

		stall_pos_deg = prandtl_glauert.stall_pos_deg;
		stall_neg_deg = prandtl_glauert.stall_neg_deg;
		if(isNaN(stall_pos_deg) || isNaN(stall_neg_deg)) {
			find_stall_angles();
		}
	}

	// Scan the wrapped model for its lift extremes. The scan is limited to +-30 degrees so a post-stall
	// extension (Viterna's lift peaks near 45 degrees) cannot be mistaken for
	// stall; a model that never stalls reports the scan ends.
	private void find_stall_angles() {
		immutable conditions = FlowConditions(prandtl_glauert.reference_mach);
		double best_pos = -double.infinity;
		double best_neg = double.infinity;
		double pos_deg = 30.0;
		double neg_deg = -30.0;
		foreach(i; 0..241) {
			immutable alpha_deg = -30.0 + 0.25*i;
			immutable cl = base.get_Cl_at(alpha_deg*PI/180.0, conditions);
			if(!isFinite(cl)) continue;
			if(alpha_deg >= 0.0 && cl > best_pos) {
				best_pos = cl;
				pos_deg = alpha_deg;
			}
			if(alpha_deg <= 0.0 && cl < best_neg) {
				best_neg = cl;
				neg_deg = alpha_deg;
			}
		}
		if(isNaN(stall_pos_deg)) stall_pos_deg = pos_deg;
		if(isNaN(stall_neg_deg)) stall_neg_deg = neg_deg;
	}

	/++
	 +	The drag-divergence model that bounds the lift correction: the
	 +	configured one, or the standard calibration when drag divergence is
	 +	off.
	 +/
	CompressibleDragModel divergence_model() const @nogc nothrow {
		return drag_divergence.active() ? drag_divergence : CompressibleDragModel.standard;
	}

	/++
	 +	Incidence for drag divergence and the lift limit. Past 90 degrees the
	 +	section runs trailing-edge first; its incidence is the reflected
	 +	(small) angle, not the raw one.
	 +/
	static double divergence_alpha(double alpha) @nogc nothrow @safe {
		immutable alpha_w = wrap_angle(alpha);
		if(abs(alpha_w) >= PI/2.0) {
			return alpha_w >= 0.0 ? PI - alpha_w : -PI - alpha_w;
		}
		return alpha;
	}

	/++
	 +	Linear-regime Prandtl-Glauert factor from the reference Mach number to
	 +	`mach`, with the Mach number held at `mach_limit`.
	 +
	 +	Prandtl-Glauert is linearized subcritical theory; past the section's
	 +	critical Mach number shocks form, and real sections show a lift break
	 +	rather than the 1/beta growth, which diverges at M = 1. The limit is
	 +	the drag-divergence Mach number, where the drag model has the flow
	 +	change regime, so lift and drag leave the subcritical regime together.
	 +	Holding the factor there, rather than modelling the lift break, keeps
	 +	the lift continuous without a parameter the data cannot calibrate.
	 +/
	double linear_lift_scale(double mach, double mach_limit) const @nogc nothrow {
		if(!prandtl_glauert.enabled) return 1.0;
		immutable m = abs(mach) < mach_limit ? abs(mach) : mach_limit;
		return beta_reference/prandtl_glauert_beta(m);
	}

	/// Factor applied to cl at a given angle: the linear factor, tapered out past stall.
	double lift_scale(double alpha, double mach) const @nogc nothrow {
		if(!prandtl_glauert.enabled) return 1.0;
		immutable alpha_deg = wrap_angle(alpha)*180.0/PI;
		immutable stall = alpha_deg >= 0.0 ? stall_pos_deg : stall_neg_deg;
		immutable past = abs(alpha_deg) - abs(stall);
		immutable width = prandtl_glauert.stall_taper_deg;
		double taper;
		if(past <= 0.0) {
			taper = 1.0;
		} else if(past >= width) {
			taper = 0.0;
		} else {
			taper = 1.0 - past/width;
		}
		// Tip relief is for drag only, so the limit uses the section Mach.
		immutable limit = divergence_model().divergence_mach(divergence_alpha(alpha), alpha_0);
		return 1.0 + taper*(linear_lift_scale(mach, limit) - 1.0);
	}

	/// Compressible drag increment at one section state.
	double drag_increment(double alpha, FlowConditions conditions) {
		if(!drag_divergence.active()) return 0.0;
		// Past 90 degrees the section runs trailing-edge first; its incidence
		// for drag divergence is the reflected (small) angle, not the raw
		// near-180 value.
		return drag_divergence.delta_cd(conditions.mach, divergence_alpha(alpha), alpha_0, conditions.tip_relief_dmach);
	}

	override double get_Cl_at(double alpha_query, FlowConditions conditions) {
		return base.get_Cl_at(alpha_query, conditions)*lift_scale(alpha_query, conditions.mach);
	}

	override double get_Cd_at(double alpha_query, FlowConditions conditions) {
		return base.get_Cd_at(alpha_query, conditions) + drag_increment(alpha_query, conditions);
	}

	override Chunk get_Cl_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		Chunk C_l = base.get_Cl_at(alpha_query, conditions);
		foreach(i; 0..chunk_size) {
			C_l[i] *= lift_scale(alpha_query[i], conditions.mach[i]);
		}
		return C_l;
	}

	override Chunk get_Cd_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		Chunk C_d = base.get_Cd_at(alpha_query, conditions);
		if(drag_divergence.active()) {
			foreach(i; 0..chunk_size) {
				C_d[i] += drag_increment(alpha_query[i], conditions[i]);
			}
		}
		return C_d;
	}

	/// The wrapped model's coefficients in one lookup, with the lift and drag corrections.
	override AirfoilState get_coefficients_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		AirfoilState state = base.get_coefficients_at(alpha_query, conditions);
		foreach(i; 0..chunk_size) {
			state.C_l[i] *= lift_scale(alpha_query[i], conditions.mach[i]);
		}
		if(drag_divergence.active()) {
			foreach(i; 0..chunk_size) {
				state.C_d[i] += drag_increment(alpha_query[i], conditions[i]);
			}
		}
		return state;
	}

	/// The wrapped model's moment coefficient; no compressibility correction.
	override double get_Cm_at(double alpha_query, FlowConditions conditions) {
		return base.get_Cm_at(alpha_query, conditions);
	}

	/// ditto
	override Chunk get_Cm_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		return base.get_Cm_at(alpha_query, conditions);
	}

	override double get_Cm(double alpha_query, double mach_query) {
		return get_Cm_at(alpha_query, FlowConditions(mach_query));
	}

	override Chunk get_Cm(Chunk alpha_query, Chunk mach_query) {
		ChunkFlowConditions conditions;
		conditions.mach[] = mach_query[];
		return get_Cm_at(alpha_query, conditions);
	}

	override double get_Cl(double alpha_query, double mach_query) {
		return get_Cl_at(alpha_query, FlowConditions(mach_query));
	}

	override double get_Cd(double alpha_query, double mach_query) {
		return get_Cd_at(alpha_query, FlowConditions(mach_query));
	}

	override Chunk get_Cl(Chunk alpha_query, Chunk mach_query) {
		ChunkFlowConditions conditions;
		conditions.mach[] = mach_query[];
		return get_Cl_at(alpha_query, conditions);
	}

	override Chunk get_Cd(Chunk alpha_query, Chunk mach_query) {
		ChunkFlowConditions conditions;
		conditions.mach[] = mach_query[];
		return get_Cd_at(alpha_query, conditions);
	}

	/// The wrapped model's (reference-Mach) slope.
	override double lift_curve_slope() {
		return base.lift_curve_slope();
	}

	/// The wrapped model's slope with the linear Prandtl-Glauert factor
	/// applied, held at the zero-lift divergence Mach number.
	override double lift_curve_slope_at(double mach) {
		immutable limit = divergence_model().divergence_mach(alpha_0, alpha_0);
		return base.lift_curve_slope_at(mach)*linear_lift_scale(mach, limit);
	}

	override double zero_lift_aoa() {
		return base.zero_lift_aoa();
	}

	override bool embeds_compressibility() {
		return prandtl_glauert.enabled || base.embeds_compressibility();
	}
}

unittest {
	// beta: identity outside the subsonic range, sqrt(1 - M^2) inside it.
	assert(prandtl_glauert_beta(0.0) == 1.0);
	assert(prandtl_glauert_beta(1.2) == 1.0);
	assert(prandtl_glauert_beta(double.nan) == 1.0);
	assert(isClose(prandtl_glauert_beta(0.6), 0.8));
	assert(isClose(prandtl_glauert_beta(-0.6), 0.8));
}

unittest {
	// Drag divergence: off by default, zero below M_dd, cubic above it, M_dd
	// falls with incidence and is floored, and tip relief lowers M_eff.
	CompressibleDragModel off;
	assert(!off.active());
	assert(off.delta_cd(0.95, 0.0, 0.0, 0.0) == 0.0);

	auto m = CompressibleDragModel.standard;
	assert(m.active());
	assert(m.delta_cd(0.70, 0.0, 0.0, 0.0) == 0.0);
	assert(isClose(m.delta_cd(0.86, 0.0, 0.0, 0.0), 30.0*0.1^^3));
	// 2 degrees of incidence lowers M_dd by 1.35*2*pi/180.
	immutable a = 2.0*PI/180.0;
	immutable m_dd = 0.76 - 1.35*a;
	assert(isClose(m.delta_cd(0.80, a, 0.0, 0.0), 30.0*(0.80 - m_dd)^^3));
	// Measured from alpha_0, not from zero.
	assert(isClose(m.delta_cd(0.80, a, a, 0.0), 30.0*(0.80 - 0.76)^^3));
	// The floor keeps large angles at M_dd = 0.3.
	assert(isClose(m.delta_cd(0.40, 1.5, 0.0, 0.0), 30.0*(0.40 - 0.3)^^3));
	// Relief: 0.86 - 0.08 = 0.78.
	assert(isClose(m.delta_cd(0.86, 0.0, 0.0, 0.08), 30.0*(0.78 - 0.76)^^3));
}

unittest {
	// Tip relief: full at the tip, linear over one chord, zero inboard.
	auto tr = TipRelief.standard;
	immutable chord = 0.05;
	assert(isClose(tr.dmach_at(1.0, chord), 0.08));
	assert(isClose(tr.dmach_at(1.0 - 0.5*chord, chord), 0.04));
	assert(tr.dmach_at(1.0 - 1.5*chord, chord) == 0.0);
	assert(TipRelief().dmach_at(1.0, chord) == 0.0);
}

unittest {
	// Wrapping a thin airfoil: lift and slope scale by 1/beta below the
	// divergence Mach, drag gains the divergence increment, and default
	// options change nothing.
	auto thin = new ThinAirfoil(0.0);
	immutable alpha = 4.0*PI/180.0;

	auto pg = new CompressibleAirfoil(thin);
	assert(isClose(pg.get_Cl(alpha, 0.6), thin.get_Cl(alpha, 0.6)/0.8));
	assert(isClose(pg.lift_curve_slope_at(0.6), 2.0*PI/0.8));
	assert(pg.lift_curve_slope() == thin.lift_curve_slope());
	assert(pg.get_Cd(alpha, 0.9) == 0.0);  // no drag model installed

	// A thin airfoil never stalls inside the scan, so the taper starts at 30 deg.
	assert(pg.stall_pos_deg == 30.0 && pg.stall_neg_deg == -30.0);
	// At 32.5 deg the divergence Mach is down to the drag model's floor
	// (0.3), so the factor is held at its M = 0.3 value, half tapered.
	assert(isClose(pg.get_Cl(32.5*PI/180.0, 0.6), thin.get_Cl(32.5*PI/180.0, 0.6)*(1.0 + 0.5*(1.0/sqrt(1.0 - 0.09) - 1.0))));
	assert(isClose(pg.get_Cl(40.0*PI/180.0, 0.6), thin.get_Cl(40.0*PI/180.0, 0.6)));

	PrandtlGlauertOptions off;
	off.enabled = false;
	auto none = new CompressibleAirfoil(thin, off);
	assert(none.get_Cl(alpha, 0.6) == thin.get_Cl(alpha, 0.6));
	assert(none.lift_curve_slope_at(0.6) == thin.lift_curve_slope());

	// A reference Mach scales from the data's Mach, not from zero.
	PrandtlGlauertOptions ref_mach;
	ref_mach.reference_mach = 0.6;
	auto from_06 = new CompressibleAirfoil(thin, ref_mach);
	assert(isClose(from_06.get_Cl(alpha, 0.6), thin.get_Cl(alpha, 0.6)));
	assert(isClose(from_06.get_Cl(alpha, 0.0), thin.get_Cl(alpha, 0.0)*0.8));

	auto with_drag = new CompressibleAirfoil(thin, off, CompressibleDragModel.standard);
	assert(isClose(with_drag.get_Cd_at(0.0, FlowConditions(0.86)), 30.0*0.1^^3));
	assert(isClose(with_drag.get_Cd_at(0.0, FlowConditions(0.86, double.nan, 0.08)), 30.0*0.02^^3));
	// Reverse flow: at 178 degrees the drag incidence is the reflected 2 degrees.
	immutable rev = PI - 2.0*PI/180.0;
	assert(isClose(with_drag.get_Cd_at(rev, FlowConditions(0.80)),
		CompressibleDragModel.standard.delta_cd(0.80, 2.0*PI/180.0, 0.0, 0.0)));

	// Chunk and scalar paths agree.
	Chunk a = alpha;
	ChunkFlowConditions c;
	c.mach[] = 0.88;
	auto both = new CompressibleAirfoil(thin, PrandtlGlauertOptions(), CompressibleDragModel.standard);
	immutable cl_chunk = both.get_Cl_at(a, c);
	immutable cd_chunk = both.get_Cd_at(a, c);
	assert(isClose(cl_chunk[0], both.get_Cl(alpha, 0.88)));
	assert(isClose(cd_chunk[$-1], both.get_Cd(alpha, 0.88)));
}

unittest {
	// Prandtl-Glauert cannot be stacked on a deck that already carries Mach,
	// nor applied twice.
	import std.exception : assertThrown;
	auto thin = new ThinAirfoil(0.0);
	auto pg = new CompressibleAirfoil(thin);
	assertThrown(new CompressibleAirfoil(pg));
	PrandtlGlauertOptions off;
	off.enabled = false;
	// Drag divergence alone may be layered on a corrected model.
	auto drag_only = new CompressibleAirfoil(pg, off, CompressibleDragModel.standard);
	assert(isClose(drag_only.get_Cl(0.05, 0.6), pg.get_Cl(0.05, 0.6)));
}

unittest {
	// The lift factor is held at the drag-divergence Mach number M_dd(alpha):
	// bounded and continuous through M = 1, from the configured drag model or
	// the standard calibration, and for the reflected incidence in reverse
	// flow.
	auto thin = new ThinAirfoil(0.0);
	immutable alpha = 2.0*PI/180.0;
	auto pg = new CompressibleAirfoil(thin);
	immutable std_limit = CompressibleDragModel.standard.divergence_mach(alpha, 0.0);
	immutable held = thin.get_Cl(alpha, 0.0)/sqrt(1.0 - std_limit^^2);
	foreach(m; [std_limit, 0.8, 0.9999, 1.0, 1.3]) {
		assert(isClose(pg.get_Cl(alpha, m), held));
	}
	assert(pg.get_Cl(alpha, std_limit - 0.01) < held);
	assert(isClose(pg.lift_curve_slope_at(1.0), 2.0*PI/sqrt(1.0 - 0.76^^2)));

	// A configured drag model sets the limit.
	auto dd = CompressibleDragModel(0.70, 0.0, 30.0, 0.3);
	auto with_dd = new CompressibleAirfoil(thin, PrandtlGlauertOptions(), dd);
	assert(isClose(with_dd.get_Cl(alpha, 0.9), thin.get_Cl(alpha, 0.0)/sqrt(1.0 - 0.49)));

	// Reverse flow uses the reflected (small) incidence, like the drag rise.
	immutable rev = PI - alpha;
	assert(isClose(pg.linear_lift_scale(0.9, CompressibleDragModel.standard.divergence_mach(CompressibleAirfoil.divergence_alpha(rev), 0.0)),
		1.0/sqrt(1.0 - std_limit^^2)));
}

unittest {
	// The fused lookup gives what the separate queries give, corrections included.
	auto thin = new ThinAirfoil(0.0);
	auto wrapped = new CompressibleAirfoil(thin, PrandtlGlauertOptions(), CompressibleDragModel.standard);
	Chunk alpha;
	ChunkFlowConditions conditions;
	foreach(i; 0..chunk_size) {
		alpha[i] = (-4.0 + 3.0*i)*PI/180.0;
		conditions.mach[i] = 0.3 + 0.08*i;
		conditions.tip_relief_dmach[i] = 0.01*i;
	}
	immutable fused = wrapped.get_coefficients_at(alpha, conditions);
	immutable C_l = wrapped.get_Cl_at(alpha, conditions);
	immutable C_d = wrapped.get_Cd_at(alpha, conditions);
	immutable C_m = wrapped.get_Cm_at(alpha, conditions);
	foreach(i; 0..chunk_size) {
		assert(fused.C_l[i] == C_l[i] && fused.C_d[i] == C_d[i] && fused.C_m[i] == C_m[i]);
	}
}
