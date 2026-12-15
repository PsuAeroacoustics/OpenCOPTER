/++
 +	libNeuralFoil airfoil model.
 +
 +	A NeuralFoil section model for rotor simulation:
 +
 +	$(UL
 +		$(LI The airfoil coordinates are normalized and fitted with Kulfan CST
 +			parameters by libNeuralFoil, and the network is queried at (alpha, Re).)
 +		$(LI By default the network is precomputed onto an (alpha, log Re) table
 +			and sampled bilinearly. One inference costs about 190 us, which makes
 +			direct evaluation the dominant cost of a rotor time step. The
 +			table is read-only once built, so it is safe to share between threads,
 +			and gives deterministic results. Interpolation is bilinear, never
 +			nearest-neighbour: nearest-neighbour aliasing has been measured to
 +			shift rotor thrust by close to 20%.)
 +		$(LI Beyond each Reynolds column's own stall points the network's output
 +			is uncontrolled extrapolation. By default it is replaced by a
 +			Viterna-Corrigan extension to +-180 degrees (the AirfoilPrep/CCBlade
 +			construction), so reverse-flow sections see a physical polar.)
 +	)
 +
 +	NeuralFoil is trained on incompressible XFOIL data. For rotor work, wrap the
 +	model in a CompressibleAirfoil to apply at least Prandtl-Glauert.
 +/
module opencopter.airfoilmodels.neuralfoil;

import opencopter.airfoilmodels;
import opencopter.config : chunk_size;
import opencopter.memory;

import core.sync.mutex : Mutex;

import std.algorithm : max, min;
import std.array : appender, split;
import std.concurrency : initOnce;
import std.conv : to, ConvException;
import std.exception : enforce;
import std.file : exists, readText;
import std.format : format;
import std.math;
import std.process : environment;
import std.range : assumeSorted;
import std.string : fromStringz, toStringz, strip, splitLines;

private extern(C) nothrow @nogc {
	int oc_nf_available();
	const(char)* oc_nf_last_error();
	const(char)* oc_nf_default_resource_dir();
	void* oc_nf_model_load(const(char)* data_file, const(char)* scale_file);
	int oc_nf_fit_cst(const(double)* x, const(double)* y, size_t n, int n_weights,
		double* upper, double* lower, double* le_weight, double* te_thickness);
	int oc_nf_evaluate(const(void)* model, const(double)* upper, const(double)* lower,
		int n_weights, double le_weight, double te_thickness, double alpha_rad,
		double reynolds, double n_crit, double xtr_upper, double xtr_lower,
		double* confidence, double* cl, double* cd, double* cm);
	int oc_nf_evaluate_grid(const(void)* model, const(double)* upper, const(double)* lower,
		int n_weights, double le_weight, double te_thickness,
		const(double)* alphas, size_t n_alpha, const(double)* reynolds, size_t n_re,
		double n_crit, double xtr_upper, double xtr_lower,
		double* cl, double* cd, double* cm, int n_threads);
}

/// True when this build of OpenCOPTER links libNeuralFoil.
bool neuralfoil_available() nothrow @nogc {
	return oc_nf_available() != 0;
}

/++
 +	Directory searched for the NeuralFoil weight archives when no explicit
 +	files are given: $(D OPENCOPTER_NEURALFOIL_DIR) if set, otherwise the
 +	libNeuralFoil submodule this library was built from.
 +/
string neuralfoil_default_resource_dir() {
	immutable from_env = environment.get("OPENCOPTER_NEURALFOIL_DIR", "");
	if(from_env.length > 0) return from_env;
	return oc_nf_default_resource_dir().fromStringz.idup;
}

/++
 +	Grid for the (alpha, Reynolds number) tabulation. The defaults
 +	cover the range of rotor section conditions (alpha -5..85 deg, Re
 +	2.5e5..6.4e6) with margin. Reynolds number is gridded
 +	logarithmically because cd varies by a factor of about five across the range
 +	while cl barely moves.
 +/
struct NeuralFoilTableSpec {
	/// Range and spacing, in degrees, of the raw network sweep.
	double alpha_min_deg = -20.0;
	/// ditto
	double alpha_max_deg = 100.0;
	/// ditto
	double alpha_step_deg = 0.10;
	/// Reynolds number range, sampled at n_re log-spaced points.
	double re_min = 1.0e4;
	/// ditto
	double re_max = 2.0e7;
	/// ditto
	int n_re = 48;
	/// Replace the network beyond each column's stall points with a
	/// Viterna-Corrigan extension to +-180 degrees.
	bool viterna_post_stall = true;
	/// Maximum drag coefficient, near 90 degrees, for the extension (the 2D flat-plate value).
	double viterna_cd_max = 2.01;
}

/++
 +	libNeuralFoil options.
 +/
struct NeuralFoilOptions {
	/// Network size when data_file is empty: one of xxsmall, xsmall, small,
	/// medium, large, xlarge, xxlarge, xxxlarge.
	string model_size = "xlarge";
	/// Weight and input-scaling archives. Empty selects the defaults in
	/// neuralfoil_default_resource_dir().
	string data_file;
	/// ditto
	string scale_file;
	/// Transition criterion.
	double n_crit = 9.0;
	/// Forced transition locations, x/c.
	double xtr_upper = 1.0;
	/// ditto
	double xtr_lower = 1.0;
	/// CST weights per surface fitted from the coordinates.
	int cst_weights_per_side = 8;
	/// Reynolds number for queries that do not supply one, and for the
	/// lift-curve slope and zero-lift angle the circulation solution uses.
	double reference_reynolds = 1.0e6;
	/// Precompute and sample the (alpha, Re) table (recommended).
	bool tabulate = true;
	/// Table grid, when tabulating.
	NeuralFoilTableSpec table;
}

/++
 +	Precomputed (alpha, log Re) grid of NeuralFoil coefficients, alpha-major.
 +	Immutable once built and shared between every model with the same airfoil,
 +	options and grid.
 +/
final class NeuralFoilTable {
	double alpha_min_rad;
	double alpha_step_rad;
	int n_alpha;
	double log_re_min;
	double log_re_step;
	int n_re;
	double[] cl;
	double[] cd;
	double[] cm;

	size_t at(int ia, int jr) const @nogc nothrow pure @safe {
		return cast(size_t)ia*cast(size_t)n_re + cast(size_t)jr;
	}

	/++
	 +	Bilinear sample, clamped to the grid edges rather than extrapolated
	 +	(alpha wraps instead when the grid covers the full circle), and
	 +	NaN-safe: a non-finite query lands on the lower edge instead of turning
	 +	into an out-of-bounds index.
	 +/
	void sample(double alpha, double reynolds, out double cl_out, out double cd_out, out double cm_out, out double cl_slope) const @nogc nothrow {
		static double clamp_index(double v, double hi) @nogc nothrow pure @safe {
			if(!(v >= 0.0)) return 0.0;
			return v >= hi ? hi : v;
		}

		// A table over the full circle (the Viterna extension) is periodic:
		// wrap angles past +-180 deg, which reverse flow produces, instead
		// of clamping them to the 180 deg values.
		double a = alpha;
		if(isFinite(a) && (n_alpha - 1)*alpha_step_rad >= 2.0*PI - 1.0e-9) {
			a = fmod(a - alpha_min_rad, 2.0*PI);
			if(a < 0.0) a += 2.0*PI;
			a += alpha_min_rad;
		}
		immutable fa = clamp_index((a - alpha_min_rad)/alpha_step_rad, cast(double)(n_alpha - 1));
		immutable ia = min(cast(int)fa, n_alpha - 2);
		immutable ta = fa - ia;

		immutable re = isFinite(reynolds) ? max(reynolds, 1.0) : 1.0;
		immutable fr = clamp_index((log(re) - log_re_min)/log_re_step, cast(double)(n_re - 1));
		immutable jr = min(cast(int)fr, n_re - 2);
		immutable tr = fr - jr;

		double lerp2(const double[] v) @nogc nothrow {
			immutable v00 = v[at(ia, jr)];
			immutable v10 = v[at(ia + 1, jr)];
			immutable v01 = v[at(ia, jr + 1)];
			immutable v11 = v[at(ia + 1, jr + 1)];
			return (1.0 - ta)*((1.0 - tr)*v00 + tr*v01) + ta*((1.0 - tr)*v10 + tr*v11);
		}

		cl_out = lerp2(cl);
		cd_out = lerp2(cd);
		cm_out = lerp2(cm);

		immutable cl0 = (1.0 - tr)*cl[at(ia, jr)] + tr*cl[at(ia, jr + 1)];
		immutable cl1 = (1.0 - tr)*cl[at(ia + 1, jr)] + tr*cl[at(ia + 1, jr + 1)];
		cl_slope = (cl1 - cl0)/alpha_step_rad;
	}

	size_t size() const @nogc nothrow pure @safe {
		return cl.length;
	}
}

/// Coefficients from one NeuralFoil evaluation.
struct NeuralFoilCoefficients {
	double cl = 0.0;
	double cd = 0.0;
	double cm = 0.0;
	/// Network's analysis confidence; NaN for tabulated results.
	double confidence = double.nan;
}

/++
 +	NACA 4-digit coordinates in Selig order (trailing edge, upper surface,
 +	leading edge, lower surface, trailing edge), with the standard open
 +	trailing edge.
 +/
void naca4_coordinates(string code, out double[] x, out double[] y, int points_per_side = 200, bool cosine_spacing = true) {
	auto digits = code.strip;
	if(digits.length > 4 && (digits[0..4] == "NACA" || digits[0..4] == "naca")) digits = digits[4..$].strip;
	enforce(digits.length == 4, "A NACA 4-series code has four digits, not '"~code~"'.");
	foreach(c; digits) enforce(c >= '0' && c <= '9', "A NACA 4-series code has four digits, not '"~code~"'.");
	enforce(points_per_side >= 2, "NACA geometry needs at least two points per side.");

	immutable m = 0.01*(digits[0] - '0');
	immutable p = 0.1*(digits[1] - '0');
	immutable t = 0.01*(digits[2..4].to!int);

	auto xs = new double[points_per_side];
	foreach(i; 0..points_per_side) {
		xs[i] = cosine_spacing
			? 0.5*(1.0 - cos(i*PI/(points_per_side - 1)))
			: cast(double)i/(points_per_side - 1);
	}

	auto upper_x = new double[points_per_side];
	auto upper_y = new double[points_per_side];
	auto lower_x = new double[points_per_side];
	auto lower_y = new double[points_per_side];
	foreach(i, xi; xs) {
		double y_c = 0.0;
		double dyc_dx = 0.0;
		if(p > 0.0 && xi < p) {
			y_c = (m/(p*p))*(2.0*p*xi - xi*xi);
			dyc_dx = (2.0*m/(p*p))*(p - xi);
		} else if(p > 0.0) {
			y_c = (m/((1.0 - p)*(1.0 - p)))*((1.0 - 2.0*p) + 2.0*p*xi - xi*xi);
			dyc_dx = (2.0*m/((1.0 - p)*(1.0 - p)))*(p - xi);
		}
		immutable y_t = 5.0*t*(0.2969*sqrt(xi) - 0.1260*xi - 0.3516*xi*xi + 0.2843*xi*xi*xi - 0.1015*xi*xi*xi*xi);
		immutable theta = atan(dyc_dx);
		upper_x[i] = xi - y_t*sin(theta);
		upper_y[i] = y_c + y_t*cos(theta);
		lower_x[i] = xi + y_t*sin(theta);
		lower_y[i] = y_c - y_t*cos(theta);
	}

	x = new double[2*points_per_side - 1];
	y = new double[2*points_per_side - 1];
	foreach(i; 0..points_per_side) {
		x[i] = upper_x[points_per_side - 1 - i];
		y[i] = upper_y[points_per_side - 1 - i];
	}
	foreach(i; 1..points_per_side) {
		x[points_per_side - 1 + i] = lower_x[i];
		y[points_per_side - 1 + i] = lower_y[i];
	}
}

/++
 +	Read an airfoil coordinate file in Selig format: an optional name line,
 +	then one "x y" pair per line from the trailing edge over the upper surface
 +	to the leading edge and back along the lower surface. Lines that are not two
 +	numbers are skipped.
 +/
void read_selig_coordinates(string path, out double[] x, out double[] y) {
	enforce(exists(path), "Airfoil coordinate file not found: "~path);
	auto xs = appender!(double[]);
	auto ys = appender!(double[]);
	foreach(line; readText(path).splitLines) {
		auto fields = line.strip.split;
		if(fields.length != 2) continue;
		try {
			immutable xv = fields[0].to!double;
			immutable yv = fields[1].to!double;
			xs.put(xv);
			ys.put(yv);
		} catch(ConvException) {
			continue;
		}
	}
	x = xs.data;
	y = ys.data;
	enforce(x.length >= 3, "Airfoil coordinate file has fewer than three coordinate pairs: "~path);
	// A Lednicer-format file (two surfaces, each LE to TE, behind a point-count
	// line) would be silently misread; its first pair is the point counts.
	enforce(x[0] > 0.5, "Airfoil coordinate file does not start at the trailing edge; only Selig ordering is supported: "~path);
}

private __gshared void*[string] network_cache;
private __gshared NeuralFoilTable[string] table_cache;

// Guards both caches. Created on first use: a module constructor would join a
// constructor cycle through opencopter.io, and synchronizing on a TypeInfo
// object throws SyncError when this module is in a shared library.
private __gshared Mutex cache_mutex_storage;

private Mutex cache_lock() {
	return initOnce!cache_mutex_storage(new Mutex);
}

// Networks are expensive to load and read-only once loaded, so each archive
// pair is loaded once per process and shared. They live as long as the process.
private const(void)* load_network(string data_file, string scale_file) {
	immutable key = data_file~"|"~scale_file;
	synchronized(cache_lock()) {
		if(auto found = key in network_cache) return *found;
		auto network = oc_nf_model_load(data_file.toStringz, scale_file.toStringz);
		enforce(network !is null, "libNeuralFoil could not load "~data_file~" / "~scale_file~": "~oc_nf_last_error().fromStringz.idup);
		network_cache[key] = network;
		return network;
	}
}

private double sample_piecewise_linear(const double[] x, const double[] y, double xq) {
	if(x.length == 0) return 0.0;
	if(xq <= x[0]) return y[0];
	if(xq >= x[$-1]) return y[$-1];
	immutable hi = x.assumeSorted.lowerBound(xq).length;  // first x >= xq, in [1, $-1]
	immutable lo = hi - 1;
	immutable t = (xq - x[lo])/(x[hi] - x[lo]);
	return (1.0 - t)*y[lo] + t*y[hi];
}

private void viterna_section(double alpha, double cd_max, double coeff_a, double coeff_b, out double cl, out double cd) {
	immutable sin_a = sin(alpha);
	immutable cos_a = cos(alpha);
	immutable sin_safe = max(sin_a, 1.0e-6);
	cl = 0.5*cd_max*sin(2.0*alpha) + coeff_a*cos_a*cos_a/sin_safe;
	cd = cd_max*sin_a*sin_a + coeff_b*cos_a;
}

/++
 +	Viterna-Corrigan post-stall extension of one polar to +-180 degrees.
 +	Data between the two stall points is kept; beyond them, three regions as
 +	in AirfoilPrep and CCBlade:
 +
 +	$(UL
 +		$(LI [a_s, 90]: Viterna, fitted through the stall point;)
 +		$(LI [90, 180 - a_s]: Viterna reflected about 90 degrees, lift scaled by -0.7;)
 +		$(LI [180 - a_s, 180]: a linear lift ramp to zero, with drag from the
 +			low-incidence data reflected about 180 degrees.)
 +	)
 +
 +	A table whose lift at its stall point is below 0.05 is a bluff section
 +	(a root shank) and is returned unchanged. cm is zero outside the data.
 +/
void extend_polar_post_stall(ref double[] alpha_deg, ref double[] cl, ref double[] cd, ref double[] cm, double cd_max, double step_deg = 5.0) {
	enforce(alpha_deg.length >= 2, "Post-stall extrapolation needs at least two polar samples.");
	enforce(cd_max > 0.0, "Post-stall extrapolation needs a positive cd_max.");

	size_t stall_index = 0;
	foreach(i; 1..cl.length) {
		if(alpha_deg[i] > 0.0 && cl[i] > cl[stall_index]) stall_index = i;
	}
	immutable alpha_stall_deg = alpha_deg[stall_index];
	enforce(alpha_stall_deg > 0.0 && alpha_stall_deg < 90.0,
		"Post-stall extrapolation needs a positive stall angle below 90 degrees.");

	if(abs(cl[stall_index]) < 0.05) return;

	size_t stall_index_neg = 0;
	bool have_negative_stall = false;
	foreach(i; 0..cl.length) {
		if(alpha_deg[i] >= 0.0) continue;
		if(!have_negative_stall || cl[i] < cl[stall_index_neg]) {
			stall_index_neg = i;
			have_negative_stall = true;
		}
	}

	immutable alpha_stall = alpha_stall_deg*PI/180.0;
	immutable cl_stall = cl[stall_index];
	immutable cd_stall = cd[stall_index];
	immutable sin_stall = sin(alpha_stall);
	immutable cos_stall = cos(alpha_stall);
	immutable coeff_a = (cl_stall - cd_max*sin_stall*cos_stall)*sin_stall/(cos_stall*cos_stall);
	immutable coeff_b = (cd_stall - cd_max*sin_stall*sin_stall)/cos_stall;

	double alpha_stall_neg_deg = -alpha_stall_deg;
	double coeff_a_neg = coeff_a;
	double coeff_b_neg = coeff_b;
	if(have_negative_stall && alpha_deg[stall_index_neg] < 0.0) {
		alpha_stall_neg_deg = alpha_deg[stall_index_neg];
		immutable a = abs(alpha_stall_neg_deg)*PI/180.0;
		immutable cl_neg = -cl[stall_index_neg];
		immutable cd_neg = cd[stall_index_neg];
		immutable sin_neg = sin(a);
		immutable cos_neg = cos(a);
		coeff_a_neg = (cl_neg - cd_max*sin_neg*cos_neg)*sin_neg/(cos_neg*cos_neg);
		coeff_b_neg = (cd_neg - cd_max*sin_neg*sin_neg)/cos_neg;
	}

	const src_alpha = alpha_deg.idup;
	const src_cl = cl.idup;
	const src_cd = cd.idup;
	const src_cm = cm.idup;

	void deep_stall_branch(double alpha_mag_deg, double alpha_stall_mag_deg, double cl_stall_mag,
		double branch_a, double branch_b, out double cl_out, out double cd_out)
	{
		if(alpha_mag_deg > 180.0 - alpha_stall_mag_deg) {
			cl_out = (alpha_mag_deg - 180.0)/alpha_stall_mag_deg*cl_stall_mag*0.7;
			cd_out = sample_piecewise_linear(src_alpha, src_cd, 180.0 - alpha_mag_deg);
			return;
		}
		if(alpha_mag_deg > 90.0) {
			viterna_section((180.0 - alpha_mag_deg)*PI/180.0, cd_max, branch_a, branch_b, cl_out, cd_out);
			cl_out *= -0.7;
			return;
		}
		viterna_section(alpha_mag_deg*PI/180.0, cd_max, branch_a, branch_b, cl_out, cd_out);
	}

	auto out_alpha = appender!(double[]);
	auto out_cl = appender!(double[]);
	auto out_cd = appender!(double[]);
	auto out_cm = appender!(double[]);
	void push(double a, double l, double d, double m) {
		if(out_alpha.data.length > 0 && a <= out_alpha.data[$-1] + 1.0e-9) return;
		out_alpha.put(a);
		out_cl.put(l);
		out_cd.put(d);
		out_cm.put(m);
	}

	immutable alpha_stall_neg_mag = abs(alpha_stall_neg_deg);
	immutable cl_stall_neg_mag = have_negative_stall ? -src_cl[stall_index_neg] : cl_stall;
	immutable cd_at_zero = sample_piecewise_linear(src_alpha, src_cd, 0.0);

	push(-180.0, 0.0, cd_at_zero, 0.0);
	for(double a = -180.0 + step_deg; a < alpha_stall_neg_deg - 1.0e-9; a += step_deg) {
		double l, d;
		deep_stall_branch(abs(a), alpha_stall_neg_mag, cl_stall_neg_mag, coeff_a_neg, coeff_b_neg, l, d);
		push(a, -l, d, 0.0);
	}
	foreach(i; 0..src_alpha.length) {
		if(src_alpha[i] < alpha_stall_neg_deg - 1.0e-9) continue;
		if(src_alpha[i] > alpha_stall_deg + 1.0e-9) continue;
		push(src_alpha[i], src_cl[i], src_cd[i], src_cm[i]);
	}
	for(double a = alpha_stall_deg + step_deg; a < 180.0 - 1.0e-9; a += step_deg) {
		double l, d;
		deep_stall_branch(a, alpha_stall_deg, cl_stall, coeff_a, coeff_b, l, d);
		push(a, l, d, 0.0);
	}
	push(180.0, 0.0, cd_at_zero, 0.0);

	alpha_deg = out_alpha.data;
	cl = out_cl.data;
	cd = out_cd.data;
	cm = out_cm.data;
}

/++
 +	NeuralFoil airfoil model.
 +
 +	Coefficients depend on angle of attack and Reynolds number. Mach number is
 +	ignored here; wrap the model in a CompressibleAirfoil to correct for it.
 +/
class NeuralFoil : AirfoilModel {
	/// Options after defaults were resolved (resource files filled in).
	NeuralFoilOptions options;

	/// Fitted Kulfan CST parameters.
	double[] cst_upper;
	/// ditto
	double[] cst_lower;
	/// ditto
	double cst_le;
	/// ditto
	double cst_te;

	private const(void)* network;
	private NeuralFoilTable table;
	private double cl_alpha_ref;
	private double alpha_0_ref;

	/++
	 +	Params:
	 +		x = Coordinates in Selig order (trailing edge, upper surface, leading
	 +			edge, lower surface, trailing edge). Any chord, offset or rotation;
	 +			libNeuralFoil normalizes them.
	 +		y = ditto
	 +		options = Model options.
	 +/
	this(const double[] x, const double[] y) {
		this(x, y, NeuralFoilOptions());
	}

	/// ditto
	this(const double[] x, const double[] y, NeuralFoilOptions options) {
		enforce(neuralfoil_available(),
			"This build of OpenCOPTER was configured without libNeuralFoil "
			~"(git submodule update --init dependencies/libNeuralFoil, then rebuild).");
		enforce(x.length == y.length, "Airfoil x and y coordinates must have the same length.");
		enforce(x.length >= 3, "NeuralFoil needs at least three airfoil coordinates.");
		enforce(options.cst_weights_per_side >= 1, "NeuralFoil needs at least one CST weight per side.");
		enforce(options.reference_reynolds > 0.0, "The NeuralFoil reference Reynolds number must be positive.");

		if(options.data_file.length == 0 || options.scale_file.length == 0) {
			immutable dir = neuralfoil_default_resource_dir();
			enforce(dir.length > 0, "No NeuralFoil weight directory is known; set NeuralFoilOptions.data_file and "
				~"scale_file, or OPENCOPTER_NEURALFOIL_DIR.");
			if(options.data_file.length == 0) options.data_file = dir~"/nn-"~options.model_size~".npz";
			if(options.scale_file.length == 0) options.scale_file = dir~"/scaled_input_distribution.npz";
		}
		enforce(exists(options.data_file), "NeuralFoil weight file not found: "~options.data_file);
		enforce(exists(options.scale_file), "NeuralFoil scale file not found: "~options.scale_file);
		this.options = options;

		cst_upper = new double[options.cst_weights_per_side];
		cst_lower = new double[options.cst_weights_per_side];
		immutable fit = oc_nf_fit_cst(x.ptr, y.ptr, x.length, options.cst_weights_per_side,
			cst_upper.ptr, cst_lower.ptr, &cst_le, &cst_te);
		enforce(fit == 0, "libNeuralFoil CST fit failed: "~oc_nf_last_error().fromStringz.idup);
		// libNeuralFoil 0.3.0 returns NaN weights, without an error, for some
		// inputs: symmetric NACA 00xx sections with 121 or fewer points per side
		// do it, while 150 and 200 points fit. Catch it here rather than as a NaN
		// polar later.
		bool finite_fit = isFinite(cst_le) && isFinite(cst_te);
		foreach(w; cst_upper) finite_fit = finite_fit && isFinite(w);
		foreach(w; cst_lower) finite_fit = finite_fit && isFinite(w);
		enforce(finite_fit, "libNeuralFoil's CST fit of these coordinates returned NaN. This is known to happen "
			~"for symmetric sections with few points; try resampling the airfoil (e.g. 200 points per surface).");

		network = load_network(options.data_file, options.scale_file);

		if(options.tabulate) {
			build_table();
		}

		alpha_0_ref = find_zero_lift_angle(options.reference_reynolds);
		cl_alpha_ref = find_lift_curve_slope(options.reference_reynolds, alpha_0_ref);
	}

	/// A NACA 4-digit section, e.g. "0012" or "NACA 2412".
	static NeuralFoil naca4(string code, NeuralFoilOptions options = NeuralFoilOptions(), int points_per_side = 200) {
		double[] x, y;
		naca4_coordinates(code, x, y, points_per_side);
		return new NeuralFoil(x, y, options);
	}

	/// A section read from a Selig-format coordinate file.
	static NeuralFoil from_selig_file(string path, NeuralFoilOptions options = NeuralFoilOptions()) {
		double[] x, y;
		read_selig_coordinates(path, x, y);
		return new NeuralFoil(x, y, options);
	}

	/// True when coefficients come from the precomputed table.
	bool tabulated() const {
		return table !is null;
	}

	/// Number of points in the table, or zero.
	size_t table_size() const {
		return table is null ? 0 : table.size;
	}

	private double resolve_reynolds(double reynolds) const {
		return (isFinite(reynolds) && reynolds > 0.0) ? reynolds : options.reference_reynolds;
	}

	/// Coefficients at one operating point, from the table when built.
	NeuralFoilCoefficients evaluate(double alpha, double reynolds) {
		immutable re = resolve_reynolds(reynolds);
		if(table !is null) {
			NeuralFoilCoefficients c;
			double slope;
			table.sample(alpha, re, c.cl, c.cd, c.cm, slope);
			return c;
		}
		return evaluate_untabulated(alpha, re);
	}

	// A tiny per-thread memo for direct inference. BladeAirfoil asks for cl and
	// then cd at the same operating points, chunk by chunk, so without it every
	// element would cost two inferences. Static class members are thread-local
	// in D, so this needs no locking.
	private static struct MemoEntry {
		const(void)* owner;
		double alpha;
		double reynolds;
		NeuralFoilCoefficients value;
	}
	private static MemoEntry[2*chunk_size] memo;
	private static size_t memo_next;

	/// Coefficients straight from the network, bypassing any table.
	NeuralFoilCoefficients evaluate_untabulated(double alpha, double reynolds) {
		immutable re = max(1.0, resolve_reynolds(reynolds));
		const(void)* self = cast(const(void)*)this;
		foreach(ref e; memo) {
			if(e.owner is self && e.alpha == alpha && e.reynolds == re) return e.value;
		}

		NeuralFoilCoefficients c;
		immutable status = oc_nf_evaluate(network, cst_upper.ptr, cst_lower.ptr, cast(int)cst_upper.length,
			cst_le, cst_te, alpha, re, options.n_crit, options.xtr_upper, options.xtr_lower,
			&c.confidence, &c.cl, &c.cd, &c.cm);
		if(status != 0) {
			c = NeuralFoilCoefficients(double.nan, double.nan, double.nan, double.nan);
		}

		memo[memo_next] = MemoEntry(self, alpha, re, c);
		memo_next = (memo_next + 1) % memo.length;
		return c;
	}

	private void build_table() {
		const spec = options.table;
		import std.math : ceil;
		enforce(isFinite(spec.alpha_step_deg) && spec.alpha_step_deg > 0.0
			&& isFinite(spec.alpha_min_deg) && isFinite(spec.alpha_max_deg) && spec.alpha_max_deg > spec.alpha_min_deg
			&& spec.n_re >= 2 && isFinite(spec.re_min) && isFinite(spec.re_max)
			&& spec.re_min > 0.0 && spec.re_max > spec.re_min,
			"Invalid NeuralFoil table specification.");
		enforce(isFinite(spec.viterna_cd_max) && spec.viterna_cd_max > 0.0,
			"The Viterna cd_max must be finite and positive.");

		immutable raw_intervals = floor((spec.alpha_max_deg - spec.alpha_min_deg)/spec.alpha_step_deg);
		immutable full_intervals = spec.viterna_post_stall ? ceil(360.0/spec.alpha_step_deg) : raw_intervals;
		enforce(raw_intervals >= 1.0 && raw_intervals < int.max && full_intervals >= 1.0 && full_intervals < int.max,
			"NeuralFoil table needs at least two angle samples and its grid dimensions must fit in an int.");
		immutable n_alpha_raw = cast(int)raw_intervals + 1;
		immutable n_alpha_out = cast(int)full_intervals + 1;
		immutable size_t max_alpha_samples = size_t.max/double.sizeof/spec.n_re;
		enforce(n_alpha_raw <= max_alpha_samples && n_alpha_out <= max_alpha_samples,
			"NeuralFoil table size exceeds the addressable range.");
		immutable log_re_min = log(spec.re_min);
		immutable log_re_step = (log(spec.re_max) - log_re_min)/(spec.n_re - 1);
		enforce(log_re_step > 0.0, "NeuralFoil table Reynolds bounds coincide on the logarithmic grid.");

		// The CST fit, the network options and the grid determine every value in
		// the table, so together they identify it. A blade asks for one model per
		// airfoil section, so the same table would otherwise be rebuilt many times.
		auto key = appender!string;
		foreach(c; cst_upper) key.put(format("%.17g,", c));
		key.put("|");
		foreach(c; cst_lower) key.put(format("%.17g,", c));
		key.put(format("|%.17g|%.17g|%.17g|%.17g|%.17g|%s|%s", cst_le, cst_te, options.n_crit,
			options.xtr_upper, options.xtr_lower, options.data_file, options.scale_file));
		key.put(format("|%.17g|%.17g|%.17g|%.17g|%.17g|%d|%s|%.17g", spec.alpha_min_deg, spec.alpha_max_deg,
			spec.alpha_step_deg, spec.re_min, spec.re_max, spec.n_re, spec.viterna_post_stall, spec.viterna_cd_max));
		immutable cache_key = key.data;

		synchronized(cache_lock()) {
			if(auto found = cache_key in table_cache) {
				table = *found;
				return;
			}
		}

		auto t = new NeuralFoilTable;
		immutable deg2rad = PI/180.0;
		t.n_re = spec.n_re;
		t.log_re_min = log_re_min;
		t.log_re_step = log_re_step;
		t.n_alpha = n_alpha_out;
		immutable output_step_deg = spec.viterna_post_stall ? 360.0/full_intervals : spec.alpha_step_deg;
		t.alpha_step_rad = output_step_deg*deg2rad;
		t.alpha_min_rad = spec.viterna_post_stall ? -PI : spec.alpha_min_deg*deg2rad;
		t.cl = new double[cast(size_t)n_alpha_out*spec.n_re];
		t.cd = new double[t.cl.length];
		t.cm = new double[t.cl.length];

		// The raw network sweep is the expensive part. The shim spreads it over
		// C++ threads: druntime threads (std.parallelism) fail with SyncError
		// when a C host loads libopencopter without initializing the D runtime.
		auto alphas_rad = new double[n_alpha_raw];
		foreach(ia; 0..n_alpha_raw) alphas_rad[ia] = spec.alpha_min_deg*deg2rad + spec.alpha_step_deg*deg2rad*ia;
		auto reynolds = new double[spec.n_re];
		foreach(jr; 0..spec.n_re) reynolds[jr] = exp(t.log_re_min + t.log_re_step*jr);
		auto raw_cl = new double[cast(size_t)n_alpha_raw*spec.n_re];
		auto raw_cd = new double[raw_cl.length];
		auto raw_cm = new double[raw_cl.length];
		immutable status = oc_nf_evaluate_grid(network, cst_upper.ptr, cst_lower.ptr, cast(int)cst_upper.length,
			cst_le, cst_te, alphas_rad.ptr, alphas_rad.length, reynolds.ptr, reynolds.length,
			options.n_crit, options.xtr_upper, options.xtr_lower, raw_cl.ptr, raw_cd.ptr, raw_cm.ptr, 0);
		enforce(status == 0, "libNeuralFoil evaluation failed while tabulating: "~oc_nf_last_error().fromStringz.idup);

		foreach(jr; 0..spec.n_re) {
			immutable re = reynolds[jr];
			immutable col = cast(size_t)jr*n_alpha_raw;
			auto col_alpha = new double[n_alpha_raw];
			foreach(ia; 0..n_alpha_raw) col_alpha[ia] = alphas_rad[ia]/deg2rad;
			auto col_cl = raw_cl[col..col + n_alpha_raw].dup;
			auto col_cd = raw_cd[col..col + n_alpha_raw].dup;
			auto col_cm = raw_cm[col..col + n_alpha_raw].dup;

			if(!spec.viterna_post_stall) {
				foreach(ia; 0..n_alpha_raw) {
					immutable k = t.at(ia, jr);
					t.cl[k] = col_cl[ia];
					t.cd[k] = col_cd[ia];
					t.cm[k] = col_cm[ia];
				}
				continue;
			}

			try {
				extend_polar_post_stall(col_alpha, col_cl, col_cd, col_cm, spec.viterna_cd_max);
			} catch(Exception e) {
				throw new Exception(format("NeuralFoil table post-stall extension failed at Re = %.4g: %s", re, e.msg));
			}
			foreach(ia; 0..n_alpha_out) {
				immutable a_deg = ia == n_alpha_out - 1 ? 180.0 : -180.0 + output_step_deg*ia;
				immutable k = t.at(ia, jr);
				t.cl[k] = sample_piecewise_linear(col_alpha, col_cl, a_deg);
				t.cd[k] = sample_piecewise_linear(col_alpha, col_cd, a_deg);
				t.cm[k] = sample_piecewise_linear(col_alpha, col_cm, a_deg);
			}
		}

		synchronized(cache_lock()) {
			if(auto found = cache_key in table_cache) {
				table = *found;  // another thread built it meanwhile
			} else {
				table_cache[cache_key] = t;
				table = t;
			}
		}
	}

	// Zero-lift angle at the reference Reynolds number: scan -20..20 degrees
	// for a sign change and bisect it.
	private double find_zero_lift_angle(double reynolds) {
		enum int samples = 161;
		immutable alpha_lo = -20.0*PI/180.0;
		immutable alpha_hi = 20.0*PI/180.0;

		double best_alpha = 0.0;
		double best_abs_cl = double.infinity;
		bool have_prev = false;
		double prev_alpha = 0.0;
		double prev_cl = 0.0;

		foreach(i; 0..samples) {
			immutable s = cast(double)i/(samples - 1);
			immutable alpha = (1.0 - s)*alpha_lo + s*alpha_hi;
			immutable cl = evaluate(alpha, reynolds).cl;
			if(!isFinite(cl)) continue;
			if(abs(cl) < best_abs_cl) {
				best_abs_cl = abs(cl);
				best_alpha = alpha;
			}
			if(abs(cl) < 1.0e-10) return alpha;
			if(have_prev && ((prev_cl < 0.0 && cl > 0.0) || (prev_cl > 0.0 && cl < 0.0))) {
				double left = prev_alpha, right = alpha, left_cl = prev_cl;
				foreach(iter; 0..40) {
					immutable mid = 0.5*(left + right);
					immutable mid_cl = evaluate(mid, reynolds).cl;
					enforce(isFinite(mid_cl), "NeuralFoil returned a non-finite lift while finding the zero-lift angle.");
					if(abs(mid_cl) < 1.0e-10) return mid;
					if((left_cl < 0.0 && mid_cl > 0.0) || (left_cl > 0.0 && mid_cl < 0.0)) {
						right = mid;
					} else {
						left = mid;
						left_cl = mid_cl;
					}
				}
				return 0.5*(left + right);
			}
			have_prev = true;
			prev_alpha = alpha;
			prev_cl = cl;
		}
		enforce(best_abs_cl <= 5.0e-2, "Could not find a NeuralFoil zero-lift angle within +-20 degrees.");
		return best_alpha;
	}

	// Lift-curve slope at the zero-lift angle: the interpolant's own slope when
	// tabulated, a central difference of the network otherwise.
	private double find_lift_curve_slope(double reynolds, double alpha_0) {
		double slope;
		if(table !is null) {
			double cl, cd, cm;
			table.sample(alpha_0, reynolds, cl, cd, cm, slope);
		} else {
			enum eps = 1.0e-4;
			slope = (evaluate_untabulated(alpha_0 + eps, reynolds).cl - evaluate_untabulated(alpha_0 - eps, reynolds).cl)/(2.0*eps);
		}
		enforce(isFinite(slope) && abs(slope) > 1.0e-8, "Could not find a usable NeuralFoil lift-curve slope.");
		return slope;
	}

	/// Lift-curve slope at the zero-lift angle and the reference Reynolds number, 1/rad.
	override double lift_curve_slope() {
		return cl_alpha_ref;
	}

	/// Zero-lift angle at the reference Reynolds number, rad.
	override double zero_lift_aoa() {
		return alpha_0_ref;
	}

	override double get_Cl_at(double alpha_query, FlowConditions conditions) {
		return evaluate(alpha_query, conditions.reynolds).cl;
	}

	override double get_Cd_at(double alpha_query, FlowConditions conditions) {
		return evaluate(alpha_query, conditions.reynolds).cd;
	}

	override Chunk get_Cl_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		Chunk C_l;
		foreach(i; 0..chunk_size) C_l[i] = evaluate(alpha_query[i], conditions.reynolds[i]).cl;
		return C_l;
	}

	override Chunk get_Cd_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		Chunk C_d;
		foreach(i; 0..chunk_size) C_d[i] = evaluate(alpha_query[i], conditions.reynolds[i]).cd;
		return C_d;
	}

	/// The (alpha, Mach) queries use the reference Reynolds number.
	override double get_Cl(double alpha_query, double mach_query) {
		return evaluate(alpha_query, double.nan).cl;
	}

	/// ditto
	override double get_Cd(double alpha_query, double mach_query) {
		return evaluate(alpha_query, double.nan).cd;
	}

	/// ditto
	override Chunk get_Cl(Chunk alpha_query, Chunk mach_query) {
		Chunk C_l;
		foreach(i; 0..chunk_size) C_l[i] = evaluate(alpha_query[i], double.nan).cl;
		return C_l;
	}

	/// ditto
	override Chunk get_Cd(Chunk alpha_query, Chunk mach_query) {
		Chunk C_d;
		foreach(i; 0..chunk_size) C_d[i] = evaluate(alpha_query[i], double.nan).cd;
		return C_d;
	}

	/// Moment coefficient about the quarter chord.
	override double get_Cm_at(double alpha_query, FlowConditions conditions) {
		return evaluate(alpha_query, conditions.reynolds).cm;
	}

	/// All three coefficients from one evaluation per element.
	override AirfoilState get_coefficients_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		AirfoilState state;
		foreach(i; 0..chunk_size) {
			immutable c = evaluate(alpha_query[i], conditions.reynolds[i]);
			state.C_l[i] = c.cl;
			state.C_d[i] = c.cd;
			state.C_m[i] = c.cm;
		}
		return state;
	}

	/// Moment coefficient about the quarter chord.
	override Chunk get_Cm_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
		Chunk C_m;
		foreach(i; 0..chunk_size) C_m[i] = evaluate(alpha_query[i], conditions.reynolds[i]).cm;
		return C_m;
	}

	/// ditto, at an unknown Reynolds number.
	override double get_Cm(double alpha_query, double mach_query) {
		return evaluate(alpha_query, double.nan).cm;
	}

	/// ditto
	override Chunk get_Cm(Chunk alpha_query, Chunk mach_query) {
		Chunk C_m;
		foreach(i; 0..chunk_size) C_m[i] = evaluate(alpha_query[i], double.nan).cm;
		return C_m;
	}
}

unittest {
	// NACA 4-series geometry: closed shape in Selig order, the right thickness,
	// and symmetric for a 00xx section.
	double[] x, y;
	naca4_coordinates("0012", x, y, 101);
	assert(x.length == 201);
	assert(isClose(x[0], 1.0) && isClose(x[$-1], 1.0));
	assert(abs(x[100]) < 1.0e-12 && abs(y[100]) < 1.0e-12);
	foreach(i; 0..100) assert(isClose(y[i], -y[$-1-i], 0.0, 1.0e-14));
	double t_max = 0.0;
	foreach(i; 0..100) t_max = max(t_max, y[i] - y[$-1-i]);
	assert(abs(t_max - 0.12) < 1.0e-3);

	naca4_coordinates("NACA 2412", x, y);
	assert(x.length == 399);
	import std.exception : assertThrown;
	assertThrown(naca4_coordinates("23012", x, y));
}

unittest {
	// Post-stall extension: data kept between the stall points, continuous at
	// them, defined over +-180 with zero lift at the ends, and drag rising
	// towards 90 degrees.
	double[] alpha, cl, cd, cm;
	foreach(i; 0..41) {
		immutable a = -20.0 + i;
		alpha ~= a;
		cl ~= a <= 14.0 && a >= -14.0 ? 0.1*a : (a > 0 ? 1.4 - 0.05*(a - 14.0) : -1.4 + 0.05*(-a - 14.0));
		cd ~= 0.01 + 0.0002*a*a;
		cm ~= -0.01;
	}
	extend_polar_post_stall(alpha, cl, cd, cm, 2.01);
	assert(alpha[0] == -180.0 && alpha[$-1] == 180.0);
	assert(cl[0] == 0.0 && cl[$-1] == 0.0);
	foreach(i; 1..alpha.length) assert(alpha[i] > alpha[i-1]);
	assert(isClose(sample_piecewise_linear(alpha, cl, 5.0), 0.5));
	assert(isClose(sample_piecewise_linear(alpha, cm, 5.0), -0.01));
	assert(sample_piecewise_linear(alpha, cm, 60.0) == 0.0);
	// Viterna passes through the stall point (14 deg, cl 1.4).
	double l, d;
	immutable s = 14.0*PI/180.0;
	immutable a_v = (1.4 - 2.01*sin(s)*cos(s))*sin(s)/(cos(s)*cos(s));
	immutable b_v = (0.01 + 0.0002*196.0 - 2.01*sin(s)*sin(s))/cos(s);
	viterna_section(s, 2.01, a_v, b_v, l, d);
	assert(isClose(l, 1.4) && isClose(d, 0.01 + 0.0002*196.0));
	assert(sample_piecewise_linear(alpha, cd, 90.0) > 1.5);
}

version(unittest) {
	private NeuralFoilOptions quick_test_options() {
		NeuralFoilOptions o;
		o.model_size = "xxsmall";
		o.table.alpha_step_deg = 0.5;
		o.table.n_re = 8;
		return o;
	}
}

unittest {
	if(!neuralfoil_available()) return;

	// A tabulated NACA 0012: symmetric, a thin-airfoil-like slope, drag that
	// falls with Reynolds number, a table that agrees with the network inside
	// the attached range, and a physical polar around the whole circle.
	auto af = NeuralFoil.naca4("0012", quick_test_options());
	assert(af.tabulated());
	assert(af.table_size == (cast(size_t)floor(360.0/0.5) + 1)*8);
	assert(abs(af.zero_lift_aoa()) < 0.2*PI/180.0);
	assert(af.lift_curve_slope() > 5.0 && af.lift_curve_slope() < 7.5);

	immutable a4 = 4.0*PI/180.0;
	immutable cl4 = af.get_Cl_at(a4, FlowConditions(0.0, 1.0e6));
	assert(cl4 > 0.3 && cl4 < 0.55);
	assert(isClose(af.get_Cl_at(-a4, FlowConditions(0.0, 1.0e6)), -cl4, 0.0, 0.02));
	assert(af.get_Cd_at(a4, FlowConditions(0.0, 1.0e5)) > af.get_Cd_at(a4, FlowConditions(0.0, 5.0e6)));

	immutable direct = af.evaluate_untabulated(a4, 1.0e6);
	assert(isClose(direct.cl, cl4, 0.0, 0.02));
	assert(direct.confidence > 0.0);

	immutable cl_rev = af.get_Cl_at(PI, FlowConditions(0.0, 1.0e6));
	assert(abs(cl_rev) < 1.0e-9);
	assert(af.get_Cd_at(PI/2.0, FlowConditions(0.0, 1.0e6)) > 1.5);

	// A NaN angle or Reynolds number is clamped onto the grid, not read outside it.
	assert(isFinite(af.get_Cl_at(double.nan, FlowConditions(0.0, 1.0e6))));
	assert(isFinite(af.get_Cd_at(a4, FlowConditions(0.0, double.infinity))));

	// Unknown Reynolds number falls back to the reference value.
	assert(af.get_Cl(a4, 0.3) == af.get_Cl_at(a4, FlowConditions(0.3, 1.0e6)));

	// Chunk and scalar paths agree.
	Chunk alpha = a4;
	ChunkFlowConditions c;
	c.reynolds[] = 2.0e6;
	assert(af.get_Cd_at(alpha, c)[3] == af.get_Cd_at(a4, FlowConditions(0.0, 2.0e6)));

	// A second model of the same section reuses the table.
	auto again = NeuralFoil.naca4("0012", quick_test_options());
	assert(again.table is af.table);
}

unittest {
	if(!neuralfoil_available()) return;

	// Camber moves the zero-lift angle negative; the untabulated path works.
	auto o = quick_test_options();
	o.tabulate = false;
	auto af = NeuralFoil.naca4("4412", o);
	assert(!af.tabulated());
	assert(af.zero_lift_aoa() < -2.0*PI/180.0 && af.zero_lift_aoa() > -6.0*PI/180.0);
	assert(af.get_Cl_at(0.0, FlowConditions(0.0, 1.0e6)) > 0.3);

	// Wrapped for compressibility, lift scales by 1/beta in the linear range.
	auto pg = new CompressibleAirfoil(af);
	immutable a = 2.0*PI/180.0;
	assert(isClose(pg.get_Cl_at(a, FlowConditions(0.6, 1.0e6)), af.get_Cl_at(a, FlowConditions(0.6, 1.0e6))/0.8));
	assert(pg.stall_pos_deg > 8.0 && pg.stall_pos_deg < 25.0);
}

unittest {
	// A full-circle table wraps alpha past +-180 deg; a partial one clamps.
	auto t = new NeuralFoilTable;
	t.alpha_min_rad = -PI;
	t.alpha_step_rad = PI/180.0;
	t.n_alpha = 361;
	t.log_re_min = log(1.0e5);
	t.log_re_step = 1.0;
	t.n_re = 2;
	t.cl = new double[361*2];
	t.cd = new double[361*2];
	t.cm = new double[361*2];
	foreach(ia; 0..361) foreach(jr; 0..2) {
		immutable a = -PI + ia*PI/180.0;
		t.cl[t.at(ia, jr)] = sin(2.0*a);
		t.cd[t.at(ia, jr)] = 1.0 - cos(a);
		t.cm[t.at(ia, jr)] = 0.0;
	}
	double cl, cd, cm, slope;
	t.sample(PI + 0.05, 1.0e5, cl, cd, cm, slope);
	double cl_w, cd_w;
	t.sample(-PI + 0.05, 1.0e5, cl_w, cd_w, cm, slope);
	assert(abs(cl - cl_w) < 1.0e-12 && abs(cd - cd_w) < 1.0e-12);
	assert(abs(cl - sin(0.1)) < 1.0e-3);

	t.n_alpha = 181;
	t.alpha_min_rad = -PI/2;
	foreach(ia; 0..181) foreach(jr; 0..2) t.cl[t.at(ia, jr)] = ia;
	t.sample(PI, 1.0e5, cl, cd, cm, slope);
	assert(cl == 180.0);
}
