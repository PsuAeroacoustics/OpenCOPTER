module opencopter.python;

static import opencopter.aircraft;
import opencopter.aircraft : get_wing_state_array, get_wing_state_matrix, WingPartGeometryChunk, WingPartCtrlPointChunk, WingPartStateChunk, WingPartCtrlPointStateChunk;

import opencopter.airfoilmodels;
import opencopter.aircraft.geometry : BoundCirculationModel;
import opencopter.atmosphere;
import opencopter.io;
import opencopter.math;
import opencopter.memory;
import opencopter.vortexlattice;

static import opencopter.vtk;

static import opencopter.aircraft.geometry;
static import opencopter.aircraft.input;
static import opencopter.bladeelement;
static import opencopter.wake;
static import opencopter.inflow;
static import opencopter.bwi;

import pyd.pyd;
import std.algorithm;
import std.array;
import std.conv : to;
import std.exception : enforce;
import std.math : abs, fmod, PI, sgn;
import std.traits : isBasicType;

import numd.linearalgebra.matrix;

alias HP = opencopter.inflow.HuangPetersInflowT!(ArrayContainer.array);
alias NI = opencopter.inflow.NullInflow!(ArrayContainer.array);
alias SW = opencopter.inflow.SimpleWingT!(ArrayContainer.array);
alias WI = opencopter.inflow.WingInflowT!(ArrayContainer.array);

alias IV = opencopter.wake.InducedVelocities;

alias Inflow_D = opencopter.inflow.InflowT!(ArrayContainer.array);

// --- NeuralFoil and compressibility helpers for Python -------------------
// Flat keyword arguments rather than nested option structs, which pyd does
// not wrap conveniently.

private NeuralFoilOptions py_neuralfoil_options(string model_size, double reference_reynolds,
	double n_crit, double xtr_upper, double xtr_lower, double table_alpha_step_deg, int table_n_re)
{
	NeuralFoilOptions o;
	o.model_size = model_size;
	o.reference_reynolds = reference_reynolds;
	o.n_crit = n_crit;
	o.xtr_upper = xtr_upper;
	o.xtr_lower = xtr_lower;
	o.table.alpha_step_deg = table_alpha_step_deg;
	o.table.n_re = table_n_re;
	return o;
}

NeuralFoil create_neuralfoil(double[] x, double[] y, string model_size = "xlarge", double reference_reynolds = 1.0e6,
	double n_crit = 9.0, double xtr_upper = 1.0, double xtr_lower = 1.0,
	double table_alpha_step_deg = 0.1, int table_n_re = 48)
{
	return new NeuralFoil(x, y, py_neuralfoil_options(model_size, reference_reynolds, n_crit, xtr_upper, xtr_lower, table_alpha_step_deg, table_n_re));
}

NeuralFoil create_neuralfoil_naca4(string code, string model_size = "xlarge", double reference_reynolds = 1.0e6,
	double n_crit = 9.0, double xtr_upper = 1.0, double xtr_lower = 1.0,
	double table_alpha_step_deg = 0.1, int table_n_re = 48)
{
	return NeuralFoil.naca4(code, py_neuralfoil_options(model_size, reference_reynolds, n_crit, xtr_upper, xtr_lower, table_alpha_step_deg, table_n_re));
}

NeuralFoil create_neuralfoil_from_selig_file(string filename, string model_size = "xlarge", double reference_reynolds = 1.0e6,
	double n_crit = 9.0, double xtr_upper = 1.0, double xtr_lower = 1.0,
	double table_alpha_step_deg = 0.1, int table_n_re = 48)
{
	return NeuralFoil.from_selig_file(filename, py_neuralfoil_options(model_size, reference_reynolds, n_crit, xtr_upper, xtr_lower, table_alpha_step_deg, table_n_re));
}

CompressibleAirfoil create_compressible_airfoil(AirfoilModel base, bool prandtl_glauert = true, double reference_mach = 0.0,
	double m_dd0 = 0.0, double k_alpha = 0.0, double k_dd = 0.0, double m_dd_floor = 0.3, double stall_taper_deg = 5.0)
{
	PrandtlGlauertOptions pg;
	pg.enabled = prandtl_glauert;
	pg.reference_mach = reference_mach;
	pg.stall_taper_deg = stall_taper_deg;
	return new CompressibleAirfoil(base, pg, CompressibleDragModel(m_dd0, k_alpha, k_dd, m_dd_floor));
}

/// Prandtl-Glauert plus drag divergence calibrated against rotor profile-power data. Pair with
/// set_tip_relief(blade_airfoil, 0.08, 1.0).
CompressibleAirfoil create_compressible_airfoil_prandtl_glauert_drag_divergence(AirfoilModel base) {
	return new CompressibleAirfoil(base, PrandtlGlauertOptions(), CompressibleDragModel.standard);
}

void set_yawed_flow(BladeAirfoil blade_airfoil, string model) {
	import std.conv : to;
	blade_airfoil.yawed_flow = model.to!YawedFlow;
}

/// The calibrated drag-divergence constants, [m_dd0, k_alpha, k_dd, m_dd_floor].
double[] standard_drag_divergence() {
	enum m = CompressibleDragModel.standard;
	return [m.m_dd0, m.k_alpha, m.k_dd, m.m_dd_floor];
}

/// The tip relief calibrated with them, [dmach, chords].
double[] standard_tip_relief() {
	enum t = TipRelief.standard;
	return [t.dmach, t.chords];
}

/// True when the model's data already carries its Mach dependence (a C81 deck, or an already-corrected model).
bool airfoil_embeds_compressibility(AirfoilModel af) {
	return af.embeds_compressibility();
}

void set_tip_relief(BladeAirfoil blade_airfoil, double dmach, double chords = 1.0) {
	blade_airfoil.tip_relief = TipRelief(dmach, chords);
}

double airfoil_get_Cl_at(AirfoilModel af, double alpha, double mach, double reynolds, double tip_relief_dmach = 0.0) {
	return af.get_Cl_at(alpha, FlowConditions(mach, reynolds, tip_relief_dmach));
}

double airfoil_get_Cd_at(AirfoilModel af, double alpha, double mach, double reynolds, double tip_relief_dmach = 0.0) {
	return af.get_Cd_at(alpha, FlowConditions(mach, reynolds, tip_relief_dmach));
}

bool python_neuralfoil_available() {
	return neuralfoil_available();
}

size_t chunk_size() {
	static import opencopter.config;
	return opencopter.config.chunk_size;
}

opencopter.inflow.Direction Direction_clockwise() {
	return opencopter.inflow.Direction.clockwise;
}

opencopter.inflow.Direction Direction_counter_clockwise() {
	return opencopter.inflow.Direction.counter_clockwise;
}

//alias Direction = opencopter.inflow.Direction;
struct Direction {
	static opencopter.inflow.Direction clockwise() {
		return opencopter.inflow.Direction.clockwise;
	}

	static opencopter.inflow.Direction counter_clockwise() {
		return opencopter.inflow.Direction.counter_clockwise;
	}
}

void basic_aircraft_rotor_dynamics(PyAircraftInputState* ac_input, double dt) {
	opencopter.aircraft.input.basic_aircraft_rotor_dynamics(ac_input, dt);
}

double basic_single_rotor_dynamics(PyRotorInputState* input_state, double dt) {
	return opencopter.aircraft.input.basic_single_rotor_dynamics(input_state, dt);
}

/++
 +	This is here purely to act as in interface, but python does not have those. abstract class doesn't work
 +	either as link errors are thrown when the module is loaded complaining about the abstract class not
 +	having an implementation it can link to. So here we are.
 +/
class Inflow {
	Inflow_D get_wrapped_inflow(){ assert (0);}
	void update(PyAircraftState* ac_state,PyWake* wake, double dt) { assert(0); }
	Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z) { assert(0); }
	Chunk inflow_at(immutable Vector!(4, Chunk) xyz) { assert(0); }
	void update_wing_circulation(PyWingState* wing_state) { assert(0); }
	void update_wing_dC_L(PyWingState* wing_state) { assert(0); }
	IV compute_wing_induced_vel_on_blade(immutable Chunk x, immutable Chunk y, immutable Chunk z) { assert(0); }
	double wake_skew() { assert(0); }
	Frame* frame() { assert(0); }
	Mat4 inverse_global_frame() { assert(0); }
}

class HuangPeters : Inflow {
	private HP huang_peters;

	this(long Mo, long Me, PyRotorGeometry* rotor, PyRotorInputState* rotor_input, double dt) {
		huang_peters = new HP(Mo, Me, rotor, rotor_input, dt);
	}

	this(PyRotorGeometry* rotor, PyRotorInputState* rotor_input,  double dt) {
		huang_peters = new HP(4, 2, rotor, rotor_input, dt);
	}

	override void update(PyAircraftState* ac_state, PyWake* wake, double dt) {
		huang_peters.update(*ac_state, *wake, dt);
	}

	override Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z) {
		auto xyz = Vector!(4, Chunk)(0);

		xyz[0][] = x[];
		xyz[1][] = y[];
		xyz[2][] = z[];

		return huang_peters.inflow_at(xyz);
	}

	override Chunk inflow_at(immutable Vector!(4, Chunk) xyz) {
		return huang_peters.inflow_at(xyz);
	}

	override double wake_skew() {
		return huang_peters.wake_skew();
	}

	override Frame* frame() {
		return huang_peters.frame();
	}

	override Mat4 inverse_global_frame() {
		return huang_peters.inverse_global_frame;
	}

	override IV compute_wing_induced_vel_on_blade(immutable Chunk x, immutable Chunk y, immutable Chunk z){
		return huang_peters.compute_wing_induced_vel_on_blade(x, y, z);
	}

	override Inflow_D get_wrapped_inflow(){
		return huang_peters;
	}

	void set_in_plane_velocities(bool enabled) {
		huang_peters.in_plane_velocities = enabled;
	}

	bool get_in_plane_velocities() {
		return huang_peters.in_plane_velocities;
	}

	void set_thrust_scaled_loads(bool enabled) {
		huang_peters.thrust_scaled_loads = enabled;
	}

	bool get_thrust_scaled_loads() {
		return huang_peters.thrust_scaled_loads;
	}

	void set_streamtube_mapping(bool enabled) {
		huang_peters.streamtube_mapping = enabled;
	}

	bool get_streamtube_mapping() {
		return huang_peters.streamtube_mapping;
	}

	double[] in_plane_inflow_at(double x, double y, double z) {
		auto xyz = Vector!(4, Chunk)(0);
		xyz[0][] = x;
		xyz[1][] = y;
		xyz[2][] = z;
		immutable Chunk[2] v = huang_peters.in_plane_inflow_at(xyz);
		return [v[0][0], v[1][0]];
	}

}

class NullInflow : Inflow {
	private NI null_inflow;

	this(PyRotorGeometry* rotor, PyRotorInputState* rotor_input) {
		null_inflow = new NI(rotor, rotor_input);
	}

	override void update(PyAircraftState* ac_state, PyWake* wake, double dt) {
		null_inflow.update(*ac_state, *wake, dt);
	}

	override Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z) {
		auto xyz = Vector!(4, Chunk)(0);

		xyz[0][] = x[];
		xyz[1][] = y[];
		xyz[2][] = z[];

		return null_inflow.inflow_at(xyz);
	}

	override Chunk inflow_at(immutable Vector!(4, Chunk) xyz) {
		return null_inflow.inflow_at(xyz);
	}

	override double wake_skew() {
		return null_inflow.wake_skew();
	}

	override Frame* frame() {
		return null_inflow.frame();
	}

	override Mat4 inverse_global_frame() {
		return null_inflow.frame.inverse_global_matrix;
	}

	override IV compute_wing_induced_vel_on_blade(immutable Chunk x, immutable Chunk y, immutable Chunk z){
		return null_inflow.compute_wing_induced_vel_on_blade(x, y, z);
	}

	override Inflow_D get_wrapped_inflow(){
		return null_inflow;
	}

}

class WingInflow: Inflow{
	private WI wing_inflow;

	this(PyWingGeometry* _wing, PyWingInputState* _wing_inputs, PyWingLiftSurf* _wing_lift_surf) {
		wing_inflow = new WI(_wing, _wing_inputs, _wing_lift_surf);
	}

	override void update(PyAircraftState* ac_state, PyWake* wake, double dt) {
		wing_inflow.update(*ac_state, *wake, dt);
	}

	override Chunk inflow_at(immutable Chunk x, immutable Chunk y, immutable Chunk z) {
		auto xyz = Vector!(4, Chunk)(0);

		xyz[0][] = x[];
		xyz[1][] = y[];
		xyz[2][] = z[];

		return wing_inflow.inflow_at(xyz);
	}

	override Chunk inflow_at(immutable Vector!(4, Chunk) xyz) {
		return wing_inflow.inflow_at(xyz);
	}

	override IV compute_wing_induced_vel_on_blade(immutable Chunk x, immutable Chunk y, immutable Chunk z){
		return wing_inflow.compute_wing_induced_vel_on_blade(x, y, z);
	}

	override void update_wing_circulation(PyWingState* wing_state){
		wing_inflow.update_wing_circulation(*wing_state);
	}

	override void update_wing_dC_L(PyWingState* wing_state){
		wing_inflow.update_wing_dC_L(*wing_state);
	}

	override Inflow_D get_wrapped_inflow(){
		return wing_inflow;
	}
}

alias PyWakeHistory = opencopter.wake.WakeHistoryT!(ArrayContainer.array);
alias PyWake = opencopter.wake.WakeT!(ArrayContainer.array);
alias PyRotorWake = opencopter.wake.RotorWakeT!(ArrayContainer.array);
alias PyVortexFilament = opencopter.wake.VortexFilamentT!(ArrayContainer.array);
alias PyBWIinputs = opencopter.bwi.TipVortexInteractionT!(ArrayContainer.array);
alias PyBladeVortexInteraction = opencopter.bwi.VortexInteractionT!(ArrayContainer.array);
alias PyShedVortex = opencopter.wake.ShedVortexT!(ArrayContainer.array);
alias PyInteractionPerRotor = opencopter.bwi.VortexInteraction_multiRotorT!(ArrayContainer.array);

alias PyVortexLattice = opencopter.vortexlattice.VortexLatticeT!(ArrayContainer.array);
alias PyWingLiftSurf = opencopter.vortexlattice.WingLiftSurfT!(ArrayContainer.array);
alias PyWingVortexFilament = opencopter.vortexlattice.WingVortexFilamentT!(ArrayContainer.array);
alias PyWingPartLiftingSurf = opencopter.vortexlattice.WingPartLiftingSurfT!(ArrayContainer.array);

alias PyAircraftTimehistory = opencopter.aircraft.AircraftTimehistoryT!(ArrayContainer.array);
alias PyAircraftState = opencopter.aircraft.AircraftStateT!(ArrayContainer.array);
alias PyRotorState = opencopter.aircraft.RotorStateT!(ArrayContainer.array);
alias PyBladeState = opencopter.aircraft.BladeStateT!(ArrayContainer.array);

alias PyAircraft = opencopter.aircraft.AircraftT!(ArrayContainer.array);
alias PyAircraftInputState = opencopter.aircraft.AircraftInputStateT!(ArrayContainer.array);
alias PyRotorGeometry = opencopter.aircraft.RotorGeometryT!(ArrayContainer.array);
alias PyBladeGeometry = opencopter.aircraft.BladeGeometryT!(ArrayContainer.array);
//alias PyFrame = opencopter.aircraft.Frame!(ArrayContainer.array);
alias Frame = opencopter.aircraft.Frame;

alias PyRotorInputState = opencopter.aircraft.RotorInputStateT!(ArrayContainer.array);

alias set_geometry_array = opencopter.aircraft.set_geometry_array;
alias get_geometry_array = opencopter.aircraft.get_geometry_array;
alias get_state_array = opencopter.aircraft.get_state_array;

alias PyWingGeometry = opencopter.aircraft.WingGeometryT!(ArrayContainer.array);
alias PyWingPartGeometry = opencopter.aircraft.WingPartGeometryT!(ArrayContainer.array);
alias PyWingState = opencopter.aircraft.WingStateT!(ArrayContainer.array);
alias PyWingPartState = opencopter.aircraft.WingPartStateT!(ArrayContainer.array);
alias PyWingInputState = opencopter.aircraft.WingInputStateT!(ArrayContainer.array);

alias DWingPartGeometry = opencopter.aircraft.WingPartGeometryT!(ArrayContainer.none);

string get_near_wake_model(ref PyBladeGeometry bg) {
	import std.conv : to;
	return bg.near_wake.model.to!string;
}

double get_near_wake_angle(ref PyBladeGeometry bg) {
	return bg.near_wake.angle;
}

bool get_reversed_tip_vortex(ref PyBladeGeometry bg) {
	return bg.near_wake.reversed_tip_vortex;
}

size_t get_sheet_filaments(ref PyBladeGeometry bg) {
	return bg.near_wake.sheet;
}

size_t get_chord_samples(ref PyBladeGeometry bg) {
	return bg.near_wake.samples;
}

double get_far_wake_distance(ref PyBladeGeometry bg) {
	return bg.near_wake.far_distance;
}

double get_shed_core_radius(ref PyBladeGeometry bg) {
	return bg.near_wake.shed_core;
}

size_t get_num_trailers(ref PyBladeGeometry bg) {
	return bg.near_wake.trailers();
}

void set_twist(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"twist"(data);
}

double[] get_twist(ref PyBladeGeometry bg) {
	return bg.get_geometry_array!"twist";
}

void set_chord(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"chord"(data);
}

double[] get_chord(ref PyBladeGeometry bg) {
	return bg.get_geometry_array!"chord";
}

void set_r(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"r"(data);
}

double[] get_r(ref PyBladeGeometry bg) {
	return bg.get_geometry_array!"r";
}

void set_C_l_alpha(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"C_l_alpha"(data);
}

void set_alpha_0(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"alpha_0"(data);
}

void set_sweep(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"sweep"(data);
}

void set_xi(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"xi"(data);
}

double[] get_xi(ref PyBladeGeometry bg) {
	return bg.get_geometry_array!"xi";
}

double[] get_thickness(ref PyBladeGeometry bg) {
	return bg.get_geometry_array!"thickness";
}

void set_thickness(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"thickness"(data);
}

void set_xi_p(ref PyBladeGeometry bg, double[] data) {
	bg.set_geometry_array!"xi_p"(data);
}

void set_wing_chord(ref PyWingPartGeometry wg, double[] data) {
	wg.set_geometry_array!"chord"(data);
}

void set_wing_twist(ref PyWingPartGeometry wg, double[] data) {
	wg.set_geometry_array!"twist"(data);
}

void set_wing_sweep(ref PyWingPartGeometry wg, double[] data) {
	wg.set_geometry_array!"sweep"(data);
}

void set_wing_y_span(ref PyWingPartGeometry wg, double[] data){
	wg.set_geometry_array!"y_span"(data);
}

double[] get_wing_aoa(ref PyWingState wing){
	return wing.get_wing_state_array!"aoa";
}

double[] get_wing_dC_L(ref PyWingState wing){
	return wing.get_wing_state_array!"dC_L";
}

double[] get_wing_dC_M(ref PyWingState wing){
	return wing.get_wing_state_array!"dC_M";
}

double[][] get_wing_u_p(ref PyWingPartState wing){
	return wing.get_wing_state_matrix!"ctrl_pt_up";
}

double[][] get_wing_u_t(ref PyWingPartState wing){
	return wing.get_wing_state_matrix!"ctrl_pt_ut";
}

double[][] get_wing_ctrl_pt_aoa(ref PyWingPartState wing){
	return wing.get_wing_state_matrix!"ctrl_pt_aoa";
}

double[][] get_wing_A_kl(ref PyWingPartLiftingSurf wing_part){
	return wing_part.get_wls_state_matrix!"A_kl";	
}

double[][] get_wing_circulation(ref PyWingPartLiftingSurf wing_part){
	return wing_part.get_wls_state_matrix!"gamma";
}

double[] get_dC_T(ref PyBladeState blade) {
	return blade.get_state_array!"dC_T";
}

double[] get_dC_N(ref PyBladeState blade) {
	return blade.get_state_array!"dC_N";
}

double[] get_dC_c(ref PyBladeState blade) {
	return blade.get_state_array!"dC_c";
}

// Nitya, 09.16
double[] get_x(ref PyBladeState blade) {
	return blade.get_state_array!"x";
}

double[] get_y(ref PyBladeState blade) {
	return blade.get_state_array!"y";
}

void fill_dC_N(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_N"(data);
}

void fill_dC_c(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_c"(data);
}

void fill_dC_D(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_D"(data);
}

void fill_dC_Db(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_Db"(data);
}

void fill_dynamic_dC_Db_profile(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dynamic_dC_Db_profile"(data);
}

void fill_dynamic_dC_Db_induced(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dynamic_dC_Db_induced"(data);
}

void fill_dC_Dbf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_Db"(data);
}

void fill_dC_Nf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_N"(data);
}

void fill_dC_cf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_c"(data);
}

void fill_dC_Df(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_D"(data);
}

void fill_dC_Tf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_T"(data);
}

void fill_dC_Td(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_T"(data);
}

void fill_dC_Qf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dC_Q"(data);
}

void fill_dC_Qd(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_Q"(data);
}

double[] get_dC_Q(ref PyBladeState blade) {
	return blade.get_state_array!"dC_Q";
}

double[] get_dC_L(ref PyBladeState blade) {
	return blade.get_state_array!"dC_L";
}

double[] get_dC_D(ref PyBladeState blade) {
	return blade.get_state_array!"dC_D";
}

double[] get_aoa(ref PyBladeState blade) {
	return blade.get_state_array!"aoa";
}

double[] get_theta(ref PyBladeState blade) {
	return blade.get_state_array!"theta";
}

void fill_aoad(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"aoa"(data);
}

void fill_aoa_effd(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"aoa_eff"(data);
}

void fill_aoaf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"aoa"(data);
}

void fill_u_rd(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"u_r"(data);
}

void fill_dC_R(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dC_R"(data);
}

void fill_u_td(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"u_t"(data);
}

void fill_u_tf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"u_t"(data);
}

void fill_u_pd(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"u_p"(data);
}

void fill_u_pf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"u_p"(data);
}

void fill_dynamic_u_pd(ref PyBladeState blade, double[] data) {
	return blade.get_state_array!"dynamic_u_p"(data);
}

void fill_dynamic_u_pf(ref PyBladeState blade, float[] data) {
	return blade.get_state_array!"dynamic_u_p"(data);
}

double[] get_gamma(ref PyBladeState blade) {
	return blade.get_state_array!"gamma";
}

double[] get_u_p(ref PyBladeState blade) {
	return blade.get_state_array!"u_p";
}

double[] get_dynamic_u_p(ref PyBladeState blade) {
	return blade.get_state_array!"dynamic_u_p";
}

double[] get_u_t(ref PyBladeState blade) {
	return blade.get_state_array!"u_t";
}

double[] get_inflow_angle(ref PyBladeState blade) {
	return blade.get_state_array!"inflow_angle";
}

double[] get_aoa_eff(ref PyBladeState blade) {
	return blade.get_state_array!"aoa_eff";
}

double[] get_d_gamma(ref PyBladeState blade) {
	return blade.get_state_array!"d_gamma";
}

size_t[] get_interactionPt_wake_idx(ref PyBWIinputs VortexInteraction) {
	return opencopter.bwi.get_interaction_points!"wake_idx"(VortexInteraction);
}

void fill_interactionPt_wake_idx(ref PyBWIinputs VortexInteraction, size_t[] outArray) {
	return opencopter.bwi.fill_indexArray!"wake_idx"(VortexInteraction, outArray);
}

size_t[] get_interactionPt_bladeSec_idx(ref PyBWIinputs VortexInteraction) {
	return opencopter.bwi.get_interaction_points!"bladeSec_idx"(VortexInteraction);
}

void fill_interactionPt_bladeSec_idx(ref PyBWIinputs VortexInteraction, size_t[] outArray) {
	return opencopter.bwi.fill_indexArray!"bladeSec_idx"(VortexInteraction, outArray);
}

double[][] get_interaction_point_r_blade(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_directionVec!("r_blade")(VortexInteraction);
}

double[][] get_interaction_point_r_blade_v(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_directionVec!("r_blade_v")(VortexInteraction);
}

double[][] get_interaction_point_blade_normal(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_directionVec!("normal")(VortexInteraction);
}

double[][] get_interaction_point_r_vortex(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_directionVec!("r_vortex")(VortexInteraction);
}

void fill_interaction_point_r_blade(ref PyBWIinputs VortexInteraction, double[][] outArray) {
 	return opencopter.bwi.fill_interaction_point_directionVec!("r_blade")(VortexInteraction, outArray);
}

void fill_interaction_point_r_blade_v(ref PyBWIinputs VortexInteraction, double[][] outArray) {
 	return opencopter.bwi.fill_interaction_point_directionVec!("r_blade_v")(VortexInteraction, outArray);
}

void fill_interaction_point_blade_normal(ref PyBWIinputs VortexInteraction, double[][] outArray) {
 	return opencopter.bwi.fill_interaction_point_directionVec!("normal")(VortexInteraction, outArray);
}

void fill_interaction_point_r_vortex(ref PyBWIinputs VortexInteraction, double[][] outArray) {
 	return opencopter.bwi.fill_interaction_point_directionVec!("r_vortex")(VortexInteraction, outArray);
}

double[] get_interaction_point_gamma_w(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"gamma_w"(VortexInteraction);
}

double[] get_interaction_point_secLen(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"secLen"(VortexInteraction);
}

double[] get_interaction_point_r_c(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"r_c"(VortexInteraction);
}

double[] get_interaction_point_miss_dist(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"miss_dist"(VortexInteraction);
}

double[] get_interaction_point_gamma_sec(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"gamma_sec"(VortexInteraction);
}

double[] get_interaction_point_C_d(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"C_d"(VortexInteraction);
}

double[] get_interaction_point_l(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"l"(VortexInteraction);
}


void fill_interaction_point_gamma_w(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"gamma_w"(VortexInteraction, outArray);
}

void fill_interaction_point_secLen(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"secLen"(VortexInteraction, outArray);
}
void fill_interaction_point_r_c(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"r_c"(VortexInteraction, outArray);
}
void fill_interaction_point_miss_dist(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"miss_dist"(VortexInteraction, outArray);
}
void fill_interaction_point_gamma_sec(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"gamma_sec"(VortexInteraction, outArray);
}
void fill_interaction_point_C_d(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"C_d"(VortexInteraction, outArray);
}
void fill_interaction_point_l(ref PyBWIinputs VortexInteraction, double[] outArray) {
 	return opencopter.bwi.fill_interaction_point_components!"l"(VortexInteraction, outArray);
}

/*double[] get_interaction_point_TKE(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_interaction_point_components!"TKE"(VortexInteraction);
}*/

// If we want to output the BWI stuff for the entire wake history

/* 
double[] get_BWIinputs_gamma_w(ref PyBWIinputs VortexInteraction) {
	return opencopter.bwi.get_BWIinputs!"gamma_w"(VortexInteraction);
}

double[] get_BWIinputs_missDist(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs!"miss_dist"(VortexInteraction);
}

double[] get_BWIinputs_r_blade_x(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_blade","x")(VortexInteraction);
}

double[] get_BWIinputs_r_blade_y(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_blade","y")(VortexInteraction);
}

double[] get_BWIinputs_r_blade_z(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_blade","z")(VortexInteraction);
}

double[] get_BWIinputs_r_vortex_y(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_vortex","y")(VortexInteraction);
}

double[] get_BWIinputs_r_vortex_z(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_vortex","z")(VortexInteraction);
}

double[] get_BWIinputs_r_vortex_x(ref PyBWIinputs VortexInteraction) {
 	return opencopter.bwi.get_BWIinputs_directionVec!("r_vortex","x")(VortexInteraction);
} 
*/

double[] get_wake_x_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"x"(filament);
}

double[] get_wake_y_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"y"(filament);
}

double[] get_wake_z_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"z"(filament);
}

double[] get_wake_gamma_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"gamma"(filament);
}

double[] get_wake_r_c_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"r_c"(filament);
}

double[] get_wake_v_z_component(ref PyVortexFilament filament) {
	return opencopter.wake.get_wake_component!"v_z"(filament);
}


void fill_wake_x_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"x"(filament, data);
}

void fill_wake_y_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"y"(filament, data);
}

void fill_wake_z_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"z"(filament, data);
}

void fill_wake_gamma_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"gamma"(filament, data);
}

void fill_wake_r_c_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"r_c"(filament, data);
}

void fill_wake_v_z_component(ref PyVortexFilament filament, double[] data) {
	return opencopter.wake.get_wake_component!"v_z"(filament, data);
}

void fill_wake_xyz_rotor_frame(ref PyRotorGeometry rotor, ref PyVortexFilament filament, double[] x, double[] y, double[] z) {
	opencopter.wake.fill_wake_xyz_rotor_frame(rotor, filament, x, y, z);
}

void set_blade_pitch(ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx, double pitch) {
	ac_input.rotor_inputs[rotor_idx].blade_pitches[blade_idx] = pitch;
}

/++
 +	Set a blade's elastic twist, in radians, one value per spanwise element
 +	from root to tip. It adds to the geometric twist of each section. The
 +	first call allocates the blade's per-station twist input.
 +/
void set_blade_twist_deflection(ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx, double[] twist) {
	// The containers index by value; write through their backing slices.
	set_station_input(ac_input.rotor_inputs.data[rotor_idx].blade_inputs.data[blade_idx].twist_deflection, twist);
}

/// Set the rate of a blade's elastic twist, in rad/s, as set_blade_twist_deflection sets the twist.
void set_blade_twist_rate(ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx, double[] rate) {
	set_station_input(ac_input.rotor_inputs.data[rotor_idx].blade_inputs.data[blade_idx].twist_rate, rate);
}

/// Set a blade's feathering rate, in rad/s, nose up positive.
void set_blade_pitch_rate(ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx, double rate) {
	ac_input.rotor_inputs.data[rotor_idx].blade_inputs.data[blade_idx].pitch_rate = rate;
}

private void set_station_input(ref Chunk[] station_input, double[] values) {
	immutable num_chunks = (values.length + chunk_size - 1)/chunk_size;
	if(station_input.length != num_chunks) station_input = new Chunk[num_chunks];
	foreach(chunk_idx, ref chunk; station_input) {
		foreach(i; 0..chunk_size) {
			immutable idx = chunk_idx*chunk_size + i;
			chunk[i] = idx < values.length ? values[idx] : 0.0;
		}
	}
}

double get_blade_pitch(ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx) {
	return ac_input.rotor_inputs[rotor_idx].blade_pitches[blade_idx];
}

double get_blade_azimuth(ref PyAircraft ac, ref PyAircraftInputState ac_input, size_t rotor_idx, size_t blade_idx) {
	return ac_input.rotor_inputs[rotor_idx].azimuth + ac.rotors[rotor_idx].blades[blade_idx].azimuth_offset;
}

string FrameType_aircraft() {
	return opencopter.aircraft.FrameType.aircraft.to!string;
}

string FrameType_connection() {
	return opencopter.aircraft.FrameType.connection.to!string;
}

string FrameType_rotor() {
	return opencopter.aircraft.FrameType.rotor.to!string;
}

string FrameType_blade() {
	return opencopter.aircraft.FrameType.blade.to!string;
}

string FrameType_wing() {
	return opencopter.aircraft.FrameType.wing.to!string;
}

void step(PyAircraftState* ac_state, PyAircraft* aircraft, PyAircraftInputState* ac_input_state, PyWakeHistory* wake_history, Atmosphere* atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
	//void step(ArrayContainer AC = ArrayContainer.None)(ref AircraftStateT!AC ac_state, ref AircraftT!AC aircraft, ref AircraftInputStateT!AC ac_input_state, ref WakeHistoryT!AC wake_history, immutable Atmosphere atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
	opencopter.bladeelement.step(*ac_state, *aircraft, *ac_input_state, *wake_history, *atmo, iteration, dt, trackBWIevents, converged);
}

// void step(PyAircraftState* ac_state, PyAircraft* aircraft, PyAircraftInputState* ac_input_state, Inflow[] inflows, PyWakeHistory* wake_history, Atmosphere* atmo, size_t iteration, double dt, bool trackBWIevents, bool converged) {
// 	opencopter.bladeelement.step(*ac_state, *aircraft, *ac_input_state, inflows, *wake_history, *atmo, iteration, dt, trackBWIevents, converged);
// }

void set_wing_vortex_geometry(PyWingLiftSurf* wing_lift_surf, PyWingGeometry* wing, size_t spanwise_chunks, size_t chordwise_nodes){
	opencopter.vortexlattice.set_wing_vortex_geometry(wing_lift_surf, wing, spanwise_chunks, chordwise_nodes);
}

void set_wing_ctrl_pt_geometry(PyWingGeometry* wing, size_t spanwise_nodes, size_t chordwise_nodes, double camber){
	opencopter.aircraft.set_wing_ctrl_pt_geometry(wing, spanwise_nodes, chordwise_nodes, camber);
}

opencopter.vtk.VtkRotor build_base_vtu_rotor(PyRotorGeometry* rotor) {
	return opencopter.vtk.build_base_vtu_rotor(rotor);
}

void write_rotor_vtu(string base_filename, size_t iteration, size_t rotor_idx, opencopter.vtk.VtkRotor rotor, PyRotorState* rotor_state, PyRotorGeometry* rotor_geom) {
	opencopter.vtk.write_rotor_vtu(base_filename, iteration, rotor_idx, rotor, rotor_state, rotor_geom);
}

opencopter.vtk.VtkRotorSurface build_base_vtu_rotor_surface(PyRotorGeometry* rotor, double[] contour_x, double[] contour_z) {
	return opencopter.vtk.build_base_vtu_rotor_surface(rotor, contour_x, contour_z);
}

void write_rotor_surface_vtu(string base_filename, size_t iteration, size_t rotor_idx, opencopter.vtk.VtkRotorSurface surface, PyRotorState* rotor_state, PyRotorGeometry* rotor_geom) {
	opencopter.vtk.write_rotor_surface_vtu(base_filename, iteration, rotor_idx, surface, rotor_state, rotor_geom);
}

void write_rotors_vtu(string base_filename, size_t iteration, opencopter.vtk.VtkRotor[] rotors, PyAircraftState* ac_state, PyAircraft* aircraft) {
	foreach(r_idx; 0..aircraft.rotors.length()) {
		opencopter.vtk.write_rotor_vtu(base_filename, iteration, r_idx, rotors[r_idx], ac_state.rotor_states[r_idx], aircraft.rotors[r_idx]);
	}
}

opencopter.vtk.VtkWing build_base_vtu_wing(PyWingGeometry* wing){
	return opencopter.vtk.build_base_vtu_wing(wing);
}

void write_wing_vtu(string base_filename, size_t iteration, size_t wing_idx, opencopter.vtk.VtkWing wing, PyWingState* wing_state, PyWingGeometry* wing_geom){
	opencopter.vtk.write_wing_vtu(base_filename, iteration, wing_idx, wing, wing_state, wing_geom);
}

opencopter.vtk.VtkWake build_base_vtu_wake(PyWake* wake) {
	return opencopter.vtk.build_base_vtu_wake(wake);
}

void write_wake_vtu(string base_filename, size_t iteration, opencopter.vtk.VtkWake vtk_wake, PyWake* wake) {
	opencopter.vtk.write_wake_vtu(base_filename, iteration, vtk_wake, wake);
}

opencopter.vtk.VtkWingWake build_base_vtu_wing_wake(PyWingGeometry* wing, PyWingLiftSurf* wing_lift_surf){
	return opencopter.vtk.build_base_vtu_wing_wake(wing, wing_lift_surf);
}

void write_wing_wake_vtu(string base_filename, size_t iteration, size_t wing_idx,  opencopter.vtk.VtkWingWake wing_wake, PyWingGeometry* wing_geom, PyWingLiftSurf* wing_lift_surf, PyWingInputState wing_input){
	opencopter.vtk.write_wing_wake_vtu(base_filename, iteration, wing_idx, wing_wake, wing_geom, wing_lift_surf, wing_input);
}
void write_wake_field_vtu(string filename, PyAircraftState ac_state, PyWake wake, Vec3 delta, Vec3 starts, size_t num_x, size_t num_y, size_t num_z) {
	opencopter.vtk.write_wake_field_vtu(filename, ac_state, wake, delta, starts, num_x, num_y, num_z);
}

void write_inflow_vtu(string filename, PyAircraftState ac_state, PyWake wake, Vec3 delta, Vec3 starts, size_t num_x, size_t num_y, size_t num_z) {
	opencopter.vtk.write_inflow_vtu(filename, ac_state, wake, delta, starts, num_x, num_y, num_z);
}

void wrap_array(T)() {
	static if(isBasicType!T) {
		wrap_struct!(
			Array!T,
			OpIndex!(),
			OpIndexAssign!(T, size_t),
			Def!(Array!(T).next),
			Def!(Array!(T).__iter__),
			Def!(Array!(T).__len__),
			Def!(Array!(T).len),
			Def!(Array!(T).length),
			Repr!(Array!(T).toString)
		);

		ex_python_to_d((PyObject* o) {
			auto size = PyList_Size(o);
			auto arr = Array!(T)(size.to!size_t);

			foreach(idx; 0..size) {
				auto item = PyList_GetItem(o, idx.to!Py_ssize_t);
				arr[idx] = python_to_d!(T)(cast(PyObject*)item);
			}
			return arr;
		});
	} else {
		wrap_struct!(
			Array!T,
			OpIndex!(),
			OpIndexAssign!(T*, size_t),
			Def!(Array!(T).next),
			Def!(Array!(T).__iter__),
			Def!(Array!(T).__len__),
			Def!(Array!(T).len),
			Def!(Array!(T).length),
			Repr!(Array!(T).toString)
		);

		ex_python_to_d((PyObject* o) {
			
			auto size = PyList_Size(o);
			auto arr = Array!(T)(size.to!size_t);

			foreach(idx; 0..size) {
				auto item = PyList_GetItem(o, idx.to!Py_ssize_t);
				arr[idx] = python_to_d!(T*)(cast(PyObject*)item);
			}
			return arr;
		});
	}
}

IV compute_wake_induced_velocities(ref PyWake wake, immutable Chunk x, immutable Chunk y, immutable Chunk z, ref PyAircraftState ac_state, size_t rotor_idx, bool single_rotor = false) {
	return opencopter.wake.compute_wake_induced_velocities(wake, x, y, z, ac_state, rotor_idx, 0.to!size_t, single_rotor);
}

PyAircraftState* CreateAircraftState(size_t num_rotors, size_t[] num_blades, size_t num_elements, size_t num_wings, size_t[] num_wing_parts, size_t num_span_nodes, size_t num_chord_nodes, PyAircraft* ac, Inflow[] rotor_inflows, Inflow[] wing_inflows, double[] direction) {
	auto oc_rotor_inflows = rotor_inflows.map!(a => a.get_wrapped_inflow()).array;
	auto oc_wing_inflows = wing_inflows.map!(a => a.get_wrapped_inflow()).array;
	return new PyAircraftState(num_rotors, num_blades, num_elements, num_wings, num_wing_parts, num_span_nodes, num_chord_nodes, *ac, oc_rotor_inflows, oc_wing_inflows, direction);
}

void compute_blade_vectors(ref PyBladeGeometry blade) {
	opencopter.aircraft.compute_blade_vectors(blade);
}

Mat4 Mat4_identity() {
	return Mat4.identity();
}

Mat3 Mat3_identity() {
	return Mat3.identity();
}

/*Mat4 get_local_matrix(ref Frame comp_frame){
	return comp_frame.local_matrix;
}

Mat4 get_global_matrix(ref Frame comp_frame){
	return comp_frame.global_matrix;
}*/

alias PyWingLoc = opencopter.aircraft.geometry.Location;

struct Location{
	private PyWingLoc loc;

	string toString(){
		return loc;
	}
}

Location location_right_wing(){
	return Location(opencopter.aircraft.Location.right);
}

Location location_left_wing(){
	return Location(opencopter.aircraft.Location.left);
}

PyWingPartGeometry build_wing_part_geometry(size_t span_elements, size_t chordwise_nodes, Vec3 wing_root_origin, double average_chord, double wing_root_chord, double wing_tip_chord, double le_sweep_angle, double te_sweep_angle, double wing_span, Location Pyloc){
	auto loc = Pyloc.loc;
	auto wing_part = PyWingPartGeometry(span_elements, chordwise_nodes, wing_root_origin, average_chord, wing_root_chord, wing_tip_chord, le_sweep_angle, te_sweep_angle, wing_span, loc);

	return wing_part;
}
//add wing_induced velocities

extern(C) void PydMain() {
	import std.stdio : writeln;

	def!set_blade_pitch;
	def!get_blade_pitch;
	def!set_blade_twist_deflection;
	def!set_blade_pitch_rate;
	def!set_blade_twist_rate;
	def!get_blade_azimuth;

	def!(create_aircraft_from_vsp!(ArrayContainer.array));

	def!FrameType_aircraft;
	def!FrameType_connection;
	def!FrameType_rotor;  // Nitya: I don't understand this syntax
	def!FrameType_blade;
	def!FrameType_wing;

	def!(Mat4_identity);
	def!(Mat3_identity);

	//def!(get_local_matrix);
	//def!(get_global_matrix);

	def!(compute_blade_vectors);

	def!(compute_wake_induced_velocities);

	def!(CreateAircraftState);

	def!(chunk_size, Docstring!q{
		Returns the chunk size used by the internal data structures
	});

	def!(build_base_vtu_rotor, Docstring!q{
		Construct and allocate all required data for a :class:`VtkRotor`.

		:param rotor: An instance of a :class:`RotorGeometry` object
		:return: An initialized :class:`VtkRotor` object
	});
	def!(write_rotor_vtu, Docstring!q{
		Takes the :class:`RotorState` and :class:`RotorInput` data, converts it a :class:`VtkRotor`,
		and saves it to a vtu file.

		The filaname that the data is saved to is constructed by the function such that::

			filename = base_filename + "_" + rotor_idx + "_" + iteration + ".vtu"

		This ensures that timeseries files can be iterpreted by paraview correctly

		.. caution::
			
			This function has a relatively high runtime cost, use sparingly

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param rotor_idx: The index of the rotor being saved
		:param vtk_rotor: The :class:`VtkRotor` object to save out
		:param rotor_state: The :class:`RotorState` object containing the rotor state data to save
		:param rotor_geom: the :class:`RotorGeometry` object containing the rotor position data
	});

	def!(build_base_vtu_rotor_surface, Docstring!q{
		Set up the surface of the blades of a rotor, to draw them with their chord, thickness,
		pitch and flapping. The aerodynamics does not use it.

		:param rotor: An instance of a :class:`RotorGeometry` object
		:param contour_x: Chordwise positions of the points around a section, over the chord: from the
			trailing edge (1) over the upper surface to the leading edge (0) and back along the lower surface
		:param contour_z: Heights of those points over the chord, for each point of each element of each
			blade, in one list with the points fastest
		:return: An initialized :class:`VtkRotorSurface` object
	});
	def!(write_rotor_surface_vtu, Docstring!q{
		Save the surface of the blades of a rotor to base_filename + "_" + rotor_idx + "_" + iteration + ".vtu"

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param rotor_idx: The index of the rotor being saved
		:param surface: The :class:`VtkRotorSurface` object to save out
		:param rotor_state: The :class:`RotorState` object containing the rotor state data to save
		:param rotor_geom: the :class:`RotorGeometry` object of the rotor
	});

	def!(write_rotors_vtu, Docstring!q{
		Takes the :class:`AircraftState` and :class:`AircraftInput` data, converts it :class:`VtkRotor`s,
		and saves it to a vtu file.

		The filaname that the data is saved to is constructed by the function such that::

			filename = base_filename + "_" + rotor_idx + "_" + iteration + ".vtu"

		This ensures that timeseries files can be iterpreted by paraview correctly

		.. caution::
			
			This function has a relatively high runtime cost, use sparingly

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param rotor_idx: The index of the rotor being saved
		:param vtk_rotor: The :class:`VtkRotor[]` objects to save out
		:param rotor_state: The :class:`AircraftState` object containing the rotor state data to save
		:param rotor_geom: the :class:`Aircraft` object containing the rotor position data
	});

	def!(build_base_vtu_wing_wake, Docstring!q{
		Construct and allocate all required data for a :class:`VtkWingWake`.

		:param wing;: An instance of a :class:`WingGeometry` object
		:param wing_lift_surf: An istance of a : class: `WingLiftSurf` object

		:return: An initialized :class:`VtkWing` object
	});

	def!(write_wing_wake_vtu, Docstring!q{
		Takes the :class:`WingGeometry` and :class:`WingLiftSurf` data, converts it a :class:`VtkWingWake`,
		and saves it to a vtu file.

		The filaname that the data is saved to is constructed by the function such that::

			filename = base_filename + "_" + rotor_idx + "_" + iteration + ".vtu"

		This ensures that timeseries files can be iterpreted by paraview correctly

		.. caution::
			
			This function has a relatively high runtime cost, use sparingly

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param wing_idx: The index of the wing being saved
		:param vtk_wing_wake: The :class:`VtkWingWake` object to save out
		:param wing_geom: The :class:`WingGeometry` object containing the wing geometric data to save
		:param wing_lift_surf: the :class:`WingLiftSurf` object containing vortex structure representing wing
		:param wing_input: The :class`WingInputState` object containgin the wing input data
	});

	def!(build_base_vtu_wing, Docstring!q{
		Construct and allocate all required data for a :class:`VtkWing`.

		:param rotor: An instance of a :class:`WingGeometry` object
		:return: An initialized :class:`VtkWing` object
	});

	def!(write_wing_vtu, Docstring!q{
		Takes the :class:`WingState` and :class:`WingInput` data, converts it a :class:`WingRotor`,
		and saves it to a vtu file.

		The filaname that the data is saved to is constructed by the function such that::

			filename = base_filename + "_" + rotor_idx + "_" + iteration + ".vtu"

		This ensures that timeseries files can be iterpreted by paraview correctly

		.. caution::
			
			This function has a relatively high runtime cost, use sparingly

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param rotor_idx: The index of the rotor being saved
		:param vtk_rotor: The :class:`VtkWing` object to save out
		:param rotor_state: The :class:`WingState` object containing the rotor state data to save
		:param rotor_input: the :class:`WingInput` object containing the rotor position data
	});

	def!(build_base_vtu_wake, Docstring!q{
		Construct and allocate all required data for a :class:`VtkWake`.

		:param wake: An instance of a :class:`Wake` object
		:return: An initialized :class:`VtkWake` object
	});
	def!(write_wake_vtu, Docstring!q{
		Takes the :class:`Wake` data, converts it a :class:`VtkWake`,
		and saves it to several vtu files. For each blade there is one file for its tip vortex,
		one for its shed wake, and one for each of its other trailed filaments.

		The filanames that the data is saved to is constructed by the function such that::

			tip_vortex_filename = base_filename + "_" + rotor_idx + "_" + blade_idx + iteration + ".vtu"
			
			shed_wake_filename = base_filename + "_shed_" + rotor_idx + "_" + blade_idx + iteration + ".vtu"

		This ensures that timeseries files can be iterpreted by paraview correctly

		.. caution::
			
			This function has a very high runtime cost, use sparingly

		:param base_filename: The filename to save the data to
		:param iteration: The iteration of the saved data
		:param vtk_wake: The :class:`VtkWake` object to save out
		:param wake: The :class:`Wake` object containing the wake data
	});

	def!(write_wake_field_vtu, Docstring!q{
		Writes the induced velocity the loads see to a vtu file, on a grid of
		points: every source but the freestream, the rotors by Biot-Savart of
		their filaments.

		.. caution::
			
			This function has a very high runtime cost, use sparingly

		:param filename: The filename to save the data to
		:param ac_state: The aircraft state object to save
		:param wake: The :class:`Wake` object containing the wake data
	});

	def!(basic_aircraft_rotor_dynamics, Docstring!q{
		Update all rotor azimuthal positions using a basic dynamics equation with simple
		forward Euler integration:

		:math:`\frac{\mathrm{d}\psi}{\mathrm{d}t} = \Omega + \dot\Omega \Delta t`
		
		:param input_state: The :class:`AircraftInputState` to update
		:param dt: The current time step size
	});

	def!(basic_single_rotor_dynamics, Docstring!q{
		Updates a single rotor azimuthal positions using a basic dynamics equation with simple
		forward Euler integration:

		:math:`\frac{\mathrm{d}\psi}{\mathrm{d}t} = \Omega + \dot\Omega \Delta t`
		
		:param input_state: The :class:`RotorInputState` to update
		:param dt: The current time step size
	});

	def!(opencopter.aircraft.generate_radius_points, Docstring!q{
		Generate a list of spanwise radial stations with the appropriate spacing

		.. attention::

			As we use different internal representation the size of the returned array
			may be different than the requested size so that it is a multipe of :func:`chunk_size`.

		:param n_sections: The desired number of radial stations.
		:return: The list of radial stations. The length of this list may be different than n_sections
	});

	def!(opencopter.aircraft.generate_spanwise_control_points, Docstring!q{
		Generate list of spanwise control points with the appropriate spacing

		.. attention::

		As we use different internal representation the size of the returned array
		may be different than the requested size so that it is a multipe of :func:`chunk_size`.

		:param n_sections: The desired number of spanwise control points.
		:return: The list of radial stations. The length of this list may be different than n_sections
	});

	def!(generate_spanwise_vortex_nodes, Docstring!q{
		Generate matrix of wing vortex nodes with the appropriate spacing

		.. attention::

		As we use different internal representation the size of the returned array
		may be different than the requested size so that it is a multipe of :func:`chunk_size`.

		:param n_sections: The desired number of spanwise vortex nodes.
		:return: The list of radial stations. The length of this list may be different than n_sections
	});

	def!(set_wing_vortex_geometry, Docstring!q{
		Generate list of spanwise vortex nodes with the appropriate spacing

		.. attention::

		As we use different internal representation the size of the returned array
		may be different than the requested size so that it is a multipe of :func:`chunk_size`.

		:param n_sections: The desired number of spanwise vortex nodes.
		:return: The list of radial stations. The length of this list may be different than (span_elements x chord_elements)
	});

	def!(set_wing_ctrl_pt_geometry, Docstring!q{
		Generate matrix of wing control points with the appropriate spacing

		.. attention::

		As we use different internal representation the size of the returned array
		may be different than the requested size so that it is a multipe of :func:`chunk_size`.

		:param n_sections: The desired number of spanwise vortex nodes.
		:return: The list of radial stations. The length of this list may be different than (span_elements x chord_elements)
	});

	def!(get_near_wake_model, Docstring!q{The bound-circulation model of a :class:`BladeGeometry`, "near_wake".});
	def!(get_near_wake_angle, Docstring!q{The near-wake length of a :class:`BladeGeometry`, in radians of rotation.});
	def!(get_shed_core_radius, Docstring!q{The core radius of the shed vortices of a :class:`BladeGeometry`, in average chords, after applying the default.});
	def!(get_reversed_tip_vortex, Docstring!q{Whether a :class:`BladeGeometry` trails a second, opposite tip vortex where its tip is loaded the other way from the circulation peak.});
	def!(get_sheet_filaments, Docstring!q{Filaments that carry the outboard vortex sheet of a :class:`BladeGeometry` as it rolls up, after applying the default.});
	def!(get_chord_samples, Docstring!q{Points across the chord at which a :class:`BladeGeometry` takes the velocity of the trailed vortices, after applying the default.});
	def!(get_far_wake_distance, Docstring!q{Distance in average chords past which the trailed vortices of a :class:`BladeGeometry` act lumped, after applying the default.});
	def!(get_num_trailers, Docstring!q{Trailed vortices per blade, after applying the default.});

	def!(set_twist, Docstring!q{
		Set the spanwise twist distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of twist angles (in radians) for each radial station
	});

	def!(get_twist, Docstring!q{
		Get the spanwise twist distribution of a :class:`BladeGeometry`

		:param bg: :class:`BladeGeometry` object get twist from.
	});

	def!(set_chord, Docstring!q{
		Set the spanwise chord distribution (non-dimensional) of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of chord lengths (non-dimensional) for each radial station
	});

	def!(get_chord, Docstring!q{
		Get the spanwise chord distribution (non-dimensional) of a :class:`BladeGeometry`

		:param bg: :class:`BladeGeometry` object get chord from.
	});

	def!(get_r, Docstring!q{
		Get the spanwise radial station distribution (non-dimensional) of a :class:`BladeGeometry`

		:param bg: :class:`BladeGeometry` object get radial stations from.
	});

	def!(set_r, Docstring!q{
		Set the spanwise radial stations (non-dimensional) of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of radial stations
	});
	
	def!(set_C_l_alpha, Docstring!q{
		Set the spanwise lift curve slope (:math:`C_{L_{\alpha}}`)(per radian) distribution of a
		:class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of lift curve slope (per radians) for each radial station
	});
	
	def!(set_alpha_0, Docstring!q{
		Set the spanwise 0 lift angle (:math:`\alpha_0`)(in radians) distribution of a
		:class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of :math:`\alpha_0` (in radians) for each radial station
	});

	def!(set_sweep, Docstring!q{
		Set the spanwise sweep angle (in radians) distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply sweep to.
		:param data: List of sweep angles (in radians) for each radial station, atan(dxi/dr) as
			:func:`sweep_from_quarter_chord` gives them
	});

	def!(set_xi, Docstring!q{
		Set the spanwise quarter chord position distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply the offsets to.
		:param data: List of offsets over the rotor radius along y of the blade frame, for each radial station.
			Set the sweep as well
	});

	def!(set_thickness, Docstring!q{
		Set the spanwise thickness position distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply the thickness to.
		:param data: List of thicknesses over the chord for each radial station
	});

	def!(get_thickness, Docstring!q{
		Get the spanwise thickness position distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
	});

	def!(get_xi, Docstring!q{
		Get the spanwise quarter chord distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
	});

	def!(set_xi_p, Docstring!q{
		Set the spanwise quarter chord derivative position distribution of a :class:`BladeGeometry`
		from a linear array. It is not used: the slope of the quarter chord is taken from :func:`set_sweep`.

		:param bg: :class:`BladeGeometry` object to apply the derivative to.
		:param data: List of dxi/dr for each radial station
	});

	def!(opencopter.aircraft.sweep_from_quarter_chord, Docstring!q{
		Sweep angle (in radians) of the quarter-chord line at each station, atan(dxi/dr): positive
		where it turns toward +y of the blade frame going outboard. That is the leading edge for
		counter-clockwise rotation, so it is negative at a swept-back tip, and the trailing edge for
		clockwise rotation.

		:param r: spanwise radial stations
		:param xi: offset of the quarter chord along y of the blade frame, over the rotor radius
		:return: List of sweep angles, as :func:`set_sweep` takes them
	});

	def!(get_dC_N, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise normal force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_N` from
		:return: List of spanwise :math:`dC_N` values
	});

	def!(fill_dC_N, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise normal force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_N` from
		:return: List of spanwise :math:`dC_N` values
	});

	def!(fill_dC_Nf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise normal force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_N` from
		:return: List of spanwise :math:`dC_N` values
	});

	def!(get_dC_c, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_c` from
		:return: List of spanwise :math:`dC_c` values
	});

	// Nitya, 09.16

	def!(get_x, double[] function(ref PyBladeState), Docstring!q{
		Extract blade x coordinate.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`x` from
		:return: List of spanwise :math:`x` values
	});

	def!(get_y, double[] function(ref PyBladeState), Docstring!q{
		Extract blade x coordinate.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`y` from
		:return: List of spanwise :math:`y` values
	});

	def!(fill_dC_c, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_c` from
		:return: List of spanwise :math:`dC_c` values
	});

	def!(fill_dC_D, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_D` from
		:return: List of spanwise :math:`dC_D` values
	});

	def!(fill_dC_cf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_c` from
		:return: List of spanwise :math:`dC_c` values
	});

	def!(fill_dC_Df, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_D` from
		:return: List of spanwise :math:`dC_D` values
	});

	def!(fill_dC_Db, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Db` from
		:return: List of spanwise :math:`dC_Db` values
	});


	def!(fill_dynamic_dC_Db_profile, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Db` from
		:return: List of spanwise :math:`dC_Db` values
	});

	def!(fill_dynamic_dC_Db_induced, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Db` from
		:return: List of spanwise :math:`dC_Db` values
	});

	def!(fill_dC_Dbf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise chord wise force coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Db` from
		:return: List of spanwise :math:`dC_Db` values
	});

	// functions for setting wing (lifting surface) properties
	def!(set_wing_chord, Docstring!q{
		Set the spanwise chord_distribution (non dimentional) of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply chord to.
		:param data: List of chord length (non-dimentional) for each radial station
	});

	def!(set_wing_twist, Docstring!q{
		Set the spanwise twist angle (in radians) distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply twist to.
		:param data: List of twist angle (in radians) for each radial station
	});

	def!(set_wing_sweep, Docstring!q{
		Set the spanwise sweep angle (in radians) distribution of a :class:`BladeGeometry` from a linear array.

		:param bg: :class:`BladeGeometry` object to apply sweep to.
		:param data: List of sweep (in radians) for each radial station
	});

	def!(set_wing_y_span, Docstring!q{
		Set the spanwise location of a :class:`WingPartGeometry` from a linear array.

		:param wg: :class:`WingPartGeometry` object to apply sweep to.
		:param data: List of span locations
	});

	def!(get_dC_T, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise thrust coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:return: List of spanwise :math:`dC_T` values
	});

	def!(fill_dC_Td, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise thrust coefficient to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_dC_Tf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise thrust coefficient to a linear single precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_dC_Qd, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise torque coefficient to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Q` from
		:param data: numpy slice to fill with :math:`dC_Q` values
	});

	def!(fill_dC_Qf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise torque coefficient to a linear single precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_Q` from
		:param data: numpy slice to fill with :math:`dC_Q` values
	});

	def!(get_dC_Q, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise torque coefficient to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`Cd_Q` from
		:return: List of spanwise :math:`dC_Q` values
	});
	
	def!(get_aoa, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise angle of attack (:math:`{\alpha}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\alpha}` from
		:return: List of spanwise :math:`{\alpha}`
	});

	def!(get_theta, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise angle of attack (:math:`{\theta}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\theta}` from
		:return: List of spanwise :math:`{\theta}`
	});

	def!(fill_aoad, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise angle of attack to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_aoa_effd, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise angle of attack to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_aoaf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise angle of attack to a linear single precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_u_rd, void function(ref PyBladeState, double[]), Docstring!q{
		Extract the spanwise (radial) air velocity of the blade, outward, over the tip speed.

		:param blade_state: the :class:`BladeState` to extract it from
		:param data: numpy slice to fill
	});
	def!(fill_dC_R, void function(ref PyBladeState, double[]), Docstring!q{
		Extract the spanwise in-plane force of the blade, outward, normalised as :math:`dC_T`: the
		force of the flow along the span, if yawed flow is set, and on a swept section the
		spanwise part of its lift and drag.

		:param blade_state: the :class:`BladeState` to extract it from
		:param data: numpy slice to fill
	});
	def!(fill_u_td, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise tangential velocity component to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_u_tf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise tangential velocity component to a linear single precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_u_pd, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise perpendicular velocity component to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_u_pf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise perpendicular velocity component to a linear single precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_dynamic_u_pd, void function(ref PyBladeState, double[]), Docstring!q{
		Extract blade spanwise perpendicular velocity component to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(fill_dynamic_u_pf, void function(ref PyBladeState, float[]), Docstring!q{
		Extract blade spanwise perpendicular velocity component to a linear double precision floating point array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`dC_T` from
		:param data: numpy slice to fill with :math:`dC_T` values
	});

	def!(get_gamma, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise bound circulation (:math:`{\Gamma}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\Gamma}` from
		:return: List of spanwise circulation values
	});

	def!(get_u_p, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise bound circulation (:math:`{u_p}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{u_p}` from
		:return: List of spanwise circulation values
	});

	def!(get_u_t, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise bound circulation (:math:`{u_t}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{u_p}` from
		:return: List of spanwise circulation values
	});

	def!(get_inflow_angle, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise bound circulation (:math:`{\Phi}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\Phi}` from
		:return: List of spanwise circulation values
	});

	def!(get_aoa_eff, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise effective angle of attack (:math:`{\alpha_{eff}}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\alpha_{eff}}` from
		:return: List of spanwise effective angle of attack values
	});

	def!(get_d_gamma, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise change in bound circulation (:math:`{\Delta}`:math:`{\Gamma}`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`{\Delta}`:math:`{\Gamma}` from
		:return: List of spanwise :math:`{\Delta}`:math:`{\Gamma}` values
	});

	def!(get_dC_L, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise lift coefficient (:math:`dC_L`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`C_L` from
		:return: List of spanwise :math:`dC_L` values
	});
	
	def!(get_dC_D, double[] function(ref PyBladeState), Docstring!q{
		Extract blade spanwise drag coefficient (:math:`dC_D`) to a linear array.

		:param blade_state: the :class:`BladeState` to extract the spanwise :math:`C_D` from
		:return: List of spanwise :math:`dC_D` values
	});

	def!(get_interactionPt_wake_idx, size_t[] function(ref PyBWIinputs), Docstring!q{
		Extract wake index corresponding to vortex blade interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the wake index from
		:return: List of wake_idx corresponding to the interactions
	});
 
	def!(get_interactionPt_bladeSec_idx, size_t[] function(ref PyBWIinputs), Docstring!q{
		Extract blade section index corresponding to vortex blade interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the blade section index from
		:return: List of wake_idx corresponding to the interactions
	});

	def!(get_interaction_point_r_blade, double[][] function(ref PyBWIinputs), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});

	def!(get_interaction_point_r_blade_v, double[][] function(ref PyBWIinputs), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction in the inflow direction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});

	def!(get_interaction_point_blade_normal, double[][] function(ref PyBWIinputs), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction in the inflow direction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});


	def!(get_interaction_point_r_vortex, double[][] function(ref PyBWIinputs), Docstring!q{
		Extract the direction vector of the vortex segment at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of the vortex segment
	});

	def!(get_interaction_point_miss_dist, double[] function(ref PyBWIinputs), Docstring!q{
		Extract miss distance at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract miss distance from
		:return: List of miss distance
	});

	def!(get_interaction_point_gamma_w, double[] function(ref PyBWIinputs), Docstring!q{
		Extract vortex gamma at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex gamma from
		:return: List of vortex gamma
	});

	def!(get_interaction_point_secLen, double[] function(ref PyBWIinputs), Docstring!q{
		Extract section length point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract section length from
		:return: List of secLen
	});

	def!(get_interaction_point_r_c, double[] function(ref PyBWIinputs), Docstring!q{
		Extract vortex core radius at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex core radius from
		:return: List of vortex core radius
	});

	def!(get_interaction_point_gamma_sec, double[] function(ref PyBWIinputs), Docstring!q{
		Extract blade section gamma at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract blade section gamma from
		:return: List of blade section gamma
	});

	def!(get_interaction_point_C_d, double[] function(ref PyBWIinputs), Docstring!q{
		Extract blade C_d at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract blade C_d
		:return: List of blade C_d
	});

	def!(get_interaction_point_l, double[] function(ref PyBWIinputs), Docstring!q{
		Extract vortex length at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex length from
		:return: List of vortex length
	});


	def!(fill_interactionPt_wake_idx, void function(ref PyBWIinputs, size_t[]), Docstring!q{
		Extract wake index corresponding to vortex blade interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the wake index from
		:return: List of wake_idx corresponding to the interactions
	});
 
	def!(fill_interactionPt_bladeSec_idx, void function(ref PyBWIinputs, size_t[]), Docstring!q{
		Extract blade section index corresponding to vortex blade interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the blade section index from
		:return: List of wake_idx corresponding to the interactions
	});

	def!(fill_interaction_point_r_blade, void function(ref PyBWIinputs, double[][]), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});

	def!(fill_interaction_point_r_blade_v, void function(ref PyBWIinputs, double[][]), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction in the inflow direction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});

	def!(fill_interaction_point_blade_normal, void function(ref PyBWIinputs, double[][]), Docstring!q{
		Extract the direction vector of blade segment at the point of interaction in the inflow direction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of blade segment
	});


	def!(fill_interaction_point_r_vortex, void function(ref PyBWIinputs, double[][]), Docstring!q{
		Extract the direction vector of the vortex segment at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the direction vector from
		:return: List of the direction vector of the vortex segment
	});

	def!(fill_interaction_point_miss_dist, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract miss distance at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract miss distance from
		:return: List of miss distance
	});

	def!(fill_interaction_point_gamma_w, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract vortex gamma at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex gamma from
		:return: List of vortex gamma
	});

	def!(fill_interaction_point_secLen, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract section length point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract section length from
		:return: List of secLen
	});

	def!(fill_interaction_point_r_c, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract vortex core radius at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex core radius from
		:return: List of vortex core radius
	});

	def!(fill_interaction_point_gamma_sec, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract blade section gamma at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract blade section gamma from
		:return: List of blade section gamma
	});

	def!(fill_interaction_point_C_d, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract blade C_d at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract blade C_d
		:return: List of blade C_d
	});

	def!(fill_interaction_point_l, void function(ref PyBWIinputs, double[]), Docstring!q{
		Extract vortex length at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract vortex length from
		:return: List of vortex length
	});

	/*def!(get_interaction_point_TKE, double[] function(ref PyBWIinputs), Docstring!q{
		Extract blade TKE at the point of interaction to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract blade TKE
		:return: List of blade TKE
	});*/


	// If we want to output the BWI stuff for the entire wake history
	/*def!(get_BWIinputs_gamma_w, double[] function(ref PyBWIinputs), Docstring!q{
		Extract vortex circulation component to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the vortex circulation component from
		:return: List of tip vortex filament gamma values
	});

	def!(get_BWIinputs_missDist, double[] function(ref PyBWIinputs), Docstring!q{
		Extract vortex miss distance component to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the vortex miss_dist component from
		:return: List of tip vortex filament miss distance values
	});

	def!(get_BWIinputs_r_blade_x, double[] function(ref PyBWIinputs), Docstring!q{
		Extract x component of the direction vector of blade segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the x component of the direction vector of blade segment component from
		:return: List of x component of the direction vector of blade segment
	});

	def!(get_BWIinputs_r_blade_y, double[] function(ref PyBWIinputs), Docstring!q{
		Extract y component of the direction vector of blade segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the y component of the direction vector of blade segment component from
		:return: List of y component of the direction vector of blade segment
	});

	def!(get_BWIinputs_r_blade_z, double[] function(ref PyBWIinputs), Docstring!q{
		Extract z component of the direction vector of blade segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the z component of the direction vector of blade segment component from
		:return: List of z component of the direction vector of blade segment
	});

	def!(get_BWIinputs_r_vortex_x, double[] function(ref PyBWIinputs), Docstring!q{
		Extract x component of the direction vector of vortex segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the x component of the direction vector of vortex segment component from
		:return: List of x component of the direction vector of vortex segment
	});

	def!(get_BWIinputs_r_vortex_y, double[] function(ref PyBWIinputs), Docstring!q{
		Extract y component of the direction vector of vortex segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the y component of the direction vector of vortex segment component from
		:return: List of y component of the direction vector of vortex segment
	});

	def!(get_BWIinputs_r_vortex_z, double[] function(ref PyBWIinputs), Docstring!q{
		Extract z component of the direction vector of vortex segment to a linear array.

		:param BWI_input: the :class:`TipVortexInteraction` to extract the z component of the direction vector of vortex segment component from
		:return: List of z component of the direction vector of vortex segment
	});

	*/
	// function for getting wing state properties 
	def!(get_wing_aoa, double[] function(ref PyWingState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`aoa`) (radians) to a liner array.

		:param wing_state: the :class:`WingState` to extract the spanwise :math:`aoa` from
		:return: List of spanwise :math:`aoa` values
	});
	
	def!(get_wing_dC_L, double[] function(ref PyWingState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`dC_L`) to a liner array.

		:param wing_state: the :class:`WingState` to extract the spanwise :math:`dC_L` from
		:return: List of spanwise :math:`dC_L` values
	});

	def!(get_wing_dC_M, double[] function(ref PyWingState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`dC_M`) to a liner array.

		:param wing_state: the :class:`WingState` to extract the spanwise :math:`dC_M` from
		:return: List of spanwise :math:`dC_M` values
	});

	def!(get_wing_u_p, double[][] function(ref PyWingPartState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`ctrl_pt_up`) (non-dimentionalized) to a liner array.

		:param wing_state: the :class:`WingPartState` to extract the spanwise :math:`ctrl_pt_up` from
		:return: List of spanwise :math:`ctrl_pt_up` values
	});

	def!(get_wing_u_t, double[][] function(ref PyWingPartState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`ctrl_pt_ut`) (non-dimentionalized) to a liner array.

		:param wing_state: the :class:`WingPartState` to extract the spanwise :math:`ctrl_pt_ut` from
		:return: List of spanwise :math:`ctrl_pt_ut` values
	});

	def!(get_wing_ctrl_pt_aoa, double[][] function(ref PyWingPartState), Docstring!q{
		Extract wing spanwise angle of attack (:math:`ctrl_pt_aoa`) (radians) to a liner array.

		:param wing_state: the :class:`WingPartState` to extract the spanwise :math:`ctrl_pt_aoa` from
		:return: List of spanwise :math:`ctrl_pt_aoa` values
	});

	def!(get_wing_A_kl, double[][] function(ref PyWingPartLiftingSurf), Docstring!q{
		Extract wing spanwise angle of attack (:math:`A_kl`) (non-dimentionalized) to a liner array.

		:param wing_state: the :class:`WingPartLiftingSurf` to extract the spanwise :math:`A_kl` from
		:return: List of spanwise :math:`A_kl` values
	});

	def!(get_wing_circulation, double[][] function(ref PyWingPartLiftingSurf), Docstring!q{
		Extract wing spanwise angle of attack (:math:`gamma`) (non-dimentionalized) to a liner array.

		:param wing_state: the :class:`WingPartLiftingSurf` to extract the spanwise :math:`gamma` from
		:return: List of spanwise :math:`gamma` values
	});

	def!(get_wake_x_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract filament x position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the x position component from
		:return: List of filament x positions
	});
	
	def!(get_wake_y_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract filament y position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the y position component from
		:return: List of filament y positions
	});
	
	def!(get_wake_z_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract filament z position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the z position component from
		:return: List of filament z positions
	});
	
	def!(get_wake_gamma_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract filament cirulation strength (:math:`\Gamma`) to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`\Gamma` from
		:return: List of filament :math:`\Gamma`
	});

	def!(get_wake_r_c_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract filament vortex core size (:math:`r_c`) to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`r_c` from
		:return: List of filament core sizes
	});

	def!(get_wake_v_z_component, double[] function(ref PyVortexFilament), Docstring!q{
		Extract induced velocity (:math:`v_z`) acting upon the filament to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`v_z` from
		:return: List of induced velocities
	});
	
	def!(fill_wake_x_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract filament x position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the x position component from
		:return: List of filament x positions
	});
	
	def!(fill_wake_y_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract filament y position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the y position component from
		:return: List of filament y positions
	});
	
	def!(fill_wake_z_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract filament z position component to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract the z position component from
		:return: List of filament z positions
	});
	
	def!(fill_wake_gamma_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract filament cirulation strength (:math:`\Gamma`) to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`\Gamma` from
		:return: List of filament :math:`\Gamma`
	});

	def!(fill_wake_r_c_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract filament vortex core size (:math:`r_c`) to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`r_c` from
		:return: List of filament core sizes
	});

	def!(fill_wake_v_z_component, void function(ref PyVortexFilament, double[]), Docstring!q{
		Extract induced velocity (:math:`v_z`) acting upon the filament to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`v_z` from
		:return: List of induced velocities
	});

	def!(fill_wake_xyz_rotor_frame, void function(ref PyRotorGeometry, ref PyVortexFilament, double[], double[], double[]), Docstring!q{
		Extract induced velocity (:math:`v_z`) acting upon the filament to a linear array.

		:param votex_filament: the :class:`VortexFilament` to extract :math:`v_z` from
		:return: List of induced velocities
	});

	def!(step, Docstring!(q{
		Step the simulation by one timestep

		:param ac_state: :class:`AircraftState` object holding the current state of the aircraft
		:param aircraft: :class:`Aircraft` object describing the aircraft geometry
		:param ac_input_state: :class:`AircraftInputState` describing the aircrafts inputs
		:param wake_history: :class:`WakeHistory` object containing the current and past wake states
		:param atmo: :class:`Atmosphere` object describing ambient atmospheric conditions
		:param iteration: the current iteration
		:param dt: the current timestep size
		:param trackBWIevents: whether to record blade-wake interactions
		:param converged: whether the run has converged; interactions are recorded from then on
	}));

	def!(create_aerodas_from_xfoil_polar);

	def!(load_c81_file);

	def!(python_neuralfoil_available, PyName!"neuralfoil_available");
	def!(create_neuralfoil);
	def!(create_neuralfoil_naca4);
	def!(create_neuralfoil_from_selig_file);
	def!(create_compressible_airfoil);
	def!(create_compressible_airfoil_prandtl_glauert_drag_divergence);
	def!(standard_drag_divergence);
	def!(standard_tip_relief);
	def!(airfoil_embeds_compressibility, PyName!"embeds_compressibility");
	def!(set_yawed_flow, Docstring!q{
		Set how the flow along the span acts on the sections of a :class:`BladeAirfoil`. Lift and the
		table drag come from the flow normal to the span in both models.

		:param blade_airfoil: :class:`BladeAirfoil` to configure.
		:param model: "off" (the default), or "friction", skin friction with the zero-lift drag as its
			coefficient along the whole in-plane velocity (a spanwise drag, and chordwise drag at the
			whole speed).
	});
	def!(set_tip_relief, Docstring!q{
		Set the transonic tip relief of a :class:`BladeAirfoil`: an effective-Mach decrement for drag,
		ramping from zero, `chords` local chords inboard of the tip, to `dmach` at the tip. Drag is
		evaluated at the relieved Mach, by the drag-divergence correction and by a C81 deck alike; lift
		is looked up at the true Mach, and forces still scale with the true dynamic pressure.

		:param blade_airfoil: :class:`BladeAirfoil` to configure.
		:param dmach: Mach decrement at the tip; 0 disables relief. The standard value is 0.08.
		:param chords: Extent of the ramp, in local chords.
	});
	def!(airfoil_get_Cl_at);
	def!(airfoil_get_Cd_at);

	def!(write_inflow_vtu, Docstring!q{
		Writes the induced velocity that convects the wake to a vtu file, on a
		grid of points: every source but the freestream, the rotors by their
		inflow models.

		:param filename: The filename to save the data to
		:param ac_state: The aircraft state
		:param wake: The :class:`Wake`, for sources represented by its filaments
	});

	def!(location_right_wing);

	def!(location_left_wing);

	def!(build_wing_part_geometry);

	module_init;

	wrap_class!(
		AirfoilModel
	);

	wrap_class!(
		BladeAirfoil,
		Init!(AirfoilModel[], size_t[2][])
	);

	wrap_class!(
		AeroDAS,
		Init!(double[], double[], double[], double, double),
		Def!(AeroDAS.get_Cl, double function(double, double)),
		Def!(AeroDAS.get_Cd, double function(double, double)),
		Member!("CL"),
		Member!("CD"),
		Member!("alpha")
	);

	wrap_class!(
		C81,
		Init!(string, double[], double[], double[][],
			  double[], double[], double[][],
			  double[], double[], double[][]
		),
		Def!(C81.get_Cl, double function(double, double)),
		Def!(C81.get_Cd, double function(double, double))
	);

	wrap_class!(
		ThinAirfoil,
		Init!(double),
		Def!(ThinAirfoil.get_Cl, double function(double, double)),
		Def!(ThinAirfoil.get_Cd, double function(double, double))
	);

	wrap_class!(
		NeuralFoil,
		Init!(const(double[]), const(double[])),
		Def!(NeuralFoil.get_Cl, double function(double, double)),
		Def!(NeuralFoil.get_Cd, double function(double, double)),
		Def!(NeuralFoil.lift_curve_slope, double function()),
		Def!(NeuralFoil.zero_lift_aoa, double function()),
		Def!(NeuralFoil.table_size)
	);

	wrap_class!(
		CompressibleAirfoil,
		Init!(AirfoilModel),
		Def!(CompressibleAirfoil.get_Cl, double function(double, double)),
		Def!(CompressibleAirfoil.get_Cd, double function(double, double)),
		Def!(CompressibleAirfoil.lift_curve_slope, double function()),
		Def!(CompressibleAirfoil.zero_lift_aoa, double function())
	);

	wrap_class!(
		opencopter.vtk.VtkRotor,
		Docstring!q{
			This is an opaque type that holds all the relevant data
			for writing out a vtu file that holds the rotor geometric data
			as well as various spanwise data.

			.. attention::
				
				Do not instantiate one of these yourself. Instead use :func:`build_base_vtu_rotor`
		}
	);

	wrap_class!(
		opencopter.vtk.VtkRotorSurface,
		Docstring!q{
			Contains the data required to write the surface of the blades of a rotor to a vtu file.

			This class should not be constructed directly. Instead
			use :func:`build_base_vtu_rotor_surface` to create it.
		}
	);

	wrap_class!(
		opencopter.vtk.VtkWing,
		Docstring!q{
			This is an opaque type that holds all the relevant data
			for writing out a vtu file that holds the wing geometric data
			as well as various spanwise and chordwise data.

			.. attention::
				
				Do not instantiate one of these yourself. Instead use :func:`build_base_vtu_wing`
		}
	);

	wrap_class!(
		opencopter.vtk.VtkWingWake,
		Docstring!q{
			This is an opaque type that holds all the relevant data
			for writing out a vtu file that holds the wing geometric data
			as well as various spanwise and chordwise data.

			.. attention::
				
				Do not instantiate one of these yourself. Instead use :func:`build_base_vtu_wing_wake`
		}
	);

	wrap_class!(
		opencopter.vtk.VtkWake,
		Docstring!q{
			This is an opaque type that holds all the relevant data
			for writing out a vtu file that holds the wake geometric data
			as well as various data in a filament.

			.. attention::
			
				Do not instantiate one of these yourself. Instead use :func:`build_base_vtu_wake`
		}
	);

	wrap_struct!(
		opencopter.wake.InducedVelocities,
		Member!"v_x",
		Member!"v_y",
		Member!"v_z"
	);

	wrap_struct!(
		opencopter.wake.FilamentChunk,
		Member!("x", Docstring!q{A chunk of x positions along the filament}),
		Member!("y", Docstring!q{A chunk of y positions along the filament}),
		Member!("z", Docstring!q{A chunk of z positions along the filament}),
		Member!("gamma", Docstring!q{A chunk of circulation strengths along the filament}),
		//Member!"phi",
		Member!("r_c", Docstring!q{A chunk of vortex core size along the filament}),
		//Member!"r_0",
		//Member!"dx",
		//Member!"dy",
		//Member!"dz",
		//Member!"l_0",
		Member!("v_z", Docstring!q{A chunk of induced velocities along the filament}),
		//Member!"volume",
		//Member!"d_volume"
	);

	wrap_struct!(
		PyVortexFilament,
		PyName!"VortexFilament",
		Init!size_t,
		Member!("chunks", Docstring!q{An array of :class:`FilamentChunk`}),
		//Member!"length"
	);

	wrap_struct!(
		opencopter.bwi.BWIinputsChunk,
		Member!("r_c_ave", Docstring!q{A chunk of tip vortex r_c}),
		Member!("gamma_w", Docstring!q{A chunk of tip vortex gamma}),
		Member!("gamma_sec", Docstring!q{A chunk of blade sectional gamma}),
		Member!("miss_dist", Docstring!q{A chunk of miss distance}),
		//Member!("phi_v", Docstring!q{A chunk of interaction angle 2}), 
		Member!("bladeSec_idx", Docstring!q{A chunk of blade_idx representing blade section closest to the tip vortex}),
		Member!("r_vortex", Docstring!q{An array of :class:`directionVec`})
	);

	wrap_struct!(
		opencopter.bwi.InteractionPoints,
		Member!("wake_idx", Docstring!q{wake index at which the interaction occurs}),
		Member!("bladeSec_idx", Docstring!q{blade section index at which the interaction occurs}),
		Member!("miss_dist", Docstring!q{miss distance}),
		Member!("r_c", Docstring!q{vortex core radius}),
		Member!("gamma_w", Docstring!q{vortex circulation}),
		Member!("gamma_sec", Docstring!q{blade sectional gamma}),
		Member!("secLen", Docstring!q{blade sectional length}),
		Member!("r_blade", Docstring!q{vectors}),
		Member!("r_vortex", Docstring!q{vectors}), 
		Member!("r_blade_v", Docstring!q{vectors}), 
		Member!("C_d", Docstring!q{blade C_d values}),
		Member!("l", Docstring!q{vortex length}),
		Member!("normal", Docstring!q{vectors})
	);

	wrap_struct!(
		//alias PyBWIinputs = opencopter.bwi.TipVortexInteractionT!(ArrayContainer.array);
		PyBWIinputs,
		PyName!"TipVortexInteraction",
		Init!(size_t, size_t),
		Member!("BWI_inputs", Docstring!q{An array of :class:`BWIinputsChunk`}),
		Member!("interaction_pts", Docstring!q{A doubly linked list of :class:`InteractionPoints`}),
	);

	wrap_struct!(
		PyBladeVortexInteraction,
		PyName!"VortexInteraction",
		Init!(size_t, size_t, size_t),
		Member!("tip_vortex_interaction", Docstring!q{An array of :class:`TipVortexInteraction`}),
	);

	wrap_struct!(
		PyInteractionPerRotor,
		PyName!"VortexInteractionMultiRotor",
		Init!(size_t, size_t, size_t, size_t),
		Member!("blade_vortex_interaction", Docstring!q{An array of :class:`VortexInteraction`}),
	);


	wrap_struct!(
		PyShedVortex,
		PyName!"ShedVortex",
		//Init!(size_t, size_t),
		Member!("shed_filaments", Docstring!q{An array of :class:`VortexFilament`}),
	);

	wrap_struct!(
		PyRotorWake,
		PyName!"RotorWake",
		Init!(size_t, size_t, size_t, size_t),
		Member!("tip_vortices", Docstring!q{An array of :class:`VortexFilament`}),
		Member!("shed_vortices", Docstring!q{An array of :class:`ShedVortex`}),
		Member!("interaction_perRotor", Docstring!q{An array of :class:`VortexInteractionMultiRotor`}),
	);

	wrap_struct!(
		PyWake,
		PyName!"Wake",
		Init!(size_t, const(size_t[]), const(size_t[]), size_t, const(size_t[]), const(size_t[])),
		Member!("rotor_wakes", Docstring!q{An array of :class:`RotorWake`})
	);

	wrap_struct!(
		PyWakeHistory,
		PyName!"WakeHistory",
		Init!(size_t, const(size_t[]), const(size_t[]), size_t, size_t, const(size_t[]), const(size_t[]), double, bool),
		Docstring!q{
			Top level structure for holding the wake and its history.
			
			Contructor:

			:param num_rotors: Number of rotors the aircraft has.
			:param num_blades: A list of the number of blades per rotor. The length of the list must match the number of rotors.
			:param wake_history: The length of the wake history per rotor. The length of the list must match the number of rotors.
			:param time_history: The number of timesteps to store. 2 is the minimum number.
			:param radial_elements: The number of radial elements down the blade span.
			:param shed_history: The number of shed filaments to keep. A list with one value per rotor.
			:param shed_release: The number of timesteps between releases of a shed filament. A list with one value per rotor.
			:param a1: Wake core growth constant.
			:param hybrid: Move the trailed wake of the second rotor with the vortices of the first rotor, in place of the inflow model of the first.
		},
		Member!("history", Docstring!q{An array of :class:`Wake` s, one for each timestep})
	);

	wrap_struct!(
		opencopter.vortexlattice.WingFilamentChunk,
		Member!("x",Docstring!q{Chunk of x positions along the wing vortex filaments}),
		Member!("y",Docstring!q{Chunk of y positions along the wing vortex filaments}),
		Member!("z",Docstring!q{Chunk of z positions along the wing vortex filaments}),
		Member!("x_e", Docstring!q{Not relevent in the case of lifting surface at the moment}),
		Member!("gamma", Docstring!q{Chunk of circulation strength of filament}),
		Member!("A_kl", Docstring!q{Chunk of coefficient representing change of circulation along the spanwise direction for filament}),
		Member!("dx", Docstring!q{Chunk of length of filament along x direction}),
		Member!("dy", Docstring!q{Chunk of length of filament along y direction}),
		Member!("dz", Docstring!q{Chunk of length of filament along z direction}),
		Member!("trail_end", Docstring!q{Chunk of x component of the trailing end of the filament}),
		
	);

	wrap_struct!(
		PyWingVortexFilament,
		PyName!"WingVortexFilament",
		Init!(WingFilamentChunk*, size_t),
		Member!("chunks", Docstring!q{An array of :class:WingFilamentChunk}),
	);

	wrap_struct!(
		PyWingPartLiftingSurf,
		PyName!"WingPartLiftingSurf",
		Init!(size_t, size_t),
		Member!("spanwise_filaments", Docstring!q{An array of :class:WingVortexFilament}),
	);

	wrap_struct!(
		PyWingLiftSurf,
		PyName!"WingLiftSurf",
		Init!size_t,
		Member!("wing_part_lift_surf", Docstring!q{An array of :class:WingPartLiftingSurf}),
	);

	wrap_struct!(
		Atmosphere, 
		Docstring!q{
			Object describing basic atmosphere attributes.
			Make sure units are consistent with everything else.

			Constructor:
			
			:param density: Atmospheric density.
			:param dynamic_viscosity: Atmospheric dynamic viscosity.
			:param speed_of_sound: Atmospheric speed of sound.
		},
		Init!(double, double, double),
		Member!("density", Mode!"r", Docstring!"atmospheric density"),
		Member!("dynamic_viscosity", Mode!"r", Docstring!"atmospheric dynamic viscosity"),
		Member!("kinematic_viscosity", Mode!"r", Docstring!"atmospheric kinematic viscosity"),
		Member!("speed_of_sound", Mode!"r", Docstring!"atmospheric speed of sound")
	);

	wrap_struct!(
		PyRotorInputState,
		PyName!("RotorInputState"),
		Member!("angular_velocity", Docstring!q{The angular velocity of the rotor in :math:`mathrm{rad}/s`}),
		Member!("angular_accel", Docstring!q{The angular acceleration of the rotor in :math:`mathrm{rad}/s^2`}),
		Member!("azimuth", Docstring!q{The current azimuthal position of the rotor in radians}),
		Member!("flap_hinge_offset", Docstring!q{Distance of the flap hinge of the blades from the shaft, over the rotor radius (default 0)}),
		Member!("r_0", Docstring!q{The initial non-dimensional tip vortex core size}),
		Member!("blade_pitches", Docstring!q{An array of blade pitches taken at the 75% spanwise location in radians}),
		Member!("blade_flapping_rate", Docstring!q{An array of blade flapping rates in :math:`mathrm{rad}/s`}),
		Member!("blade_flapping", Docstring!q{An array of blade flapping angle in radians}),
	);

	wrap_struct!(
		PyWingInputState,
		PyName!("WingInputState"),
		Member!("angle_of_attack", Docstring!q{The angle of atack of the wing in radians}),
		Member!("cos_aoa", Docstring!q{The cosine of angle of attack of the wing}),
		Member!("sin_aoa", Docstring!q{The sine of angle of attack of the wing}),
		Member!("freestream_velocity", Docstring!q{Free stream velocity in :math:`mathrm{m/s}`}),
	);

	wrap_struct!(
		PyAircraftInputState,
		PyName!"AircraftInputState",
		Init!(size_t, size_t[], size_t),
		Docstring!q{
			This class represents the input parameters for the entire aircraft.
			
			Contructor:

			:param num_rotors: Number of rotors the aircraft has.
			:param num_blades: The number of blades each rotor has.
			:param num_wings: Number of wings the aircraft has.
		},
		Member!("rotor_inputs", Docstring!q{An array of :class:`RotorInputState`, one for each rotor}),
		Member!("wing_inputs", Docstring!q{An array of :class:`WingInputState`, one for each wing}),
	);

	wrap_struct!(
		opencopter.aircraft.BladeGeometryChunk,
		Member!"twist",
		Member!"chord",
		Member!"r",
		Member!"C_l_alpha",
		Member!"alpha_0"
	);

	wrap_struct!(
		WingPartGeometryChunk,
		Member!"twist",
		Member!"y_span",
		Member!"chord",
		Member!"sweep"
	);

	wrap_struct!(
		WingPartCtrlPointChunk,
		Member!"ctrl_pt_x",
		Member!"ctrl_pt_y",
		Member!"ctrl_pt_z",
		Member!"camber",
	);

	wrap_struct!(
		PyBladeGeometry,
		PyName!"BladeGeometry",
		Init!(size_t, double, double, BladeAirfoil, double),
		Docstring!q{
			This class allocates and holds the blade geomteric parameters.

			Constructor:

			:param num_elements: The number of spanwise blade elements.
			:param azimuth_offset: The azimuthal offset that this blade has relative to its rotor.
			:param average_chord: The average chord of the blade.
			:param r_c: The root cutout of the blade, over the rotor radius.
		},
		Member!"chunks",
		Member!"r_c",
		Member!"airfoil",
		Member!("azimuth_offset", Docstring!q{
			The azimuthal offset for this blade. This is added to the :class:`RotorInputState` azimuth.
		}),
		Member!("average_chord", Docstring!q{The dimensional average chord of the blade}),
		Def!(PyBladeGeometry.set_near_wake, void function(string, double, size_t, double, double, size_t, double, bool, size_t, size_t, double), Docstring!q{
			Set the bound-circulation and trailed-wake model of a :class:`BladeGeometry`.
			Set it before creating the aircraft state; changing it later rebuilds the
			circulation model on the next step.

			:param model: "near_wake" (default): Weissinger-L circulation with trailers truncated
				after `angle` of rotation, where the vortex filaments of the blade take over, and
				with the airfoil table inside the solve, so section lift equals the Kutta-Joukowski
				lift of the circulation. The only model; the legacy model was removed.
			:param angle: Near-wake length in radians of rotation, rounded to whole chunks of time steps.
			:param num_trailers: Trailed vortices per blade: the tip vortex plus num_trailers - 1
				inboard trailers. 0 is the default, 2.
			:param inboard_core_radius: Initial core radius of the inboard trailers, in average chords.
			:param tolerance: Convergence tolerance of the section lift coefficient.
			:param max_iterations: Iteration limit of the near-wake solve.
			:param shed_core_radius: Core radius of the shed vortices, in average chords; 0 is the default, 0.25.
			:param reversed_tip_vortex: Where the tip is loaded the other way from the circulation peak, trail a
				pair of opposite vortices rather than one with the circulation of the peak. Off by default.
			:param sheet_filaments: Filaments that carry the vortex sheet outboard of the circulation peak
				while it rolls up, plus one for a reversed tip; at most 16. 0 is the default, 4; 1 is a
				single tip vortex.
			:param chord_samples: Points across the chord at which a section takes the velocity of the
				trailed vortices, at most 8. 0 is the default, 4; 1 is the quarter chord alone.
			:param far_wake_distance: Distance in average chords past which the trailed vortices act
				lumped, to save time. 0 is the default, 6; infinity never lumps them.
		}),
		Def!(PyBladeGeometry.set_root_drag, void function(double, double, double), Docstring!q{
			Set the drag of the non-lifting root end of a :class:`BladeGeometry`, from r_start out to the
			first section: drag only, on the velocity normal to the span, with no circulation or wake. Its
			loads are in the blade loads of :class:`BladeState`.

			:param r_start: Inner end, over the rotor radius.
			:param c_d: Drag coefficient on the chord; 0 disables it.
			:param chord: Reference chord over the rotor radius; 0 for the chord of the first section.
		}),
		Member!("blade_length", Docstring!q{The dimensional length of the blade from the root cutout to the tip}),
		Member!"frame"
	);

	wrap_struct!(
		PyWingPartGeometry,
		PyName!"WingPartGeometry",
		Init!(size_t, size_t, Vec3, double, double, double, double, double, double, PyWingLoc),
		Docstring!q{
			This class allocates and holds the blade geomteric parameters.

			Constructor:

			:param span_elements: The number of spanwise wing nodes.
			:param chordwise_nodes: The number of spanwise wing nodes.
			:param wing_root_origin: Location of the leading edge of the root of the wing.
			:param average_chord: The average chord (in meter) of the wing.
			:param wing_root_chord: The root chord (in meter) of the wing.
			:param wing_tip_chord: The tip chord (in meter) of the wing.
			:param le_sweep_angle: The leading edge sweep angle (in radians) of the wing.
			:param te_sweep_angle: The trailing edge sweep angle(in radians) of the wing.
			:param wing_span: The span (in meter) of the wing.
			:param loc: The location of wing w.r.t the fuselage
		},
		Member!"chunks",
		Member!"ctrl_chunks",
		Member!"wing_root_origin",
		Member!"average_chord",
		Member!"wing_root_chord",
		Member!"wing_tip_chord",
		Member!"le_sweep_angle",
		Member!"te_sweep_angle",
		Member!"wing_span",
		Member!("loc", Docstring!q{The location of wing w.r.t the fuselage. This is only used when there is wing only on one side of the fuselage.})
	);

	wrap_struct!(
		PyRotorGeometry,
		PyName!"RotorGeometry",
		Init!(size_t, Vec3, double, double),
		Docstring!q{
			This class allocates and holds all the blades and other rotor geometric data.

			Constructor:

			:param num_blades: Number of blades the rotor has.
			:param origin: The global origin of the rotor. This is where the center of the hub is located.
			:param radius: The dimensional radius of the rotor.
			:param solidity: The solidity of the rotor.
		},
		Member!("blades", Docstring!q{An array of :class:`BladeGeomtery`, one for each blade of the rotor}),
		Member!("radius", Docstring!q{The dimensional radius of the rotor.}),
		Member!("solidity", Docstring!q{The solidity of the rotor.}),
		Member!"frame"
	);

	wrap_struct!(
		PyWingGeometry,
		PyName!"WingGeometry",
		Init!(size_t, Vec3, double),
		Docstring!q{
			This class allocates and holds all the wing_part and other geometric data of the wing.

			Constructor:

			:param num_part: Number of parts the wing has.
			:param origin: The global origin of the wing. This is where root leading edge of the wing is located.
			:param wing_span: wing span of the wing.
		},

		Member!("wing_parts", Docstring!q{An array of :class:`WingPartGeometry`, one for each part of the wing}),
		Member!("origin", Docstring!q{The global origin of the wing. This is where root leading edge of the wing is located.}),
		Member!("wing_span", Docstring!q{Span of the wing}),
		Member!"frame"
	);

	wrap_struct!(
		PyAircraft,
		PyName!"Aircraft",
		Init!(size_t,size_t),
		Docstring!q{
			This class allocates and holds an array of rotors and wings for the aircraft.

			Constructor:

			:param num_rotors: The number of rotors the aircraft has.
			:param num_wings: The number of wings the aircraft has.
		},
		Member!("rotors", Docstring!q{An array of :class:`RotorGeometry`, one for each rotor on the aircraft}),
		Member!"root_frame",
		Member!("wings", Docstring!q{An array of :class:`WingGeometry`, one for each wing on the aircraft}),
	);

	wrap_struct!(
		opencopter.aircraft.BladeStateChunk,
		Member!("dC_T", Docstring!q{A chunk of spanwise sectional thrust coefficient}),
		Member!("dC_T_dot", Docstring!q{A chunk of spanwise sectional thrust coefficient time derivative}),
		Member!("dC_Q", Docstring!q{A chunk of spanwise sectional power/torque coefficient}),
		Member!("dC_L", Docstring!q{A chunk of spanwise sectional lift coefficient}),
		Member!("dC_l", Docstring!q{A chunk of spanwise sectional lift coefficient}),
		Member!("dC_L_dot", Docstring!q{A chunk of spanwise sectional lift coefficient time derivative}),
		Member!("dC_N", Docstring!q{A chunk of spanwise sectional normal force coefficient}),
		Member!("dC_c", Docstring!q{A chunk of spanwise sectional chordwise force coefficient}),
		Member!("dC_Mz", Docstring!q{A chunk of spanwise sectional x moment coefficient}),
		Member!("dC_My", Docstring!q{A chunk of spanwise sectional y moment coefficient}),
		Member!("u_p", Docstring!q{Velocity normal to the quarter-chord line, positive down through the disk, over the tip speed}),
		Member!("u_t", Docstring!q{Velocity across the quarter-chord line in the plane of the disk, over the tip speed}),
		Member!("aoa", Docstring!q{A chunk of spanwise sectional angle of attack}),
		Member!("aoa_eff", Docstring!q{A chunk of spanwise sectional effective angle of attack}),
		Member!("inflow_angle", Docstring!q{A chunk of spanwise sectional inflow angle}),
		Member!("gamma", Docstring!q{A chunk of spanwise sectional circulation}),
		Member!("d_gamma", Docstring!q{Circulation of the previous step less that of this one}),
		Member!("x", Docstring!q{The current x position of the blade in world space}),
		Member!("y", Docstring!q{The current y position of the blade in world space}),
		Member!("z", Docstring!q{The current z position of the blade in world space}),
		Member!("theta", Docstring!q{The current pitch of the spanwise element with its twist; aoa and inflow_angle of a swept section are across the quarter chord and do not add up to it}),
		Member!("d_gamma", Docstring!q{Circulation of the previous step less that of this one}),
		Member!("gamma", Docstring!q{Spanwise circulation}),
	);

	wrap_struct!(
		WingPartStateChunk,
		Member!("aoa", Docstring!q{A chunk of spanwise sectional angle of attack (in radians)}),
		Member!("dC_L", Docstring!q{A chunk of spanwise sectional lift coefficent}),
		Member!("dC_M", Docstring!q{A chunk of spanwise sectional moment coefficient}),
		Member!("dCL_dim", Docstring!q{A chunk of spanwise sectional lift coefficent multiplied by sectional velocity squared}),
	);

	wrap_struct!(
		WingPartCtrlPointStateChunk,
		Member!("ctrl_pt_aoa", Docstring!q{A chunk of angle of attacks (in radians) at control point of the lifting surface}),
		Member!("ctrl_pt_up", Docstring!q{A chunk of velocity perpendicular to the wing section}),
		Member!("ctrl_pt_ut", Docstring!q{A chunk of velcoity tangential to the wing section}),
	);

	wrap_struct!(
		PyBladeState,
		PyName!"BladeState",
		//Init!(size_t, PyBladeGeometry*),
		Docstring!q{
			This class holds the current aerodynamic state of the blade.

			.. attention::

				This never needs to be explicitly constructed as it will be constructed by :class:`AircraftState`
		},
		Member!"chunks",
		Member!("azimuth", Docstring!q{The current azimuthal angle of this blade}),
		Member!("C_T", Docstring!q{The current thrust coefficient contribution from this blade}),
		Member!("C_Q", Docstring!q{The current power/torque coefficient contribution from this blade}),
		Member!("C_L", Docstring!q{The current lift coefficient contribution from this blade}),
		Member!("C_D", Docstring!q{The current drag coefficient contribution from this blade}),
		Member!("C_Mz", Docstring!q{The current z moment coefficient contribution from this blade in the blade frame of reference}),
		Member!("C_My", Docstring!q{The current y moment coefficient contribution from this blade in the blade frame of reference}),
		Member!("C_Mx", Docstring!q{The current x moment coefficient contribution from this blade in the blade frame of reference, from the offset of a swept quarter chord}),
		Member!("C_Db", Docstring!q{The in-plane force of this blade, against the rotation, root end included}),
		Member!("C_R", Docstring!q{The spanwise in-plane force of this blade, outward (from yawed flow and swept sections)})
	);

	wrap_struct!(
		PyWingPartState,
		PyName!"WingPartState",
		Docstring!q{
			This class holds the current aerodynamic state of the wing part.

			.. attention::

				This never needs to be explicitly constructed as it will be constructed by :class:`AircraftState`
		},
		Member!"chunks",
		Member!"ctrl_chunks",
		Member!("C_L", Docstring!q{The current lift coefficient contribution from this wing part}),
		Member!("C_M", Docstring!q{The current moment coefficient contribution from this wing part}),
	);

	wrap_struct!(
		PyRotorState,
		PyName!"RotorState",
		//Init!(size_t, size_t, PyRotorGeometry*),
		Docstring!q{
			This class holds the current aerodynamic state of the rotor.

			.. attention::

				This never needs to be explicitly constructed as it will be constructed by :class:`AircraftState`
		},
		Member!("blade_states", Docstring!q{An array of :class:`BladeState`, one for each blade of this rotor}),
		Member!("C_T", Docstring!q{The current thrust coefficient of this rotor}),
		Member!("C_Q", Docstring!q{The current power/torque coefficient of this rotor}),
		Member!("C_Mx", Docstring!q{The current x moment coefficient of this rotor}),
		Member!("C_My", Docstring!q{The current y moment coefficient of this rotor}),
		Member!("advance_ratio", Docstring!q{The current advance ratio of this rotor}),
		Member!("axial_advance_ratio", Docstring!q{The current axial advance ratio of this rotor})
	);

	wrap_struct!(
		PyWingState,
		PyName!"WingState",
		Docstring!q{
			This class holds the current aerodynamic state of the wing.

			.. attention::

				This never needs to be explicitly constructed as it will be constructed by :class:`AircraftState`
		},
		Member!("wing_part_states", Docstring!q{An array of :classL`WingPartState`, one for each wing part}),
		Member!("C_L", Docstring!q{The current lift coefficent of the wing})
	);

	wrap_struct!(
		PyAircraftState,
		PyName!"AircraftState",
		//Init!(size_t, size_t[], size_t, size_t, size_t[], size_t, size_t, PyAircraft*),
		//Init!(size_t, size_t[], size_t, size_t, size_t[], size_t, size_t, PyAircraft*),
		Docstring!q{
			This is the top level class that holds the current aerodynamic state of an aircraft.

			Constructor:

			:param num_rotors: The number of rotors on this aircraft
			:param num_blades: The number of blades on each rotor
			:param num_elements: The requested number of spanwise elements. This will be rounded up to the nearest :func:`chunk_size`.
			:param num_wings: The number of wings on this aircraft
			:param num_wing_parts: The number of wing parts on each wing
			:param num_span_nodes: number of requested spanwise elements. This will be rounded up to the nearest :func:`chunk_size`.
			:param num_chord_nodes: number of requested chord nodes.
			:param ac: The :class:`Aircraft` object associated with this state
		},
		Member!("rotor_states", Docstring!q{An array of :class:`RotorState`, one for each rotor on the aircraft}),
		Member!"freestream",
		Member!"forces",
		Def!(PyAircraftState.set_fuselage, void function(Frame*, const double[]), Docstring!q{
			Put a fuselage in the flow: source panels on its surface that let no air through,
			with the freestream and the velocity of the blades and wake of the rotors and of the wings
			arriving at it. Its velocity acts on the blades and the wings and moves the wake.

			:param frame: The axes of the corners. Must outlive the state
			:param corners: x, y and z of the four corners of each panel, m, in one list,
				counter-clockwise seen from outside. A triangle repeats a corner. The panels
				must close the surface
		}),
		Def!(PyAircraftState.set_fuselage_update, void function(size_t), Docstring!q{
			Solve the flow around the fuselage every so many steps, 1 by default. It stays as it
			is in between.
		}),
		Def!(PyAircraftState.fuselage_pressures, double[] function(), Docstring!q{
			Pressure at the center of each panel of the fuselage less that far upstream, over
			density, m^2/s^2. Wings act on it as in steady flow: the pressure of a change of
			their lift is left out.
		}),
		Def!(PyAircraftState.fuselage_velocities, double[] function(), Docstring!q{
			Velocity of the air at the center of each panel of the fuselage, m/s: x, y and z in
			the frame of the fuselage for each, in one list.
		}),
		Member!("wing_states", Docstring!q{An arrat of :class:`WingState`, one for each wing})
	);

	wrap_struct!(
		Location,
		Repr!(Location.toString)
	);

	wrap_class!(
		Inflow,
		Def!(Inflow.update),
		Def!(Inflow.inflow_at, Chunk function(immutable Chunk, immutable Chunk, immutable Chunk), PyName!"inflow_at_xyz"),
		Def!(Inflow.update_wing_circulation),
		Def!(Inflow.update_wing_dC_L),
		Def!(Inflow.compute_wing_induced_vel_on_blade, IV function(immutable Chunk, immutable Chunk, immutable Chunk), PyName!"wing_inflow_at_blade"),
		Def!(Inflow.wake_skew)
	)();

	wrap_class!(
		HuangPeters,
		//Init!(long, long, PyRotorGeometry*, PyRotorState*, PyRotorInputState*, double),
		Init!(long, long, PyRotorGeometry*, PyRotorInputState*, double),
		Docstring!q{
			This class instantiates a dynamic inflow model for a single rotor.
			One of these will be needed for each rotor in the aircraft.

			Constructor:

			:param Mo: The highest harmonic of the terms that carry the pressure (m + n odd). 4 typically works well; 2 for two blades.
			:param Me: The highest harmonic of the mass source terms (m + n even). 2 typically works well; 1 for two blades.
			:param rotor: The geometry of the rotor this inflow model is modeling.
			:param rotor_input: The input state of that rotor.
			:param dt: The timestep of the simulation.
		},
		Def!(HuangPeters.update, Docstring!q{
			Updates the inflow model by one timestep

			.. attention

				You will likely never have to call this function yourself. This is called automaticall
				in the :func:`step` function.

			:param C_T: Current rotor thrust coefficient. This does nothing for this inflow model.
			:param rotor: The current input state for the rotor.
			:param rotor_state: The current rotor state.
			:param advance_ratio: The current advance ratio for the rotor.
			:param axial_advance_ratio: The current axial advance ratio for the rotor.
			:param ac_state: The currect AircraftState object
			:param dt: The current timestep size.
		}),
		Def!(HuangPeters.inflow_at,
			Chunk function(immutable Chunk, immutable Chunk, immutable Chunk),
			PyName!"inflow_at",
			Docstring!q{
				Computes the rotor induced flow at the requested location.

				:param x: A chunk of x positions to compute the induced velocity at.
				:param y: A chunk of y positions to compute the induced velocity at.
				:param z: A chunk of z positions to compute the induced velocity at.
				:return: A chunk of z induced velocities.
			}
		),
		Def!(HuangPeters.wake_skew, Docstring!q{
			:return: The current wake skew angle of the rotor in radians.
		}),
		Def!(HuangPeters.set_in_plane_velocities, void function(bool), Docstring!q{
			Convect the wake with the in-plane (radial and azimuthal) components of the induced
			velocity as well as the axial one. Off by default.

			:param enabled: Whether to use the in-plane components.
		}),
		Def!(HuangPeters.get_in_plane_velocities, bool function(), Docstring!q{
			:return: Whether the wake is convected with the in-plane components of the induced velocity.
		}),
		Def!(HuangPeters.set_thrust_scaled_loads, void function(bool), Docstring!q{
			Scale the loads of the model to the thrust of the rotor, so that the induced
			velocities are those momentum theory asks of the thrust. On by default; off,
			keeps the old scale, 2/pi of that. Set it before the first step.

			:param enabled: Whether to scale the loads to the thrust.
		}),
		Def!(HuangPeters.get_thrust_scaled_loads, bool function(), Docstring!q{
			:return: Whether the loads of the model are scaled to the thrust of the rotor.
		}),
		Def!(HuangPeters.set_streamtube_mapping, void function(bool), Docstring!q{
			Map the induced velocity below the disk into the streamtube that the own tip
			vortices of the rotor bound, keeping the flux through the disk. For hover, climb and slow
			descent: it fades out between 5 and 15 deg of wake skew, and in fast axial flow, between
			2 and 5 times the mean inflow. With it, thrust-scaled loads, in-plane velocities and
			through-flow coupling that are off apply with the weight of the map, so in forward
			flight the model is as without it. Off by default here; oc_fly turns it on.

			:param enabled: Whether to map the field into the streamtube.
		}),
		Def!(HuangPeters.get_streamtube_mapping, bool function(), Docstring!q{
			:return: Whether the field below the disk is mapped into the streamtube of the rotor.
		}),
		Def!(HuangPeters.in_plane_inflow_at, double[] function(double, double, double), Docstring!q{
			The in-plane components of the induced velocity at one point.

			:param x: x position in the frame of the inflow model.
			:param y: y position in the frame of the inflow model.
			:param z: z position in the frame of the inflow model.
			:return: The x and y induced velocities, in the frame of the inflow model.
		})
	)();

	wrap_class!(
		NullInflow,
		//Init!(long, long, PyRotorGeometry*, PyRotorState*, PyRotorInputState*, double),
		Init!(PyRotorGeometry*, PyRotorInputState*),
		Docstring!q{
			An inflow model that induces no velocity. The wake is then moved by the other velocities alone.

			Constructor:

			:param rotor: The geometry of the rotor.
			:param rotor_input: The input state of that rotor.
		},
		Def!(NullInflow.update, Docstring!q{
			Updates the inflow model by one timestep

			.. attention

				You will likely never have to call this function yourself. This is called automaticall
				in the :func:`step` function.

			:param C_T: Current rotor thrust coefficient. This does nothing for this inflow model.
			:param rotor: The current input state for the rotor.
			:param rotor_state: The current rotor state.
			:param advance_ratio: The current advance ratio for the rotor.
			:param axial_advance_ratio: The current axial advance ratio for the rotor.
			:param ac_state: The currect AircraftState object
			:param dt: The current timestep size.
		}),
		Def!(NullInflow.inflow_at,
			Chunk function(immutable Chunk, immutable Chunk, immutable Chunk),
			PyName!"inflow_at",
			Docstring!q{
				Computes the rotor induced flow at the requested location.

				:param x: A chunk of x positions to compute the induced velocity at.
				:param y: A chunk of y positions to compute the induced velocity at.
				:param z: A chunk of z positions to compute the induced velocity at.
				:return: A chunk of z induced velocities.
			}
		),
		Def!(NullInflow.wake_skew, Docstring!q{
			:return: The current wake skew angle of the rotor in radians.
		})
	)();

	wrap_class!(
		WingInflow,
		Init!(PyWingGeometry*, PyWingInputState*, PyWingLiftSurf*),
		Docstring!q{
			This class instantiates a wing inflow model for a single wing.
			One of these will be needed for each wing in the aircraft.

			Constructor:

			:param wing: The geometry of the wing this inflow model is modeling.
			:param wing_state: The current state of the wing this inflow model is modeling.
			:param wing_input_state: The input state of the wing this inflow model is modeling.
			:param wing_lift_surf: wing lifting surface i.e vortex filaments modelling the wing this inflow model is modeling.
		},

		Def!(WingInflow.update, Docstring!q{
			Updates the inflow model by one timestep

			.. attention

				You will likely never have to call this function yourself. This is called automaticall
				in the :func:`step` function.

			:param C_T: Current rotor thrust coefficient. This does nothing for this inflow model.
			:param rotor: The current input state for the rotor.
			:param rotor_state: The current rotor state.
			:param advance_ratio: The current advance ratio for the rotor.
			:param axial_advance_ratio: The current axial advance ratio for the rotor.
			:param dt: The current timestep size.
		}),

		Def!(WingInflow.update_wing_circulation, Docstring!q{
			Update the circulation of lifting surface by one timestep

			.. attention

				You will likely never have to call this function yourself. This is called automaticall
				in the :func:`step` function.
		}),

		Def!(WingInflow.update_wing_dC_L, Docstring!q{
			Update the lift coefficient of the wing by one timestep

			.. attention

				You will likely never have to call this function yourself. This is called automaticall
				in the :func:`step` function.
		}),

		Def!(WingInflow.inflow_at,
		Chunk function(immutable Chunk, immutable Chunk, immutable Chunk),
		PyName!"inflow_at", 
		Docstring!q{
			Computes the wing induced flow at the requested location (z-component only).

				:param x: A chunk of x positions to compute the induced velocity at.
				:param y: A chunk of y positions to compute the induced velocity at.
				:param z: A chunk of z positions to compute the induced velocity at.
				:param x_e: A chunk of x_e positions to compute the induced velocity at. Unused in this inflow model.
				:param angle_of_attack: Current angle of attack of the rotor. Unused in this inflow model.
				:return: A chunk of z induced velocities.
		}),

		Def!(WingInflow.compute_wing_induced_vel_on_blade,
		IV function(immutable Chunk, immutable Chunk, immutable Chunk),
		PyName!"wing_inflow_at_blade",
		Docstring!q{
			Computes the wing induced flow at the requested location.

				:param x: A chunk of x positions to compute the induced velocity at.
				:param y: A chunk of y positions to compute the induced velocity at.
				:param z: A chunk of z positions to compute the induced velocity at.
				:return: A chunks of x, y, and z induced velocities.
		}),

	);


	import std.meta : AliasSeq, staticMap;
	import std.traits : FunctionTypeOf;

	wrap_struct!(
		Vec3,
		PyName!"Vec3",
		Init!(double[3]),
		OpIndex!(staticMap!(FunctionTypeOf, __traits(getOverloads, Vec3, "opIndex"))[1]),
	);

	wrap_struct!(
		Vec4,
		PyName!"Vec4",
		Init!(double[4]),
		OpIndex!(staticMap!(FunctionTypeOf, __traits(getOverloads, Vec4, "opIndex"))[1]),
	);

	wrap_struct!(
		Mat3,
		PyName!"Mat3",
		Init!(double[9]),
		OpIndex!(staticMap!(FunctionTypeOf, __traits(getOverloads, Mat3, "opIndex"))[1])
	);

	wrap_struct!(
		Mat4,
		PyName!"Mat4",
		Init!(double[16]),
		OpIndex!(staticMap!(FunctionTypeOf, __traits(getOverloads, Mat4, "opIndex"))[1])
	);

	wrap_struct!(
		Frame,
		Init!(Vec3, double, Vec3, Frame*, string, string),
		Member!"global_matrix",
		Member!"local_matrix",
		Member!"name",
		Member!"children",
		Member!"parent",
		Member!"axis",
		Def!(Frame.update, void function(Mat4*), PyName!"update"),
		Def!(Frame.get_frame_type),
		Def!(Frame.set_frame_type),
		Def!(Frame.set_rotation),
		Def!(Frame.local_rotation_axis),
		Def!(Frame.local_rotation_angle),
		Def!(Frame.local_position),
		Def!(Frame.rotate),
		Def!(Frame.translate),
		Def!(Frame.global_position),
		Def!(Frame.global_to_local),
		Def!(Frame.get_local_mat),
		Def!(Frame.get_global_mat),
		Def!(Frame.get_origin_in_frame_coordinate)
	);

	wrap_array!double;
	wrap_array!PyRotorGeometry;
	wrap_array!PyBladeGeometry;
	wrap_array!(opencopter.aircraft.BladeGeometryChunk);
	wrap_array!PyWingGeometry;
	wrap_array!PyWingPartGeometry;
	wrap_array!WingPartGeometryChunk;
	wrap_array!WingPartCtrlPointChunk;
	wrap_array!PyRotorInputState;
	wrap_array!PyWingInputState;
	wrap_array!PyAircraftState;
	wrap_array!PyRotorState;
	wrap_array!PyBladeState;
	wrap_array!PyWingState;
	wrap_array!PyWingPartState;
	wrap_array!(opencopter.aircraft.BladeStateChunk);
	wrap_array!WingPartStateChunk;
	wrap_array!WingPartCtrlPointStateChunk;
	wrap_array!PyWake;
	wrap_array!PyRotorWake;
	wrap_array!PyShedVortex;
	wrap_array!PyVortexFilament;
	wrap_array!PyWingLiftSurf;
	wrap_array!PyWingPartLiftingSurf;
	wrap_array!(opencopter.wake.FilamentChunk);
	wrap_array!(opencopter.vortexlattice.WingFilamentChunk);
	wrap_array!PyWingVortexFilament;
	wrap_array!PyShedVortex;
	wrap_array!PyBladeVortexInteraction;
	wrap_array!PyInteractionPerRotor;
	wrap_array!PyBWIinputs;
	wrap_array!(opencopter.bwi.BWIinputsChunk);
	wrap_array!(opencopter.bwi.InteractionPoints);
}

// Boilerplate take from Pyd so I don't have to use distutils to build

import pyd.def;
import pyd.exception;
import pyd.thread;

//extern(C) void PydMain();

version(Python_3_0_Or_Later) {
    import deimos.python.Python;

    // Python runs this last in its finalization. Unloading the library
    // afterwards makes druntime destroy the objects its GC still holds, and
    // some of them (pyd's PythonException, left by any error that passed
    // through a binding) release Python objects, which crashes without an
    // interpreter. The process is ending: leave them undestroyed.
    private extern(C) void skip_destructors_after_python() {
        import core.runtime : Runtime;
        Runtime.collectHandler = function bool(Object) => false;
    }

    extern(C) export PyObject* PyInit_libopencopter() {
        return pyd.exception.exception_catcher(delegate PyObject*() {
                pyd.thread.ensureAttached();
                pyd.def.pyd_module_name = "opencopter";
                PydMain();
                Py_AtExit(&skip_destructors_after_python);
                return pyd.def.pyd_modules[""];
                });
    }
}else version(Python_2_4_Or_Later) {
    extern(C) export void initlibopencopter() {
        pyd.exception.exception_catcher(delegate void() {
                pyd.thread.ensureAttached();
                pyd.def.pyd_module_name = "opencopter";
                PydMain();
                });
    }
}else static assert(false);

extern(C) void _Dmain(){
    // make druntime happy
}

version(Windows) {
	import core.sys.windows.windows;
	import core.sys.windows.dll;

	__gshared HINSTANCE g_hInst;


	extern (Windows)
	BOOL DllMain(HINSTANCE hInstance, ULONG ulReason, LPVOID pvReserved)
	{
		switch (ulReason)
		{
			case DLL_PROCESS_ATTACH:
				g_hInst = hInstance;
				dll_process_attach( hInstance, true );
				break;

			case DLL_PROCESS_DETACH:
				dll_process_detach( hInstance, true );
				break;

			case DLL_THREAD_ATTACH:
				dll_thread_attach( true, true );
				break;

			case DLL_THREAD_DETACH:
				dll_thread_detach( true, true );
				break;

		default:
			assert(0);
		}

		return true;
	}
} else {
	// This file requires the .so be compiled with '-nostartfiles'.
	// Also note that this is inferior to the Windows version: it does not call the
	// static constructors or unit tests. As far as I can tell, this can't be done
	// until Phobos is updated to explicitly allow it.
	extern(C) shared bool _D2rt6dmain212_d_isHaltingOb;
	alias _D2rt6dmain212_d_isHaltingOb _d_isHalting;
	extern(C) {

		void rt_init();
		void rt_term();
		extern (C) void gc_init();
		extern (C) void gc_init_nothrow();
		extern (C) void _d_register_conservative_gc();
		extern (C) void  rt_moduleTlsDtor() nothrow;
		extern (C) void  rt_moduleTlsCtor() nothrow;

		version(LDC) {
			pragma(LDC_global_crt_ctor)
				void hacky_init() {
					rt_init();
				}

			pragma(LDC_global_crt_dtor)
				void hacky_fini() {
					if(!_d_isHalting){
						rt_term();
					}
				}
		}else{
			void hacky_init() {
				rt_init();
			}

			void hacky_fini() {
				if(!_d_isHalting){
					rt_term();
				}
			}
		}

	} /* extern(C) */
}
