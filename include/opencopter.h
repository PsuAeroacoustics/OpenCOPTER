#ifndef OPENCOPTER_H
#define OPENCOPTER_H

/**
 * C API for OpenCOPTER.
 *
 * This header provides a stable C interface to the OpenCOPTER simulation
 * library. The interface uses opaque pointers for all complex types,
 * allowing C++ (or any other language) consumers to interact with the
 * D library without needing D runtime dependencies or tooling.
 *
 * Author: OpenCOPTER Team
 * License: MIT
 */

#include <stddef.h>
#include <stdint.h>

// ========================================================================
//  Value Type Definitions
// ========================================================================

/**
 * 3D vector with double precision components
 */
typedef struct {
    double x;
    double y;
    double z;
} OC_Vec3;

/**
 * 4D vector with double precision components
 */
typedef struct {
    double x;
    double y;
    double z;
    double w;
} OC_Vec4;

/**
 * 3x3 matrix stored as a flat array of 9 doubles
 */
typedef struct {
    double data[9];
} OC_Mat3;

/**
 * 4x4 matrix stored as a flat array of 16 doubles
 */
typedef struct {
    double data[16];
} OC_Mat4;

/**
 * Atmospheric properties
 */
typedef struct {
    double density;
    double dynamic_viscosity;
    double kinematic_viscosity;
    double speed_of_sound;
} OC_Atmosphere;

/**
 * Induced velocities for 8 points
 */
typedef struct {
    double v_x[8];
    double v_y[8];
    double v_z[8];
} OC_InducedVelocities;

// ========================================================================
//  Enum Definitions
// ========================================================================

/**
 * Direction enumeration
 */
typedef enum {
    OC_CLOCKWISE = 0,
    OC_COUNTER_CLOCKWISE = 1
} OC_Direction;

/**
 * Frame type enumeration
 */
typedef enum {
    OC_AIRCRAFT_FRAME = 0,
    OC_CONNECTION_FRAME = 1,
    OC_ROTOR_FRAME = 2,
    OC_BLADE_FRAME = 3,
    OC_WING_FRAME = 4
} OC_FrameType;

// ========================================================================
//  Opaque Type Definitions
// ========================================================================

typedef struct OC_Aircraft OC_Aircraft;
typedef struct OC_AircraftInputState OC_AircraftInputState;
typedef struct OC_AircraftState OC_AircraftState;
typedef struct OC_BladeGeometry OC_BladeGeometry;
typedef struct OC_BladeState OC_BladeState;
typedef struct OC_BladeAirfoil OC_BladeAirfoil;
typedef struct OC_AirfoilModel OC_AirfoilModel;
typedef struct OC_Frame OC_Frame;
typedef struct OC_Inflow OC_Inflow;
typedef struct OC_HuangPeters OC_HuangPeters;
typedef struct OC_NullInflow OC_NullInflow;
typedef struct OC_WingInflow OC_WingInflow;
typedef struct OC_RotorGeometry OC_RotorGeometry;
typedef struct OC_RotorInputState OC_RotorInputState;
typedef struct OC_RotorState OC_RotorState;
typedef struct OC_RotorWake OC_RotorWake;
typedef struct OC_VortexFilament OC_VortexFilament;
typedef struct OC_Wake OC_Wake;
typedef struct OC_WakeHistory OC_WakeHistory;
typedef struct OC_WingGeometry OC_WingGeometry;
typedef struct OC_WingInputState OC_WingInputState;
typedef struct OC_WingLiftSurf OC_WingLiftSurf;
typedef struct OC_WingPartGeometry OC_WingPartGeometry;
typedef struct OC_WingState OC_WingState;
typedef struct OC_VtkRotor OC_VtkRotor;
typedef struct OC_VtkRotorSurface OC_VtkRotorSurface;
typedef struct OC_VtkWing OC_VtkWing;
typedef struct OC_VtkWake OC_VtkWake;
typedef struct OC_VtkWingWake OC_VtkWingWake;

#ifdef __cplusplus
extern "C" {
#endif

// Helper function to create a vector
inline OC_Vec3 vec3(double x, double y, double z) {
    OC_Vec3 v;
    v.x = x;
    v.y = y;
    v.z = z;
    return v;
}

// ========================================================================
//  Configuration
// ========================================================================

size_t oc_chunk_size();

// ========================================================================
//  Direction helpers
// ========================================================================

OC_Direction oc_direction_clockwise();
OC_Direction oc_direction_counter_clockwise();

// ========================================================================
//  Matrix helpers
// ========================================================================

OC_Mat3 oc_mat3_identity();
OC_Mat4 oc_mat4_identity();

// ========================================================================
//  Frame API
// ========================================================================

OC_Frame* oc_frame_create(OC_Vec3 axis, double angle, OC_Vec3 translation,
                          OC_Frame* parent, const char* name, int frame_type);
void oc_frame_destroy(OC_Frame* frame);
void oc_frame_set_rotation(OC_Frame* frame, OC_Vec3 axis, double angle);
void oc_frame_rotate(OC_Frame* frame, OC_Vec3 axis, double angle);
void oc_frame_translate(OC_Frame* frame, OC_Vec3 translation);
void oc_frame_set_local_position(OC_Frame* frame, OC_Vec3 pos);
void oc_frame_set_local_position_xyz(OC_Frame* frame, double x, double y, double z);
void oc_frame_update(OC_Frame* frame, const OC_Mat4* parent_global_mat);
const OC_Mat4* oc_frame_get_local_matrix(const OC_Frame* frame);
const OC_Mat4* oc_frame_get_global_matrix(const OC_Frame* frame);
const OC_Mat4* oc_frame_get_inverse_global_matrix(const OC_Frame* frame);

/** Set children array for a Frame */
void oc_frame_set_children(OC_Frame* frame, OC_Frame** children, size_t num_children);

/** Get parent frame */
OC_Frame* oc_frame_get_parent(OC_Frame* frame);

/** Set frame type for a frame */
void oc_frame_set_frame_type(OC_Frame* frame, int frame_type);

/** Set name for a frame */
void oc_frame_set_name(OC_Frame* frame, const char* name);

/** Get children array for a frame. Returns NULL if no children. */
OC_Frame** oc_frame_get_children(OC_Frame* frame);

/** Get the number of children for a frame. */
size_t oc_frame_get_children_count(OC_Frame* frame);

// ========================================================================
//  Aircraft API
// ========================================================================

OC_Aircraft* oc_aircraft_create(size_t num_rotors, size_t num_wings);
void oc_aircraft_destroy(OC_Aircraft* ac);
OC_Frame* oc_aircraft_get_root_frame(OC_Aircraft* ac);

/** Set rotors on an Aircraft */
void oc_aircraft_set_rotors(OC_Aircraft* ac, OC_RotorGeometry** rotors, size_t num_rotors);

/** Get the number of rotors on an Aircraft. */
size_t oc_aircraft_get_num_rotors(const OC_Aircraft* ac);

/** Get RotorGeometry by index. Returns non-owning pointer (owned by Aircraft). Returns NULL if index is out of bounds. */
OC_RotorGeometry* oc_aircraft_get_rotor(OC_Aircraft* ac, size_t rotor_idx);

// ========================================================================
//  RotorGeometry API
// ========================================================================

OC_RotorGeometry* oc_rotor_geometry_create(size_t num_blades, OC_Vec3 origin,
                                           double radius, double solidity);
void oc_rotor_geometry_destroy(OC_RotorGeometry* geom);
void oc_rotor_geometry_set_solidity(OC_RotorGeometry* rotor, double solidity);
void oc_rotor_geometry_set_blades(OC_RotorGeometry* rotor, OC_BladeGeometry** blades, size_t num_blades);

/** Set frame on a RotorGeometry */
void oc_rotor_geometry_set_frame(OC_RotorGeometry* rotor, OC_Frame* frame);

/** Get the Frame associated with a RotorGeometry. Returns non-owning pointer. May return NULL if no frame is set. */
OC_Frame* oc_rotor_geometry_get_frame(const OC_RotorGeometry* rotor);

// ========================================================================
//  BladeGeometry API
// ========================================================================

OC_BladeGeometry* oc_blade_geometry_create(size_t num_elements, double azimuth_offset,
                                           double average_chord, OC_BladeAirfoil* airfoil,
                                           double r_c);
void oc_blade_geometry_destroy(OC_BladeGeometry* geom);
void oc_blade_geometry_set_twist(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_chord(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_radius(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_C_l_alpha(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_alpha_0(OC_BladeGeometry* geom, double* data, size_t len);
/* Quarter chord offset over the radius along the blade frame's y (xi) and its angle atan(dxi/dr) in radians (sweep).
 * +y is toward the leading edge for counter-clockwise rotation, so both are negative for a swept-back tip there, and
 * toward the trailing edge for clockwise. Set both; xi_p is not used. */
void oc_blade_geometry_set_sweep(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_xi(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_thickness(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_set_xi_p(OC_BladeGeometry* geom, double* data, size_t len);
void oc_blade_geometry_compute_vectors(OC_BladeGeometry* geom);
OC_Frame* oc_blade_geometry_get_frame(const OC_BladeGeometry* geom);
void oc_blade_geometry_set_frame(OC_BladeGeometry* geom, OC_Frame* frame);

/** Set blade_length on a BladeGeometry */
void oc_blade_geometry_set_blade_length(OC_BladeGeometry* geom, double length);

/** Set azimuth_offset on a BladeGeometry */
void oc_blade_geometry_set_azimuth_offset(OC_BladeGeometry* geom, double offset);

/** Bound-circulation models (see OC_NearWakeSettings). Value 0, the original
 * legacy model, was removed and is rejected. */
#define OC_BOUND_CIRCULATION_NEAR_WAKE 1

/**
 * Bound-circulation and trailed-wake model of a blade.
 *
 * model: OC_BOUND_CIRCULATION_NEAR_WAKE (default) solves the Weissinger-L
 *   circulation with trailers truncated after `angle` radians of rotation,
 *   where the blade's own vortex-wake trailers take over, and with the airfoil
 *   table inside the solve, so section lift equals the Kutta-Joukowski lift of
 *   the circulation.
 * angle: near-wake length in radians of rotation (default 40 deg); finite,
 *   and rounded to whole chunks of time steps.
 * num_trailers: trailed vortices per blade, the tip vortex plus
 *   num_trailers - 1 inboard trailers; 0 is the default, 2.
 * inboard_core_radius: initial core radius of inboard trailers, in average chords.
 * tolerance, max_iterations: convergence of the near-wake solve.
 * shed_core_radius: core radius of the shed vortices, in average chords;
 *   0 is the default, 0.25.
 * reversed_tip_vortex: nonzero trails a pair of opposite vortices where the tip
 *   is loaded the other way from the circulation peak; 0 (default) is one
 *   vortex with the peak's circulation.
 * sheet_filaments: filaments that carry the vortex sheet outboard of the
 *   circulation peak while it rolls up, plus one for a reversed tip; at most
 *   16. 0 is the default, 4; 1 is a single tip vortex.
 * chord_samples: points across the chord where a section takes the trailed
 *   vortices' velocity, at most 8; 0 is the default, 4; 1 is the quarter
 *   chord alone.
 * far_wake_distance: distance in average chords past which the trailed
 *   vortices act lumped, to save time; 0 is the default, 6; INFINITY never
 *   lumps them.
 * The last five come last, so positional initializers that leave them out
 * keep the defaults.
 */
typedef struct OC_NearWakeSettings {
    int model;
    double angle;
    size_t num_trailers;
    double inboard_core_radius;
    double tolerance;
    size_t max_iterations;
    double shed_core_radius;
    int reversed_tip_vortex;
    size_t sheet_filaments;
    size_t chord_samples;
    double far_wake_distance;
} OC_NearWakeSettings;

/** Default near-wake settings. */
OC_NearWakeSettings oc_near_wake_settings_default(void);
/** Near-wake settings of a BladeGeometry. */
OC_NearWakeSettings oc_blade_geometry_get_near_wake(const OC_BladeGeometry* geom);
/** Set the near-wake settings of a BladeGeometry. Returns 0, or -1 (and
 *  changes nothing) for a null argument or an invalid setting. */
int oc_blade_geometry_set_near_wake(OC_BladeGeometry* geom, const OC_NearWakeSettings* settings);
/* Drag of the blade's non-lifting root end, from r_start (over R) out to the
 * first section: drag only, coefficient c_d on the velocity normal to the span
 * and on chord (over R; 0 for the first section's). c_d = 0 disables it.
 * Returns 0, or -1 for invalid settings. */
int oc_blade_geometry_set_root_drag(OC_BladeGeometry* geom, double r_start, double c_d, double chord);

/** Get azimuth_offset from a BladeGeometry */
double oc_blade_geometry_get_azimuth_offset(const OC_BladeGeometry* geom);

// ========================================================================
//  WingGeometry API
// ========================================================================

OC_WingGeometry* oc_wing_geometry_create(size_t num_parts, OC_Vec3 origin, double wing_span);
void oc_wing_geometry_destroy(OC_WingGeometry* geom);
void oc_wing_part_geometry_set_chord(OC_WingPartGeometry* wg, double* data, size_t len);
void oc_wing_part_geometry_set_twist(OC_WingPartGeometry* wg, double* data, size_t len);
void oc_wing_part_geometry_set_sweep(OC_WingPartGeometry* wg, double* data, size_t len);
void oc_wing_part_geometry_set_y_span(OC_WingPartGeometry* wg, double* data, size_t len);
void oc_wing_geometry_set_ctrl_points(OC_WingGeometry* wing, size_t spanwise_nodes,
                                      size_t chordwise_nodes, double camber);

// ========================================================================
//  AircraftInputState API
// ========================================================================

OC_AircraftInputState* oc_aircraft_input_state_create(size_t num_rotors, size_t* num_blades, size_t num_wings);
OC_AircraftInputState* oc_aircraft_input_state_create_with_chunks(size_t num_rotors, size_t* num_blades, size_t num_wings, size_t* num_chunks);
void oc_aircraft_input_state_destroy(OC_AircraftInputState* input);
OC_RotorInputState* oc_aircraft_input_get_rotor_input(OC_AircraftInputState* input, size_t rotor_idx);
void oc_aircraft_input_set_blade_pitch(OC_AircraftInputState* input, size_t rotor_idx, size_t blade_idx, double pitch);
double oc_aircraft_input_get_blade_pitch(OC_AircraftInputState* input, size_t rotor_idx, size_t blade_idx);

// ========================================================================
//  RotorInputState API
// ========================================================================

void oc_rotor_input_set_angular_velocity(OC_RotorInputState* input, double omega);
double oc_rotor_input_get_angular_velocity(OC_RotorInputState* input);
void oc_rotor_input_set_angular_accel(OC_RotorInputState* input, double alpha);
double oc_rotor_input_get_angular_accel(OC_RotorInputState* input);
/* Distance of the blades' flap hinge from the shaft, over the rotor radius
 * (default 0): a section's plunge from the flapping rate is (r - offset) beta_dot. */
void oc_rotor_input_set_flap_hinge_offset(OC_RotorInputState* input, double offset);
double oc_rotor_input_get_flap_hinge_offset(OC_RotorInputState* input);
void oc_rotor_input_set_azimuth(OC_RotorInputState* input, double azimuth);
double oc_rotor_input_get_azimuth(OC_RotorInputState* input);
void oc_rotor_input_set_r_0(OC_RotorInputState* input, double* r_0, size_t len);
void oc_rotor_input_get_r_0(const OC_RotorInputState* input, double* result_out, size_t len);
void oc_rotor_input_set_blade_flapping(OC_RotorInputState* input, double* flapping, size_t len);
void oc_rotor_input_get_blade_flapping(const OC_RotorInputState* input, double* result_out, size_t len);
void oc_rotor_input_set_blade_flapping_rate(OC_RotorInputState* input, double* flapping_rate, size_t len);
void oc_rotor_input_get_blade_flapping_rate(const OC_RotorInputState* input, double* result_out, size_t len);

// ========================================================================
//  BladeInputState per-blade scalar setters/getters
//  Write to blade_inputs[blade_idx].<field>, overriding legacy arrays
//  via the double.infinity sentinel mechanism.
// ========================================================================

void oc_rotor_input_set_blade_input_pitch(OC_RotorInputState* input, size_t blade_idx, double pitch);
double oc_rotor_input_get_blade_input_pitch(const OC_RotorInputState* input, size_t blade_idx);
void oc_rotor_input_set_blade_input_flapping(OC_RotorInputState* input, size_t blade_idx, double flapping);
double oc_rotor_input_get_blade_input_flapping(const OC_RotorInputState* input, size_t blade_idx);
void oc_rotor_input_set_blade_input_flapping_rate(OC_RotorInputState* input, size_t blade_idx, double rate);
double oc_rotor_input_get_blade_input_flapping_rate(const OC_RotorInputState* input, size_t blade_idx);
/** Feathering rate of a blade, rad/s, nose up positive; 0 (default) is none. */
void oc_rotor_input_set_blade_input_pitch_rate(OC_RotorInputState* input, size_t blade_idx, double rate);
double oc_rotor_input_get_blade_input_pitch_rate(const OC_RotorInputState* input, size_t blade_idx);
void oc_rotor_input_set_blade_input_r0(OC_RotorInputState* input, size_t blade_idx, double r0);
double oc_rotor_input_get_blade_input_r0(const OC_RotorInputState* input, size_t blade_idx);

// ========================================================================
//  BladeInputState per-station array zero-copy accessors
//  Returns a mutable pointer to the contiguous double[] backing the
//  Chunk[num_chunks] storage. The pointer is valid for the lifetime
//  of the RotorInputState object. Writing through the pointer directly
//  modifies the D-internal state.
//  Returns null if blade_idx is out of bounds or the array is unallocated.
//  out_len receives the total number of doubles (num_chunks * chunk_size).
// ========================================================================

double* oc_rotor_input_get_blade_flap_deflection_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);
double* oc_rotor_input_get_blade_lag_deflection_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);
double* oc_rotor_input_get_blade_twist_deflection_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);
/** Rate of the elastic twist, rad/s, nose up positive. */
double* oc_rotor_input_get_blade_twist_rate_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);
double* oc_rotor_input_get_blade_flap_velocity_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);
double* oc_rotor_input_get_blade_lag_velocity_ref(OC_RotorInputState* input, size_t blade_idx, size_t* out_len);

// ========================================================================
//  AircraftState API
// ========================================================================

OC_AircraftState* oc_aircraft_state_create(
    size_t num_rotors,
    const size_t* num_blades,
    size_t num_elements,
    size_t num_wings,
    const size_t* num_wing_parts,
    size_t num_span_nodes,
    size_t num_chord_nodes,
    OC_Aircraft* aircraft,
    OC_Inflow** rotor_inflows,
    OC_Inflow** wing_inflows,
    const double* direction /* of each rotor, as its sign: 1 or -1 */
);
void oc_aircraft_state_destroy(OC_AircraftState* state);
void oc_aircraft_state_set_freestream(OC_AircraftState* state, const OC_Vec4* freestream);
void oc_aircraft_state_get_freestream(const OC_AircraftState* state, OC_Vec4* result_out);

/*
 * A fuselage, in potential flow: source panels on its surface that let no air
 * through, with the freestream and the velocity of the rotors' blades and wake
 * and of the wings arriving at it. Its velocity acts on the blades and the
 * wings and moves the wake. Wings act on its pressures as in steady flow: the
 * pressure of a change of their lift is left out. There is none by default.
 *
 * set_fuselage: corners holds x, y and z of the four corners of each panel, m,
 * in the axes of frame, counter-clockwise seen from outside (12*num_panels
 * values; a triangle repeats a corner). The panels must close the surface. The
 * frame must outlive the state.
 *
 * set_fuselage_update: the flow around the fuselage is solved every `steps`
 * steps, 1 by default, and stays as it is in between.
 *
 * get_fuselage_pressures: the pressure at the center of each panel less that
 * far upstream, over density, m^2/s^2 (num_panels values).
 * get_fuselage_velocities: the velocity of the air there, x, y and z in the
 * axes of frame for each panel, m/s (3*num_panels values).
 *
 * These return 0, or -1 for a null argument, invalid values or no fuselage.
 * fuselage_panels returns the number of panels, 0 without a fuselage.
 */
int oc_aircraft_state_set_fuselage(OC_AircraftState* state, OC_Frame* frame, const double* corners, size_t num_panels);
int oc_aircraft_state_set_fuselage_update(OC_AircraftState* state, size_t steps);
size_t oc_aircraft_state_fuselage_panels(const OC_AircraftState* state);
int oc_aircraft_state_get_fuselage_pressures(const OC_AircraftState* state, double* pressures_out);
int oc_aircraft_state_get_fuselage_velocities(const OC_AircraftState* state, double* velocities_out);

// ========================================================================
//  State accessors
// ========================================================================

void oc_rotor_state_get_C_T(const OC_RotorState* state, double* result_out);
void oc_rotor_state_set_C_T(OC_RotorState* state, double C_T);
void oc_rotor_state_get_C_Q(const OC_RotorState* state, double* result_out);
void oc_rotor_state_set_C_Q(OC_RotorState* state, double C_Q);
void oc_rotor_state_get_C_Mx(const OC_RotorState* state, double* result_out);
void oc_rotor_state_get_C_My(const OC_RotorState* state, double* result_out);
void oc_aircraft_state_get_rotor_C_T(const OC_AircraftState* state, size_t rotor_idx, double* result_out);
void oc_aircraft_state_get_rotor_C_Q(const OC_AircraftState* state, size_t rotor_idx, double* result_out);

/** Get RotorState pointer from AircraftState by index. Returns non-owning pointer. */
OC_RotorState* oc_aircraft_state_get_rotor_state(OC_AircraftState* state, size_t rotor_idx);

/** Get number of rotors in an AircraftState. */
size_t oc_aircraft_state_get_rotor_count(OC_AircraftState* state);

/** Get BladeState pointer from RotorState by index. Returns non-owning pointer. */
OC_BladeState* oc_rotor_state_get_blade_state(OC_RotorState* state, size_t blade_idx);

/** Get number of blades in a RotorState. */
size_t oc_rotor_state_get_blade_count(OC_RotorState* state);

// ========================================================================
//  BladeState API
// ========================================================================

void oc_blade_state_fill_dC_T(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_Db(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_Db_profile(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_Db_induced(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dynamic_dC_Db_profile(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dynamic_dC_Db_induced(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_N(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_c(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_D(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_T_dot(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_Q(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_L(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_l(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_Mz(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_My(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_M(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_u_p(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dynamic_u_p(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_u_t(const OC_BladeState* bs, double* data, size_t len);
/* Spanwise air velocity (outward, over the tip speed) and spanwise in-plane
 * force (outward, normalised as dC_T; zero without yawed flow). */
void oc_blade_state_fill_u_r(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_dC_R(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_aoa(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_aoa_eff(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_gamma(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_r_c(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_x(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_y(const OC_BladeState* bs, double* data, size_t len);
void oc_blade_state_fill_z(const OC_BladeState* bs, double* data, size_t len);

// Float variants
void oc_blade_state_fill_dC_Df(const OC_BladeState* bs, float* data, size_t len);
void oc_blade_state_fill_dC_Nf(const OC_BladeState* bs, float* data, size_t len);
void oc_blade_state_fill_dC_cf(const OC_BladeState* bs, float* data, size_t len);
void oc_blade_state_fill_dC_Tf(const OC_BladeState* bs, float* data, size_t len);
void oc_blade_state_fill_dC_Qf(const OC_BladeState* bs, float* data, size_t len);

// Blade state scalar getters
double oc_blade_state_get_azimuth(const OC_BladeState* bs);
double oc_blade_state_get_C_T(const OC_BladeState* bs);
double oc_blade_state_get_C_Q(const OC_BladeState* bs);
double oc_blade_state_get_C_L(const OC_BladeState* bs);
double oc_blade_state_get_C_D(const OC_BladeState* bs);
/* In-plane forces of the blade: against the rotation, and spanwise outward
 * (zero without yawed flow). Like C_T they include the root end. */
double oc_blade_state_get_C_Db(const OC_BladeState* bs);
double oc_blade_state_get_C_R(const OC_BladeState* bs);

// ========================================================================
//  Wake API
// ========================================================================

OC_Wake* oc_wake_create(size_t num_rotors, size_t num_blades,
                        size_t wake_history, size_t radial_elements,
                        const size_t* shed_history, const size_t* shed_release);
void oc_wake_destroy(OC_Wake* wake);
void oc_vortex_filament_fill_x(const OC_VortexFilament* fil, double* data, size_t len);
void oc_vortex_filament_fill_y(const OC_VortexFilament* fil, double* data, size_t len);
void oc_vortex_filament_fill_z(const OC_VortexFilament* fil, double* data, size_t len);
void oc_vortex_filament_fill_gamma(const OC_VortexFilament* fil, double* data, size_t len);
void oc_vortex_filament_fill_r_c(const OC_VortexFilament* fil, double* data, size_t len);
void oc_vortex_filament_fill_v_z(const OC_VortexFilament* fil, double* data, size_t len);

// ========================================================================
//  WakeHistory API
// ========================================================================

OC_WakeHistory* oc_wake_history_create(
    size_t num_rotors, size_t num_blades,
    size_t wake_history, size_t time_history, size_t radial_elements,
    const size_t* shed_history, const size_t* shed_release,
    double a1, int hybrid);
void oc_wake_history_destroy(OC_WakeHistory* history);
void oc_wake_history_push_back(OC_WakeHistory* history);
OC_Wake* oc_wake_history_get_wake(OC_WakeHistory* history, size_t idx);

// ========================================================================
//  RotorWake / VortexFilament accessors
// ========================================================================

OC_RotorWake* oc_wake_get_rotor_wake(OC_Wake* wake, size_t rotor_idx);
OC_VortexFilament* oc_rotor_wake_get_tip_vortex(OC_RotorWake* rotor_wake, size_t blade_idx);

// ========================================================================
//  Inflow Model API
// ========================================================================

double oc_inflow_wake_skew(OC_Inflow* inflow);
OC_Frame* oc_inflow_get_frame(OC_Inflow* inflow);
const OC_Mat4* oc_inflow_get_inverse_global_frame(OC_Inflow* inflow);
/* Advance one inflow model by dt. A model may refuse the step, as the
 * Huang-Peters model does when its states diverge: they are then
 * not to be used, and oc_simulation_last_error() describes it ("" after a step
 * that was taken). */
void oc_inflow_update(OC_Inflow* inflow, OC_AircraftState* ac_state, OC_Wake* wake, double dt);
/* Writes one scalar inflow value per query point: result_out holds `len`
 * doubles, not a 3-component vector per point. */
void oc_inflow_at(OC_Inflow* inflow, const double* x, const double* y, const double* z, double* result_out, size_t len);
void oc_inflow_update_wing_circulation(OC_Inflow* inflow, OC_WingState* wing_state);
void oc_inflow_update_wing_dC_L(OC_Inflow* inflow, OC_WingState* wing_state);
OC_InducedVelocities oc_inflow_compute_wing_induced_vel_on_blade(OC_Inflow* inflow, const double* x, const double* y, const double* z);
void oc_inflow_destroy(OC_Inflow* inflow);

// Inflow factory functions
OC_Inflow* oc_huang_peters_create(long _Mo, long _Me, OC_RotorGeometry* rotor, OC_RotorInputState* rotor_input, double dt);
OC_Inflow* oc_null_inflow_create(OC_RotorGeometry* rotor, OC_RotorInputState* rotor_input);
OC_Inflow* oc_wing_inflow_create(OC_WingGeometry* wing, OC_WingInputState* wing_inputs, OC_WingLiftSurf* wing_lift_surf);

// ========================================================================
//  WingLiftSurf API
// ========================================================================

void oc_wing_set_vortex_geometry(OC_WingLiftSurf* lift_surf, OC_WingGeometry* wing, size_t spanwise_chunks, size_t chordwise_nodes);

// ========================================================================
//  Simulation API
// ========================================================================

/*
 * Advance the simulation one step. Returns 0 on success, -1 for a null
 * argument, and 1 when the step failed, for instance a near-wake circulation
 * solve that did not converge or produced a non-finite value;
 * oc_simulation_last_error() then describes it (rotor, blade, step, worst
 * station, residual, iterations). When a blade's circulation solve fails,
 * the step has not updated the wake history or the inflow, and its blade and
 * rotor loads must not be used. When the fuselage's solve fails (a wake
 * velocity at a panel that is not finite: the wake has diverged), or an
 * inflow model refuses the step (the Huang-Peters states have diverged),
 * the wake has already moved and the run cannot be continued.
 */
int oc_simulation_step(OC_AircraftState* ac_state, OC_Aircraft* aircraft,
                       OC_AircraftInputState* ac_input_state, OC_WakeHistory* wake_history,
                       const OC_Atmosphere* atmo, size_t iteration, double dt,
                       int track_bwi_events, int converged);
/* Description of the last oc_simulation_step or oc_inflow_update failure on this thread; "" after a success. */
const char* oc_simulation_last_error(void);
void oc_basic_aircraft_rotor_dynamics(OC_AircraftInputState* input, double dt);
double oc_basic_single_rotor_dynamics(OC_RotorInputState* input, double dt);

// ========================================================================
//  Utility Functions
// ========================================================================

double get_blade_pitch(OC_AircraftInputState* input, size_t rotor_idx, size_t blade_idx);
void oc_set_wing_ctrl_pt_geometry(OC_WingGeometry* wing, size_t spanwise_nodes, size_t chordwise_nodes, double camber);

/**
 * Generate radial distribution points using the OpenCOPTER half-cosine method.
 * Returns actual number of points written (may be padded for chunk alignment).
 */
double* oc_generate_radius_points(size_t* n_sections, double root_cutout);

// ========================================================================
//  VTK Output API
// ========================================================================

OC_VtkRotor* oc_build_vtu_rotor(OC_RotorGeometry* rotor);
void oc_write_rotor_vtu(const char*, size_t, size_t, OC_VtkRotor*, OC_AircraftState*, OC_RotorGeometry*);
void oc_write_rotors_vtu(const char*, size_t, OC_VtkRotor**, size_t, OC_AircraftState*, OC_Aircraft*);
void oc_vtk_rotor_destroy(OC_VtkRotor* vtk);
/* The surface of the blades, for drawing them: contour_x holds the chordwise positions of the points around a section (1 at the
 * trailing edge, over the upper surface to 0 and back along the lower one), contour_z their heights over the chord, for each element
 * of each blade, points fastest. Returns NULL if num_z isn't num_contour times the number of elements of all blades. */
OC_VtkRotorSurface* oc_build_vtu_rotor_surface(OC_RotorGeometry* rotor, const double* contour_x, size_t num_contour, const double* contour_z, size_t num_z);
void oc_write_rotor_surface_vtu(const char*, size_t iteration, size_t rotor_idx, OC_VtkRotorSurface*, OC_AircraftState*, OC_RotorGeometry*);
void oc_vtk_rotor_surface_destroy(OC_VtkRotorSurface* vtk);
OC_VtkWing* oc_build_vtu_wing(OC_WingGeometry* wing);
void oc_write_wing_vtu(const char*, size_t, size_t, OC_VtkWing*, OC_AircraftState*, OC_WingGeometry*);
void oc_vtk_wing_destroy(OC_VtkWing* vtk);
OC_VtkWake* oc_build_vtu_wake(OC_Wake* wake);
void oc_write_wake_vtu(const char*, size_t, OC_VtkWake*, OC_Wake*);
void oc_vtk_wake_destroy(OC_VtkWake* vtk);
OC_VtkWingWake* oc_build_vtu_wing_wake(OC_WingGeometry*, OC_WingLiftSurf*);
void oc_write_wing_wake_vtu(const char*, size_t, size_t, OC_VtkWingWake*, OC_WingGeometry*, OC_WingLiftSurf*, OC_WingInputState*);
void oc_vtk_wing_wake_destroy(OC_VtkWingWake* vtk);
void oc_write_wake_field_vtu(const char*, OC_AircraftState*, OC_Wake*, double, double, double, double, double, double, size_t, size_t, size_t);

// ========================================================================
//  Airfoil Model API
// ========================================================================

OC_AirfoilModel* oc_thin_airfoil_create(double C_l_alpha_0);
OC_AirfoilModel* oc_aero_das_create(double* alpha, size_t alpha_len,
                                    double* CL, size_t cl_len,
                                    double* CD, size_t cd_len,
                                    double tbyc, double AR);
OC_AirfoilModel* oc_aero_das_from_xfoil_polar(const char* filename, double tbyc);
OC_AirfoilModel* oc_c81_from_file(const char* filename);
void oc_airfoil_model_destroy(OC_AirfoilModel* af);
double oc_airfoil_get_Cl(const OC_AirfoilModel* af, double alpha, double mach);
double oc_airfoil_get_Cd(const OC_AirfoilModel* af, double alpha, double mach);
double oc_airfoil_lift_curve_slope(const OC_AirfoilModel* af);
double oc_airfoil_zero_lift_aoa(const OC_AirfoilModel* af);

/* Queries with the full section conditions. A NaN Reynolds number means
 * "unknown": models that need one use their reference value. tip_relief_dmach
 * is read only by the compressible drag-divergence model. */
double oc_airfoil_get_Cl_at(const OC_AirfoilModel* af, double alpha, double mach, double reynolds, double tip_relief_dmach);
double oc_airfoil_get_Cd_at(const OC_AirfoilModel* af, double alpha, double mach, double reynolds, double tip_relief_dmach);

/* Message describing why the most recent airfoil constructor on this thread
 * returned NULL ("" after a success). Valid until the next constructor call. */
const char* oc_airfoil_last_error(void);

/* --- libNeuralFoil ---------------------------------------------------------
 * Coefficients from the NeuralFoil network as functions of angle of attack
 * and Reynolds number. The network is precomputed onto an
 * (alpha, log Re) table, extended past stall to +-180 deg with Viterna-Corrigan,
 * and sampled bilinearly. NeuralFoil is incompressible: wrap it with
 * oc_compressible_airfoil_create() for rotor work.
 *
 * Initialize options with oc_neuralfoil_options_default(), then change fields.
 * NULL string fields select the defaults; NULL options means all defaults. */
typedef struct OC_NeuralFoilOptions {
    const char* model_size;   /* xxsmall..xxxlarge; NULL = "xlarge" */
    const char* data_file;    /* NULL = <resource dir>/nn-<model_size>.npz */
    const char* scale_file;   /* NULL = <resource dir>/scaled_input_distribution.npz */
    double n_crit;            /* transition criterion (9) */
    double xtr_upper;         /* forced transition x/c (1) */
    double xtr_lower;
    int cst_weights_per_side; /* CST fit order (8) */
    double reference_reynolds;/* used when a query has no Reynolds number, and for
                                 the lift-curve slope and zero-lift angle (1e6) */
    double table_alpha_min_deg;   /* raw network sweep (-20, 100, 0.1) */
    double table_alpha_max_deg;
    double table_alpha_step_deg;
    double table_re_min;          /* log-spaced Reynolds axis (1e4, 2e7, 48) */
    double table_re_max;
    int table_n_re;
    double table_viterna_cd_max;  /* Viterna-Corrigan cd near 90 deg (2.01) */
} OC_NeuralFoilOptions;

/* 1 when this library was built with libNeuralFoil. */
int oc_neuralfoil_available(void);
void oc_neuralfoil_options_default(OC_NeuralFoilOptions* out_options);
/* Coordinates in Selig order: trailing edge, upper surface, leading edge,
 * lower surface, trailing edge. */
OC_AirfoilModel* oc_neuralfoil_create(const double* x, const double* y, size_t n, const OC_NeuralFoilOptions* options);
/* code: "0012", "NACA 2412", ... */
OC_AirfoilModel* oc_neuralfoil_create_naca4(const char* code, const OC_NeuralFoilOptions* options);
OC_AirfoilModel* oc_neuralfoil_create_from_selig_file(const char* filename, const OC_NeuralFoilOptions* options);

/* --- Compressibility corrections ------------------------------------------
 * Wraps any airfoil model with
 *  - a Prandtl-Glauert lift correction from reference_mach to the section Mach,
 *    tapered out over stall_taper_deg past stall (NaN stall angles = detect) and
 *    held at the drag-divergence Mach M_dd(alpha) below, where the subcritical
 *    theory ends (the calibrated constants when the drag model is off), and
 *  - a drag-divergence increment k_dd (M - dM_tip - M_dd)^3 above
 *    M_dd = m_dd0 - k_alpha |alpha - alpha_0| (floored at m_dd_floor); off when
 *    m_dd0 or k_dd is zero.
 * Prandtl-Glauert is refused for a C81 deck, which already carries Mach.
 * oc_compressibility_options_prandtl_glauert_drag_divergence() selects Prandtl-Glauert plus
 * drag constants calibrated against rotor profile-power data (m_dd0 0.76,
 * k_alpha 1.35, k_dd 30); pair it with
 * oc_blade_airfoil_set_tip_relief(blade_af, 0.08, 1.0). */
typedef struct OC_CompressibilityOptions {
    int prandtl_glauert;
    double reference_mach;
    double stall_taper_deg;
    double stall_pos_deg;
    double stall_neg_deg;
    double m_dd0;
    double k_alpha;
    double k_dd;
    double m_dd_floor;
} OC_CompressibilityOptions;

void oc_compressibility_options_default(OC_CompressibilityOptions* out_options);
void oc_compressibility_options_prandtl_glauert_drag_divergence(OC_CompressibilityOptions* out_options);
/* The returned model keeps base alive; base may be destroyed independently. */
OC_AirfoilModel* oc_compressible_airfoil_create(OC_AirfoilModel* base, const OC_CompressibilityOptions* options);

// ========================================================================
//  BladeAirfoil API
// ========================================================================

OC_BladeAirfoil* oc_blade_airfoil_create_basic(size_t num_elements, double C_l_alpha_0);
/* extents: the first and the last blade element of each model, both included
 * (2*num_af entries), from element 0 on without gaps, in whole chunks. */
OC_BladeAirfoil* oc_blade_airfoil_create(OC_AirfoilModel** models, const size_t* extents, size_t num_af);
void oc_blade_airfoil_destroy(OC_BladeAirfoil* blade_af);
double oc_blade_airfoil_get_Cl(const OC_BladeAirfoil* blade_af, size_t chunk_idx, double alpha, double mach);
double oc_blade_airfoil_get_Cd(const OC_BladeAirfoil* blade_af, size_t chunk_idx, double alpha, double mach);
double oc_blade_airfoil_lift_curve_slope(const OC_BladeAirfoil* blade_af, size_t chunk_idx);
double oc_blade_airfoil_zero_lift_aoa(const OC_BladeAirfoil* blade_af, size_t chunk_idx);
void oc_blade_airfoil_fill_lift_curve_slope(const OC_BladeAirfoil* blade_af, size_t chunk_idx, double* result_out, size_t len);
void oc_blade_airfoil_fill_zero_lift_aoa(const OC_BladeAirfoil* blade_af, size_t chunk_idx, double* result_out, size_t len);
void oc_blade_airfoil_fill_coefficients(const OC_BladeAirfoil* blade_af, size_t chunk_idx,
                                        const double* alphas, const double* machs,
                                        double* Cl_out, double* Cd_out, size_t len);
/* Transonic tip relief: an effective-Mach decrement for drag, ramping from 0,
 * `chords` local chords inboard of the tip, to `dmach` at the tip. It delays
 * the drag rise of the drag-divergence correction and of a C81 deck, whose
 * drag is looked up at the relieved Mach; lift is unaffected. dmach = 0 (the
 * default) disables it. */
void oc_blade_airfoil_set_tip_relief(OC_BladeAirfoil* blade_af, double dmach, double chords);
void oc_blade_airfoil_get_tip_relief(const OC_BladeAirfoil* blade_af, double* dmach_out, double* chords_out);
/* Yawed flow, how the flow along the span acts on the sections (lift and the
 * table drag come from the flow normal to the span in both models):
 * OC_YAWED_FLOW_OFF (the default) or OC_YAWED_FLOW_FRICTION, skin friction
 * with the zero-lift drag as its coefficient along the whole in-plane
 * velocity. Other values are ignored. */
enum { OC_YAWED_FLOW_OFF = 0, OC_YAWED_FLOW_FRICTION = 1 };
void oc_blade_airfoil_set_yawed_flow(OC_BladeAirfoil* blade_af, int model);
int oc_blade_airfoil_get_yawed_flow(const OC_BladeAirfoil* blade_af);


#ifdef __cplusplus
}
#endif

#endif /* OPENCOPTER_H */