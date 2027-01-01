/**
 * C++ Wrapper for OpenCOPTER.
 *
 * This header provides an idiomatic C++ interface to the OpenCOPTER simulation
 * library. All types are native C++ — no opaque OC_* types leak into the public
 * API.  RAII memory management via private void* pointers with explicit destructors.
 * Constructors replace factory functions for a natural object-creation model.
 *
 * @section error Error Handling & Validation Conventions
 *
 * - **Factory constructors and static factories** throw
 *   `std::runtime_error` if the underlying C API returns a null pointer.
 * - **Setter/action methods** (set_*, rotate, translate, update, fill_*,
 *   compute_*, push_back, etc.) throw `std::runtime_error` if called on a
 *   null object (i.e. the wrapper was default-constructed or moved-from).
 * - **Getter methods** (get_*, *_count, *_matrix, etc.) return sensible
 *   defaults (0.0, nullptr, empty vectors) when called on a null object.
 *   They do NOT throw.
 * - **Non-owning wrappers** (BladeState, RotorState, WingPartGeometry,
 *   VortexFilament, RotorWake, WingInputState, WingState, WingLiftSurf)
 *   are copyable by value; their lifetime is managed by the owning object.
 *
 * Author: OpenCOPTER Team
 * License: MIT
 */

#ifndef OPENCOPTER_HPP_
#define OPENCOPTER_HPP_

#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <array>
#include <cmath>
#include <span>
#include <utility>

namespace opencopter {

// ========================================================================
//  Value Types (native C++ — no C typedef aliases)
// ========================================================================

struct Vec3 { double x, y, z; };
struct Vec4 { double x, y, z, w; };

/** @brief libNeuralFoil options. Defaults match the D library's.
 *  Empty strings select the default weight files. */
struct NeuralFoilOptions {
    std::string model_size = "xlarge";   ///< xxsmall .. xxxlarge
    std::string data_file;               ///< empty = <resource dir>/nn-<model_size>.npz
    std::string scale_file;              ///< empty = <resource dir>/scaled_input_distribution.npz
    double n_crit = 9.0;
    double xtr_upper = 1.0;
    double xtr_lower = 1.0;
    int cst_weights_per_side = 8;
    double reference_reynolds = 1.0e6;   ///< for queries without Re, and for the slope / zero-lift angle
    double table_alpha_min_deg = -20.0;
    double table_alpha_max_deg = 100.0;
    double table_alpha_step_deg = 0.10;
    double table_re_min = 1.0e4;
    double table_re_max = 2.0e7;
    int table_n_re = 48;
    double table_viterna_cd_max = 2.01;
};

/** @brief Bound-circulation and trailed-wake model of a blade (see OC_NearWakeSettings). */
struct NearWakeSettings {
    enum class Model : int { near_wake = 1 };  // OC_BOUND_CIRCULATION_*
    Model model = Model::near_wake;
    double angle = 40.0*3.14159265358979323846/180.0;   ///< near-wake length, rad of rotation
    size_t num_trailers = 0;          ///< tip + inboard trailers; 0 = default, 2
    double inboard_core_radius = 1.5; ///< inboard trailer core, average chords
    double tolerance = 1.0e-8;
    size_t max_iterations = 50;
    double shed_core_radius = 0.0;    ///< shed vortex core, average chords; 0 = default, 0.25
    bool reversed_tip_vortex = false; ///< trail a second, opposite tip vortex where the tip is loaded the other way from the circulation peak
    size_t sheet_filaments = 0;       ///< filaments of the outboard sheet as it rolls up; 0 = default, 4; 1 = a single tip vortex
    size_t chord_samples = 0;         ///< points across the chord for the trailed vortices' velocity, at most 8; 0 = default, 4; 1 = quarter chord alone
    double far_wake_distance = 0.0;   ///< distance past which the trailed vortices act lumped, average chords; 0 = default, 6
};

/** @brief Compressibility-correction options.
 *  The defaults apply Prandtl-Glauert from Mach 0 and no drag divergence. */
struct CompressibilityOptions {
    bool prandtl_glauert = true;
    double reference_mach = 0.0;
    double stall_taper_deg = 5.0;
    double stall_pos_deg = NAN;          ///< NaN = detect from the wrapped model
    double stall_neg_deg = NAN;
    double m_dd0 = 0.0;                  ///< 0 disables the drag-divergence model
    double k_alpha = 0.0;
    double k_dd = 0.0;
    double m_dd_floor = 0.3;

    /** Prandtl-Glauert plus drag divergence calibrated against rotor
     *  profile-power data (m_dd0 0.76, k_alpha 1.35, k_dd 30). Pair with
     *  BladeAirfoil::set_tip_relief(0.08, 1.0). */
    static CompressibilityOptions prandtl_glauert_drag_divergence();
};
struct Mat3 { double data[9]; };
struct Mat4 { double data[16]; };

struct AtmosphereData {
    double density;
    double dynamic_viscosity;
    double kinematic_viscosity;
    double speed_of_sound;
};

struct InducedVelocities {
    double v_x[8];
    double v_y[8];
    double v_z[8];
};

// ========================================================================
//  Enum Classes (matching D enums)
// ========================================================================

enum class Direction : int { Clockwise = 0, CounterClockwise = 1 };

enum class FrameType : int {
    Aircraft   = 0,
    Connection = 1,
    Rotor      = 2,
    Blade      = 3,
    Wing       = 4
};

// ========================================================================
//  Forward declarations of wrapper classes
// ========================================================================

class Frame;
class Aircraft;
class RotorGeometry;
class BladeGeometry;
class BladeAirfoil;
class AirfoilModel;
class WingGeometry;
class WingPartGeometry;
class AircraftInputState;
class RotorInputState;
class AircraftState;
class RotorState;
class BladeState;
class Wake;
class WakeHistory;
class RotorWake;
class VortexFilament;
class Inflow;
class HuangPetersInflow;
class NullInflow;
class WingInflow;
class WingInputState;
class WingState;
class WingLiftSurf;
class VtkRotor;
class VtkRotorSurface;
class VtkWing;
class VtkWake;
class VtkWingWake;

// ========================================================================
//  Internal: pointer accessor (friend struct for implementation file)
//     Defined at the bottom of this header after all classes are complete.
// ========================================================================

namespace detail {
    struct ptr_accessor;  // forward declared, defined below all classes
}

// ========================================================================
//  Frame
// ========================================================================

class Frame {
protected:
    void* ptr_ = nullptr;
    bool owned_ = false;

    friend struct detail::ptr_accessor;
    friend class Aircraft;
    friend class RotorGeometry;
    friend class BladeGeometry;
    friend class Inflow;
    friend class VortexFilament;  // not needed but safe

    explicit Frame(void*, bool owned = true);

public:
    Frame() = default;

    Frame(Vec3 axis, double angle, Vec3 translation,
          const Frame* parent, std::string_view name, FrameType frame_type);

    ~Frame();

    Frame(const Frame&) = delete;
    Frame& operator=(const Frame&) = delete;
    Frame(Frame&& other) noexcept;
    Frame& operator=(Frame&& other) noexcept;

    void set_rotation(Vec3 axis, double angle);
    void rotate(Vec3 axis, double angle);
    void translate(Vec3 translation);
    void set_local_position(Vec3 position);
    void set_local_position(double x, double y, double z);
    void update(const Mat4& parent_global_mat);

    void set_children(std::span<const Frame*> children);
    void set_children(std::span<const Frame> children);
    void set_frame_type(FrameType ft);
    void set_name(std::string_view name);

    const Mat4* local_matrix() const;
    const Mat4* global_matrix() const;
    const Mat4* inverse_global_matrix() const;

    Frame parent();

    /** Get all children frames. Returns non-owning Frame wrappers. */
    std::vector<Frame> children() const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  Aircraft
// ========================================================================

class Aircraft {
private:
    friend struct detail::ptr_accessor;
    friend class AircraftState;

    void* ptr_ = nullptr;

    explicit Aircraft(void*);

public:
    Aircraft() = default;
    Aircraft(size_t num_rotors, size_t num_wings);

    ~Aircraft();

    Aircraft(const Aircraft&) = delete;
    Aircraft& operator=(const Aircraft&) = delete;
    Aircraft(Aircraft&&) noexcept;
    Aircraft& operator=(Aircraft&&) noexcept;

    Frame root_frame();
    void set_rotors(std::span<const RotorGeometry*> rotors);
    void set_rotors(std::span<const RotorGeometry> rotors);

    /** Get the number of rotors on this Aircraft. */
    size_t num_rotors() const;

    /** Get RotorGeometry by index. Returns non-owning wrapper. */
    RotorGeometry get_rotor(size_t rotor_idx);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  AirfoilModel
// ========================================================================

class AirfoilModel {
private:
    friend struct detail::ptr_accessor;
    friend class BladeAirfoil;

    void* ptr_ = nullptr;

    explicit AirfoilModel(void*);

public:
    AirfoilModel() = default;

    static AirfoilModel thin_airfoil(double C_l_alpha_0);
    static AirfoilModel aero_das(const std::vector<double>& alpha,
                                 const std::vector<double>& CL,
                                 const std::vector<double>& CD,
                                 double tbyc, double AR);
    static AirfoilModel aero_das_from_xfoil_polar(std::string_view filename, double tbyc);
    static AirfoilModel c81_from_file(std::string_view filename);

    /** @brief True when the library was built with libNeuralFoil. */
    static bool neuralfoil_available();
    /** @brief NeuralFoil model from coordinates in Selig order (TE, upper, LE, lower, TE).
     *  @throws std::runtime_error with the library's reason on failure. */
    static AirfoilModel neuralfoil(const std::vector<double>& x, const std::vector<double>& y,
                                   const NeuralFoilOptions& options = {});
    /** @brief NeuralFoil model of a NACA 4-digit section ("0012", "NACA 2412"). */
    static AirfoilModel neuralfoil_naca4(std::string_view code, const NeuralFoilOptions& options = {});
    /** @brief NeuralFoil model from a Selig-format coordinate file. */
    static AirfoilModel neuralfoil_from_selig_file(std::string_view filename, const NeuralFoilOptions& options = {});
    /** @brief Wrap a model with compressibility corrections.
     *  @note The new model keeps `base` alive; `base` may be destroyed first. */
    static AirfoilModel compressible(const AirfoilModel& base, const CompressibilityOptions& options = {});

    ~AirfoilModel();

    AirfoilModel(const AirfoilModel&) = delete;
    AirfoilModel& operator=(const AirfoilModel&) = delete;
    AirfoilModel(AirfoilModel&&) noexcept;
    AirfoilModel& operator=(AirfoilModel&&) noexcept;

    double get_Cl(double alpha, double mach) const;
    double get_Cd(double alpha, double mach) const;
    double lift_curve_slope() const;
    double zero_lift_aoa() const;

    /** @brief Coefficients under full section conditions. A NaN Reynolds
     *  number selects the model's reference value. */
    double get_Cl_at(double alpha, double mach, double reynolds, double tip_relief_dmach = 0.0) const;
    double get_Cd_at(double alpha, double mach, double reynolds, double tip_relief_dmach = 0.0) const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  BladeAirfoil
// ========================================================================

class BladeAirfoil {
private:
    friend struct detail::ptr_accessor;
    friend class BladeGeometry;

    void* ptr_ = nullptr;

    explicit BladeAirfoil(void*);

public:
    BladeAirfoil() = default;

    /** @brief Construct a BladeAirfoil by combining multiple AirfoilModels across blade chunks.
     * @param models  Vector of airfoil models, from the root out.
     * @param extents The first and the last blade element of each model, both
     *        included: `2*models.size()` entries. The first is 0, each model
     *        starts at the element after the one before it ends at, and the
     *        elements make whole chunks.
     * @throws std::runtime_error if extents has another size or the C API returns null.
     * @note Lifetime: BladeAirfoil owns all data. Move-only.
     *       The C API copies the polar data internally, so AirfoilModel
     *       objects can be destroyed after this call. */
    static BladeAirfoil create(const std::vector<AirfoilModel>& models,
                              const std::vector<size_t>& extents);

    ~BladeAirfoil();

    BladeAirfoil(const BladeAirfoil&) = delete;
    BladeAirfoil& operator=(const BladeAirfoil&) = delete;
    BladeAirfoil(BladeAirfoil&&) noexcept;
    BladeAirfoil& operator=(BladeAirfoil&&) noexcept;

    double get_Cl(size_t chunk_idx, double alpha, double mach) const;
    double get_Cd(size_t chunk_idx, double alpha, double mach) const;
    double lift_curve_slope(size_t chunk_idx) const;
    double zero_lift_aoa(size_t chunk_idx) const;

    std::vector<double> fill_lift_curve_slope(size_t chunk_idx) const;
    std::vector<double> fill_zero_lift_aoa(size_t chunk_idx) const;

    void fill_coefficients(size_t chunk_idx,
                           const std::vector<double>& alphas,
                           const std::vector<double>& machs,
                           std::vector<double>& Cl_out,
                           std::vector<double>& Cd_out) const;

    /** @brief Transonic tip relief: an effective-Mach decrement for drag,
     *  ramping from 0, `chords` local chords inboard of the tip, to `dmach` at
     *  the tip. It delays the drag rise of the drag-divergence correction and of
     *  a C81 deck (drag looked up at the relieved Mach); lift is unaffected.
     *  dmach = 0 (the default) disables it. */
    void set_tip_relief(double dmach, double chords = 1.0);
    /** @brief Current (dmach, chords). */
    std::pair<double, double> tip_relief() const;
    /** @brief Yawed flow, how the flow along the span acts on the sections:
     *  off (the default), or friction, skin friction with the zero-lift drag
     *  as its coefficient along the whole in-plane velocity. */
    enum class YawedFlow { off = 0, friction = 1 };
    void set_yawed_flow(YawedFlow model);
    YawedFlow yawed_flow() const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  BladeGeometry
// ========================================================================

class BladeGeometry {
private:
    friend struct detail::ptr_accessor;
    friend class RotorGeometry;

    void* ptr_ = nullptr;

    explicit BladeGeometry(void*);

public:
    BladeGeometry() = default;

    BladeGeometry(size_t num_elements, double azimuth_offset,
                  double average_chord, const BladeAirfoil& airfoil,
                  double r_c);

    ~BladeGeometry();

    BladeGeometry(const BladeGeometry&) = delete;
    BladeGeometry& operator=(const BladeGeometry&) = delete;
    BladeGeometry(BladeGeometry&&) noexcept;
    BladeGeometry& operator=(BladeGeometry&&) noexcept;

    /** @note The C API copies data internally — caller's storage can be freed after the call.
     * @throws std::runtime_error if called on a null object. */
    void set_twist(const std::vector<double>& data);
    void set_chord(const std::vector<double>& data);
    void set_radius(const std::vector<double>& data);
    void set_C_l_alpha(const std::vector<double>& data);
    void set_alpha_0(const std::vector<double>& data);
    void set_sweep(const std::vector<double>& data);
    void set_xi(const std::vector<double>& data);
    void set_thickness(const std::vector<double>& data);
    void set_xi_p(const std::vector<double>& data);

    /** @overload span versions. @throws std::runtime_error if called on a null object. */
    void set_twist(const std::span<const double>& data);
    void set_chord(const std::span<const double>& data);
    void set_radius(const std::span<const double>& data);
    void set_C_l_alpha(const std::span<const double>& data);
    void set_alpha_0(const std::span<const double>& data);
    void set_sweep(const std::span<const double>& data);
    void set_xi(const std::span<const double>& data);
    void set_thickness(const std::span<const double>& data);
    void set_xi_p(const std::span<const double>& data);

    void compute_vectors();

    Frame get_frame() const;
    void set_frame(const Frame& frame);
    void set_blade_length(double length);

    void set_azimuth_offset(double offset);
    double azimuth_offset() const;

    /// Bound-circulation and trailed-wake model; throws std::invalid_argument for invalid settings.
    void set_near_wake(const NearWakeSettings& settings);
    NearWakeSettings near_wake() const;
    /** @brief Drag of the non-lifting root end, from r_start (over R) out to
     *  the first section, coefficient c_d on the normal velocity and on chord
     *  (over R; 0 for the first section's). c_d = 0 disables it. Throws
     *  std::invalid_argument for invalid settings. */
    void set_root_drag(double r_start, double c_d, double chord = 0.0);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  RotorGeometry
// ========================================================================

class RotorGeometry {
private:
    friend struct detail::ptr_accessor;
    friend class Aircraft;
    friend class HuangPetersInflow;
    friend class NullInflow;
    friend class VtkRotor;
    friend class VtkRotorSurface;

    void* ptr_ = nullptr;

    explicit RotorGeometry(void*);

public:
    RotorGeometry() = default;

    RotorGeometry(size_t num_blades, Vec3 origin,
                  double radius, double solidity);

    ~RotorGeometry();

    RotorGeometry(const RotorGeometry&) = delete;
    RotorGeometry& operator=(const RotorGeometry&) = delete;
    RotorGeometry(RotorGeometry&&) noexcept;
    RotorGeometry& operator=(RotorGeometry&&) noexcept;

    void set_solidity(double solidity);
    void set_blades(std::span<const BladeGeometry*> blades);
    void set_blades(std::span<const BladeGeometry> blades);
    void set_frame(const Frame& frame);

    /** Get the Frame associated with this RotorGeometry. Returns non-owning wrapper. */
    Frame frame() const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WingGeometry
// ========================================================================

class WingGeometry {
private:
    friend struct detail::ptr_accessor;
    friend class WingInflow;
    friend class VtkWing;
    friend class VtkWingWake;
    friend class WingLiftSurf;

    void* ptr_ = nullptr;

    explicit WingGeometry(void*);

public:
    WingGeometry() = default;

    WingGeometry(size_t num_parts, Vec3 origin, double wing_span);

    ~WingGeometry();

    WingGeometry(const WingGeometry&) = delete;
    WingGeometry& operator=(const WingGeometry&) = delete;
    WingGeometry(WingGeometry&&) noexcept;
    WingGeometry& operator=(WingGeometry&&) noexcept;

    void set_ctrl_points(size_t spanwise_nodes, size_t chordwise_nodes, double camber);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WingPartGeometry (non-owning — owned by WingGeometry)
// ========================================================================

class WingPartGeometry {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit WingPartGeometry(void*);

public:
    WingPartGeometry() = default;

    WingPartGeometry(const WingPartGeometry&) = default;
    WingPartGeometry& operator=(const WingPartGeometry&) = default;

    /** @note Non-owning wrapper — lifetime managed by WingGeometry.
     * @throws std::runtime_error if called on a null object. */
    void set_chord(const std::vector<double>& data);
    void set_twist(const std::vector<double>& data);
    void set_sweep(const std::vector<double>& data);
    void set_y_span(const std::vector<double>& data);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  Inflow (base)
// ========================================================================

class Inflow {
protected:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;
    bool owned_ = false;

    explicit Inflow(void*, bool owned = true);

public:
    Inflow() = default;
    virtual ~Inflow();

    Inflow(const Inflow&) = delete;
    Inflow& operator=(const Inflow&) = delete;
    Inflow(Inflow&&) noexcept;
    Inflow& operator=(Inflow&&) noexcept;

    double wake_skew() const;
    Frame frame();
    const Mat4* inverse_global_frame() const;

    void update(const AircraftState& ac_state, const Wake& wake, double dt);

    std::vector<double> inflow_at(const std::vector<double>& x,
                                  const std::vector<double>& y,
                                  const std::vector<double>& z) const;

    void update_wing_circulation(WingState& wing_state);
    void update_wing_dC_L(WingState& wing_state);

    InducedVelocities compute_wing_induced_vel_on_blade(
        const std::vector<double>& x,
        const std::vector<double>& y,
        const std::vector<double>& z) const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  HuangPetersInflow
// ========================================================================

class HuangPetersInflow : public Inflow {
public:
    HuangPetersInflow() = default;

    HuangPetersInflow(long _Mo, long _Me,
                      const RotorGeometry& rotor,
                      const RotorInputState& rotor_input,
                      double dt);

    ~HuangPetersInflow() override;

    HuangPetersInflow(const HuangPetersInflow&) = delete;
    HuangPetersInflow& operator=(const HuangPetersInflow&) = delete;
    HuangPetersInflow(HuangPetersInflow&&) noexcept;
    HuangPetersInflow& operator=(HuangPetersInflow&&) noexcept;
};

// ========================================================================
//  NullInflow
// ========================================================================

class NullInflow : public Inflow {
public:
    NullInflow() = default;

    NullInflow(const RotorGeometry& rotor,
               const RotorInputState& rotor_input);

    ~NullInflow() override;

    NullInflow(const NullInflow&) = delete;
    NullInflow& operator=(const NullInflow&) = delete;
    NullInflow(NullInflow&&) noexcept;
    NullInflow& operator=(NullInflow&&) noexcept;
};

// ========================================================================
//  WingInflow
// ========================================================================

class WingInflow : public Inflow {
public:
    WingInflow() = default;

    WingInflow(const WingGeometry& wing,
               const WingInputState& wing_inputs,
               const WingLiftSurf& wing_lift_surf);

    ~WingInflow() override;

    WingInflow(const WingInflow&) = delete;
    WingInflow& operator=(const WingInflow&) = delete;
    WingInflow(WingInflow&&) noexcept;
    WingInflow& operator=(WingInflow&&) noexcept;
};

// ========================================================================
//  RotorInputState (non-owning — owned by AircraftInputState)
// ========================================================================

class RotorInputState {
private:
    friend struct detail::ptr_accessor;
    friend class HuangPetersInflow;
    friend class NullInflow;
    friend class AircraftInputState;  // calls constructor from get_rotor_input

    void* ptr_ = nullptr;

    explicit RotorInputState(void*);

public:
    RotorInputState() = default;

    RotorInputState(const RotorInputState&) = default;
    RotorInputState& operator=(const RotorInputState&) = default;

    void set_angular_velocity(double omega);
    double angular_velocity() const;

    void set_angular_accel(double alpha);
    double angular_accel() const;

    void set_azimuth(double azimuth);
    double azimuth() const;

    /// Flap-hinge distance from the shaft, over the rotor radius (default 0).
    void set_flap_hinge_offset(double offset);
    double flap_hinge_offset() const;

    void set_r_0(const std::vector<double>& r_0);
    std::vector<double> get_r_0(size_t len) const;

    void set_blade_flapping(const std::vector<double>& flapping);
    std::vector<double> get_blade_flapping(size_t len) const;

    void set_blade_flapping_rate(const std::vector<double>& rate);
    std::vector<double> get_blade_flapping_rate(size_t len) const;

    // --- BladeInputState per-blade scalars ---
    // Unset values, and every value of a null object, read as infinity, as in the C API.
    void set_blade_input_pitch(size_t blade_idx, double pitch);
    double get_blade_input_pitch(size_t blade_idx) const;
    void set_blade_input_flapping(size_t blade_idx, double flapping);
    double get_blade_input_flapping(size_t blade_idx) const;
    void set_blade_input_flapping_rate(size_t blade_idx, double rate);
    double get_blade_input_flapping_rate(size_t blade_idx) const;
    /// Feathering rate, rad/s, nose up positive; 0, not infinity, when unset.
    void set_blade_input_pitch_rate(size_t blade_idx, double rate);
    double get_blade_input_pitch_rate(size_t blade_idx) const;
    void set_blade_input_r0(size_t blade_idx, double r0);
    double get_blade_input_r0(size_t blade_idx) const;

    // --- BladeInputState per-station arrays (zero-copy, writable spans) ---
    // Returns a writable std::span<double> backed directly by D-internal
    // Chunk[] storage. Valid for the lifetime of this RotorInputState.
    // Writing through the span directly modifies the D-internal state.
    // Returns an empty span if blade_idx is out of bounds.
    std::span<double> blade_flap_deflection(size_t blade_idx);
    std::span<double> blade_lag_deflection(size_t blade_idx);
    std::span<double> blade_twist_deflection(size_t blade_idx);
    std::span<double> blade_twist_rate(size_t blade_idx);  ///< rad/s
    std::span<double> blade_flap_velocity(size_t blade_idx);
    std::span<double> blade_lag_velocity(size_t blade_idx);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  AircraftInputState
// ========================================================================

class AircraftInputState {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit AircraftInputState(void*);

public:
    AircraftInputState() = default;

    AircraftInputState(size_t num_rotors,
                      const std::vector<size_t>& num_blades,
                      size_t num_wings);

    AircraftInputState(size_t num_rotors,
                      const std::vector<size_t>& num_blades,
                      size_t num_wings,
                      const std::vector<size_t>& num_chunks);

    ~AircraftInputState();

    AircraftInputState(const AircraftInputState&) = delete;
    AircraftInputState& operator=(const AircraftInputState&) = delete;
    AircraftInputState(AircraftInputState&&) noexcept;
    AircraftInputState& operator=(AircraftInputState&&) noexcept;

    RotorInputState get_rotor_input(size_t rotor_idx);
    void set_blade_pitch(size_t rotor_idx, size_t blade_idx, double pitch);
    double get_blade_pitch(size_t rotor_idx, size_t blade_idx) const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  RotorState (non-owning — owned by AircraftState)
// ========================================================================

class RotorState {
private:
    friend struct detail::ptr_accessor;
    friend class AircraftState;  // AircraftState::get_rotor_states constructs RotorState

    void* ptr_ = nullptr;

    explicit RotorState(void*);

public:
    RotorState() = default;
    ~RotorState() = default;

    RotorState(const RotorState&) = default;
    RotorState& operator=(const RotorState&) = default;

    double get_C_T() const;
    void set_C_T(double C_T);

    double get_C_Q() const;
    void set_C_Q(double C_Q);

    double get_C_Mx() const;
    double get_C_My() const;

    /** Get all blade states. Returns non-owning BladeState wrappers. */
    std::vector<BladeState> get_blade_states() const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  BladeState (non-owning — owned by RotorState via AircraftState)
// ========================================================================

class BladeState {
private:
    friend struct detail::ptr_accessor;
    friend class RotorState;  // RotorState::get_blade_states constructs BladeState

    void* ptr_ = nullptr;

    explicit BladeState(void*);

public:
    BladeState() = default;

    BladeState(const BladeState&) = default;
    BladeState& operator=(const BladeState&) = default;

    double azimuth() const;
    double C_T() const;
    double C_Q() const;
    double C_L() const;
    double C_D() const;
    /** @brief In-plane forces, against the rotation and spanwise outward; root end included. */
    double C_Db() const;
    double C_R() const;

    std::vector<double> dC_T(size_t len) const;
    std::vector<double> dC_Db(size_t len) const;
    std::vector<double> dC_Db_profile(size_t len) const;
    std::vector<double> dC_Db_induced(size_t len) const;
    std::vector<double> dynamic_dC_Db_profile(size_t len) const;
    std::vector<double> dynamic_dC_Db_induced(size_t len) const;
    std::vector<double> dC_N(size_t len) const;
    std::vector<double> dC_c(size_t len) const;
    std::vector<double> dC_D(size_t len) const;
    std::vector<double> dC_T_dot(size_t len) const;
    std::vector<double> dC_Q(size_t len) const;
    std::vector<double> dC_L(size_t len) const;
    std::vector<double> dC_l(size_t len) const;
    std::vector<double> dC_Mz(size_t len) const;
    std::vector<double> dC_My(size_t len) const;
    std::vector<double> dC_M(size_t len) const;
    std::vector<double> u_p(size_t len) const;
    std::vector<double> dynamic_u_p(size_t len) const;
    std::vector<double> u_t(size_t len) const;
    /** @brief Spanwise air velocity, outward, over the tip speed. */
    std::vector<double> u_r(size_t len) const;
    /** @brief Spanwise in-plane force, outward, normalised as dC_T (zero without yawed flow). */
    std::vector<double> dC_R(size_t len) const;
    std::vector<double> aoa(size_t len) const;
    std::vector<double> aoa_eff(size_t len) const;
    std::vector<double> gamma(size_t len) const;
    std::vector<double> r_c(size_t len) const;
    std::vector<double> x(size_t len) const;
    std::vector<double> y(size_t len) const;
    std::vector<double> z(size_t len) const;

    std::vector<float> dC_Df(size_t len) const;
    std::vector<float> dC_Nf(size_t len) const;
    std::vector<float> dC_cf(size_t len) const;
    std::vector<float> dC_Tf(size_t len) const;
    std::vector<float> dC_Qf(size_t len) const;

    void fill_dC_T(double* data, size_t len) const;
    void fill_dC_Db(double* data, size_t len) const;
    void fill_dC_N(double* data, size_t len) const;
    void fill_dC_D(double* data, size_t len) const;
    void fill_dC_L(double* data, size_t len) const;
    void fill_dC_Q(double* data, size_t len) const;
    void fill_u_p(double* data, size_t len) const;
    void fill_u_t(double* data, size_t len) const;
    void fill_u_r(double* data, size_t len) const;
    void fill_dC_R(double* data, size_t len) const;
    void fill_aoa(double* data, size_t len) const;
    void fill_gamma(double* data, size_t len) const;
    void fill_x(double* data, size_t len) const;
    void fill_y(double* data, size_t len) const;
    void fill_z(double* data, size_t len) const;
    void fill_r_c(double* data, size_t len) const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  AircraftState
// ========================================================================

class AircraftState {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit AircraftState(void*);

public:
    AircraftState() = default;

    AircraftState(size_t num_rotors,
                  const std::vector<size_t>& num_blades,
                  size_t num_elements,
                  size_t num_wings,
                  const std::vector<size_t>& num_wing_parts,
                  size_t num_span_nodes,
                  size_t num_chord_nodes,
                  const Aircraft& aircraft,
                  std::vector<Inflow*> rotor_inflows,
                  std::vector<Inflow*> wing_inflows,
                  Direction direction);

    /** @brief The same, with a direction of rotation for each rotor. */
    AircraftState(size_t num_rotors,
                  const std::vector<size_t>& num_blades,
                  size_t num_elements,
                  size_t num_wings,
                  const std::vector<size_t>& num_wing_parts,
                  size_t num_span_nodes,
                  size_t num_chord_nodes,
                  const Aircraft& aircraft,
                  std::vector<Inflow*> rotor_inflows,
                  std::vector<Inflow*> wing_inflows,
                  const std::vector<Direction>& directions);

    ~AircraftState();

    AircraftState(const AircraftState&) = delete;
    AircraftState& operator=(const AircraftState&) = delete;
    AircraftState(AircraftState&&) noexcept;
    AircraftState& operator=(AircraftState&&) noexcept;

    void set_freestream(const Vec4& freestream);
    Vec4 get_freestream() const;

    /** A fuselage of source panels; see oc_aircraft_state_set_fuselage. The
     *  frame must outlive the state. These throw std::invalid_argument for
     *  invalid values or when there is no fuselage. */
    void set_fuselage(const Frame& frame, const std::vector<double>& corners);
    void set_fuselage_update(size_t steps);
    /** Pressure less that far upstream, over density, for each panel, m^2/s^2. */
    std::vector<double> fuselage_pressures() const;
    /** Velocity of the air at each panel, x, y and z in the fuselage's frame, m/s. */
    std::vector<double> fuselage_velocities() const;

    double rotor_C_T(size_t rotor_idx);
    double rotor_C_Q(size_t rotor_idx);

    /** Get all rotor states. Returns non-owning RotorState wrappers. */
    std::vector<RotorState> get_rotor_states() const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  VortexFilament (non-owning)
// ========================================================================

class VortexFilament {
private:
    friend struct detail::ptr_accessor;
    friend class RotorWake;  // calls constructor from get_tip_vortex

    void* ptr_ = nullptr;

    explicit VortexFilament(void*);

public:
    VortexFilament() = default;

    VortexFilament(const VortexFilament&) = default;
    VortexFilament& operator=(const VortexFilament&) = default;

    std::vector<double> x(size_t len) const;
    std::vector<double> y(size_t len) const;
    std::vector<double> z(size_t len) const;
    std::vector<double> gamma(size_t len) const;
    std::vector<double> r_c(size_t len) const;
    std::vector<double> v_z(size_t len) const;

    void fill_x(double* data, size_t len) const;
    void fill_y(double* data, size_t len) const;
    void fill_z(double* data, size_t len) const;
    void fill_gamma(double* data, size_t len) const;
    void fill_r_c(double* data, size_t len) const;
    void fill_v_z(double* data, size_t len) const;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  RotorWake (non-owning)
// ========================================================================

class RotorWake {
private:
    friend struct detail::ptr_accessor;
    friend class Wake;  // calls constructor from get_rotor_wake

    void* ptr_ = nullptr;

    explicit RotorWake(void*);

public:
    RotorWake() = default;

    RotorWake(const RotorWake&) = default;
    RotorWake& operator=(const RotorWake&) = default;

    VortexFilament get_tip_vortex(size_t blade_idx);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  Wake
// ========================================================================

class Wake {
protected:
    friend struct detail::ptr_accessor;
    friend class WakeHistory;  // WakeHistory::get_wake creates Wake objects

    void* ptr_ = nullptr;
    bool owned_ = false;

    explicit Wake(void*, bool owned = true);

public:
    Wake(size_t num_rotors, size_t num_blades,
         size_t wake_history, size_t radial_elements,
         const std::vector<size_t>& shed_history,
         const std::vector<size_t>& shed_release);

    virtual ~Wake();

    Wake(const Wake&) = delete;
    Wake& operator=(const Wake&) = delete;
    Wake(Wake&&) noexcept;
    Wake& operator=(Wake&&) noexcept;

    RotorWake get_rotor_wake(size_t rotor_idx);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WakeHistory
// ========================================================================

class WakeHistory {
private:
    friend struct detail::ptr_accessor;
    friend class Wake;  // WakeHistory::get_wake creates Wake objects

    void* ptr_ = nullptr;

    explicit WakeHistory(void*);

public:
    WakeHistory(size_t num_rotors, size_t num_blades,
                size_t wake_history, size_t time_history, size_t radial_elements,
                const std::vector<size_t>& shed_history,
                const std::vector<size_t>& shed_release,
                double a1, bool hybrid);

    ~WakeHistory();

    WakeHistory(const WakeHistory&) = delete;
    WakeHistory& operator=(const WakeHistory&) = delete;
    WakeHistory(WakeHistory&&) noexcept;
    WakeHistory& operator=(WakeHistory&&) noexcept;

    void push_back();

    Wake get_wake(size_t idx);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WingInputState (non-owning — owned by AircraftInputState)
// ========================================================================

class WingInputState {
private:
    friend struct detail::ptr_accessor;
    friend class WingInflow;

    void* ptr_ = nullptr;

    explicit WingInputState(void*);

public:
    WingInputState() = default;

    WingInputState(const WingInputState&) = default;
    WingInputState& operator=(const WingInputState&) = default;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WingState (non-owning)
// ========================================================================

class WingState {
private:
    friend struct detail::ptr_accessor;
    friend class Inflow;

    void* ptr_ = nullptr;

    explicit WingState(void*);

public:
    WingState() = default;

    WingState(const WingState&) = default;
    WingState& operator=(const WingState&) = default;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  WingLiftSurf (non-owning — lifetime managed externally)
// ========================================================================

class WingLiftSurf {
private:
    friend struct detail::ptr_accessor;
    friend class WingInflow;

    void* ptr_ = nullptr;

    explicit WingLiftSurf(void*);

public:
    WingLiftSurf() = default;

    WingLiftSurf(const WingLiftSurf&) = default;
    WingLiftSurf& operator=(const WingLiftSurf&) = default;

    /** @note Non-owning wrapper — lifetime managed externally.
     * @throws std::runtime_error if called on a null object. */
    void set_vortex_geometry(const WingGeometry& wing,
                             size_t spanwise_chunks, size_t chordwise_nodes);

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  VTK Output Types
// ========================================================================

class VtkRotor {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;
    bool owned_ = true;

    explicit VtkRotor(void*);

public:
    VtkRotor() = default;

    static VtkRotor build(const RotorGeometry& rotor);

    /** @brief Non-owning copy. The copy shares the D-side object but does not destroy it. */
    VtkRotor(const VtkRotor& o) : ptr_(o.ptr_), owned_(false) {}
    VtkRotor& operator=(const VtkRotor&) = delete;

    ~VtkRotor();

    VtkRotor(VtkRotor&& o) noexcept;
    VtkRotor& operator=(VtkRotor&& o) noexcept;

    operator bool() const { return ptr_ != nullptr; }
};

class VtkRotorSurface {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;
    bool owned_ = true;

    explicit VtkRotorSurface(void*);

public:
    VtkRotorSurface() = default;

    /** @brief Set up the surface of a rotor's blades. See oc_build_vtu_rotor_surface for the contour. */
    static VtkRotorSurface build(const RotorGeometry& rotor, const std::vector<double>& contour_x,
                                 const std::vector<double>& contour_z);

    /** @brief Non-owning copy. The copy shares the D-side object but does not destroy it. */
    VtkRotorSurface(const VtkRotorSurface& o) : ptr_(o.ptr_), owned_(false) {}
    VtkRotorSurface& operator=(const VtkRotorSurface&) = delete;

    ~VtkRotorSurface();

    VtkRotorSurface(VtkRotorSurface&& o) noexcept;
    VtkRotorSurface& operator=(VtkRotorSurface&& o) noexcept;

    operator bool() const { return ptr_ != nullptr; }
};

class VtkWing {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit VtkWing(void*);

public:
    VtkWing() = default;

    static VtkWing build(const WingGeometry& wing);

    ~VtkWing();

    VtkWing(const VtkWing&) = delete;
    VtkWing& operator=(const VtkWing&) = delete;
    VtkWing(VtkWing&&) noexcept;
    VtkWing& operator=(VtkWing&&) noexcept;

    operator bool() const { return ptr_ != nullptr; }
};

class VtkWake {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit VtkWake(void*);

public:
    VtkWake() = default;

    static VtkWake build(const Wake& wake);

    ~VtkWake();

    VtkWake(const VtkWake&) = delete;
    VtkWake& operator=(const VtkWake&) = delete;
    VtkWake(VtkWake&&) noexcept;
    VtkWake& operator=(VtkWake&&) noexcept;

    operator bool() const { return ptr_ != nullptr; }
};

class VtkWingWake {
private:
    friend struct detail::ptr_accessor;

    void* ptr_ = nullptr;

    explicit VtkWingWake(void*);

public:
    VtkWingWake() = default;

    static VtkWingWake build(const WingGeometry& wing, const WingLiftSurf& lift_surf);

    ~VtkWingWake();

    VtkWingWake(const VtkWingWake&) = delete;
    VtkWingWake& operator=(const VtkWingWake&) = delete;
    VtkWingWake(VtkWingWake&&) noexcept;
    VtkWingWake& operator=(VtkWingWake&&) noexcept;

    operator bool() const { return ptr_ != nullptr; }
};

// ========================================================================
//  VTK Write Functions
// ========================================================================

void write_rotor_vtu(std::string_view filename, size_t step, size_t iteration,
                     const VtkRotor& vtk, const AircraftState& ac_state,
                     const RotorGeometry& geom);

/** @brief Write the surface of a rotor's blades, where they are now. */
void write_rotor_surface_vtu(std::string_view filename, size_t step, size_t rotor_idx,
                             const VtkRotorSurface& vtk, const AircraftState& ac_state,
                             const RotorGeometry& geom);

void write_rotors_vtu(std::string_view filename, size_t step,
                      const std::vector<VtkRotor>& vtks,
                      const AircraftState& ac_state, const Aircraft& aircraft);

void write_wing_vtu(std::string_view filename, size_t step, size_t iteration,
                    const VtkWing& vtk, const AircraftState& ac_state,
                    const WingGeometry& geom);

void write_wake_vtu(std::string_view filename, size_t step,
                    const VtkWake& vtk, const Wake& wake);

void write_wing_wake_vtu(std::string_view filename, size_t step, size_t iteration,
                         const VtkWingWake& vtk, const WingGeometry& wing,
                         const WingLiftSurf& lift_surf, const WingInputState& input);

void write_wake_field_vtu(std::string_view filename,
                          const AircraftState& ac_state, const Wake& wake,
                          double x_min, double x_max,
                          double y_min, double y_max,
                          double z_min, double z_max,
                          size_t nx, size_t ny, size_t nz);

// ========================================================================
//  Utility / Free Functions
// ========================================================================

size_t chunk_size();
Direction direction_clockwise();
Direction direction_counter_clockwise();
Mat3 mat3_identity();
Mat4 mat4_identity();
std::vector<double> generate_radius_points(size_t n_sections, double root_cutout);

/// Advance one step. Throws std::runtime_error when the step fails; see
/// oc_simulation_step for what a failed step has and has not updated.
void simulation_step(const AircraftState& ac_state, const Aircraft& aircraft,
                     const AircraftInputState& ac_input_state,
                     const WakeHistory& wake_history,
                     const AtmosphereData& atmo, size_t iteration, double dt,
                     bool track_bwi_events, bool converged);

void basic_aircraft_rotor_dynamics(AircraftInputState& input, double dt);
double basic_single_rotor_dynamics(RotorInputState& input, double dt);

inline void set_wing_ctrl_pt_geometry(WingGeometry& wing,
                                     size_t spanwise_nodes,
                                     size_t chordwise_nodes,
                                     double camber) {
    wing.set_ctrl_points(spanwise_nodes, chordwise_nodes, camber);
}

void test_func();

// ========================================================================
//  ptr_accessor definitions (after all classes are complete)
// ========================================================================

namespace detail {
    struct ptr_accessor {
        static void* get(Frame& x) { return x.ptr_; }
        static void* get(Aircraft& x) { return x.ptr_; }
        static void* get(RotorGeometry& x) { return x.ptr_; }
        static void* get(BladeGeometry& x) { return x.ptr_; }
        static void* get(BladeAirfoil& x) { return x.ptr_; }
        static void* get(AirfoilModel& x) { return x.ptr_; }
        static void* get(WingGeometry& x) { return x.ptr_; }
        static void* get(Inflow& x) { return x.ptr_; }
        static void* get(AircraftInputState& x) { return x.ptr_; }
        static void* get(RotorInputState& x) { return x.ptr_; }
        static void* get(AircraftState& x) { return x.ptr_; }
        static void* get(RotorState& x) { return x.ptr_; }
        static void* get(BladeState& x) { return x.ptr_; }
        static void* get(Wake& x) { return x.ptr_; }
        static void* get(WakeHistory& x) { return x.ptr_; }
        static void* get(RotorWake& x) { return x.ptr_; }
        static void* get(VortexFilament& x) { return x.ptr_; }
        static void* get(WingInputState& x) { return x.ptr_; }
        static void* get(WingState& x) { return x.ptr_; }
        static void* get(WingLiftSurf& x) { return x.ptr_; }
        static void* get(VtkRotor& x) { return x.ptr_; }
        static void* get(VtkRotorSurface& x) { return x.ptr_; }
        static void* get(VtkWing& x) { return x.ptr_; }
        static void* get(VtkWake& x) { return x.ptr_; }
        static void* get(VtkWingWake& x) { return x.ptr_; }

        static bool owned(const Frame& x) { return x.owned_; }
        static bool owned(const Inflow& x) { return x.owned_; }
        static bool owned(const Wake& x) { return x.owned_; }
    };

    // Allow all cppbindings.cpp code to construct objects via ptr_accessor friendship
    namespace bindings_impl { struct access; }
} // namespace detail

} // namespace opencopter

#endif /* OPENCOPTER_HPP_ */
