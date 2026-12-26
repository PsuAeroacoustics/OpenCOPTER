// A near-wake circulation solve that fails must reach the caller of
// oc_simulation_step, with a description, instead of passing silently.
#include <gtest/gtest.h>

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

extern "C" {
#include "opencopter.h"
}

namespace {

OC_Vec3 v3(double x, double y, double z) { OC_Vec3 v; v.x = x; v.y = y; v.z = z; return v; }

// A small four-bladed rotor in forward flight. Its airfoil is a thin airfoil
// with zero-lift angle alpha_0, optionally Prandtl-Glauert corrected so the
// table lift differs from the solve's 2 pi and the near-wake solve iterates.
struct SmallRotor {
    size_t num_blades = 4;
    double R = 2.0, r_c = 0.22, omega = 109.12, dt = 0;
    size_t elements = 24;
    double* r = nullptr;
    OC_Aircraft* aircraft = nullptr;
    OC_RotorGeometry* rotor = nullptr;
    OC_BladeAirfoil* airfoil = nullptr;
    std::vector<OC_BladeGeometry*> blades;
    std::vector<OC_Frame*> frames;
    OC_Frame* rotor_frame = nullptr;
    OC_Frame* fixed_frame = nullptr;
    OC_AircraftInputState* input = nullptr;
    OC_RotorInputState* rotor_input = nullptr;
    OC_Inflow* inflow = nullptr;
    OC_AircraftState* state = nullptr;
    OC_WakeHistory* wake = nullptr;
    OC_Atmosphere atmo{1.125, 18.03e-6, 0.0, 343.0};

    SmallRotor(double alpha_0, bool compressible, size_t max_iterations, bool profile_drag = false, bool blade_inputs = false) {
        dt = (M_PI/180.0)/std::fabs(omega);
        r = oc_generate_radius_points(&elements, r_c);
        const double chord = 1.0/16.5;
        std::vector<double> c(elements, chord), zero(elements, 0.0), twist(elements), cla(elements, 2.0*M_PI);
        for (size_t i = 0; i < elements; i++) twist[i] = (r[i] - 0.75)*(-6.5*M_PI/180.0);

        aircraft = oc_aircraft_create(1, 0);
        OC_AirfoilModel* af = oc_thin_airfoil_create(alpha_0);
        if (compressible || profile_drag) {
            OC_CompressibilityOptions o;
            oc_compressibility_options_default(&o);
            o.prandtl_glauert = compressible;
            if (profile_drag) {
                o.m_dd0 = 0.1;
                o.m_dd_floor = 0.1;
                o.k_dd = 1.0;
            }
            o.reference_mach = 0.0;
            o.stall_pos_deg = 30.0;
            o.stall_neg_deg = -30.0;
            af = oc_compressible_airfoil_create(af, &o);
            EXPECT_NE(af, nullptr) << oc_airfoil_last_error();
        }
        OC_AirfoilModel* models[] = { af };
        size_t extents[2] = {0, elements - 1};
        airfoil = oc_blade_airfoil_create(models, extents, 1);
        rotor = oc_rotor_geometry_create(num_blades, v3(0, 0, 0), R, 0.0);

        OC_Frame* root = oc_aircraft_get_root_frame(aircraft);
        fixed_frame = oc_frame_create(v3(1, 0, 0), 0.0, v3(0, 0, 0), root, "rotor_0_fixed", OC_CONNECTION_FRAME);
        OC_Frame* rc[] = { fixed_frame };
        oc_frame_set_children(root, rc, 1);
        rotor_frame = oc_frame_create(v3(1, 0, 0), 0.0, v3(0, 0, 0), fixed_frame, "rotor_0", OC_ROTOR_FRAME);
        OC_Frame* fc[] = { rotor_frame };
        oc_frame_set_children(fixed_frame, fc, 1);

        OC_NearWakeSettings nw = oc_near_wake_settings_default();
        nw.max_iterations = max_iterations;
        std::vector<OC_Frame*> az_frames;
        for (size_t b = 0; b < num_blades; b++) {
            OC_BladeGeometry* blade = oc_blade_geometry_create(elements, 0.0, R*chord, airfoil, r_c);
            oc_blade_geometry_set_radius(blade, r, elements);
            oc_blade_geometry_set_twist(blade, twist.data(), elements);
            oc_blade_geometry_set_alpha_0(blade, zero.data(), elements);
            oc_blade_geometry_set_C_l_alpha(blade, cla.data(), elements);
            oc_blade_geometry_set_chord(blade, c.data(), elements);
            oc_blade_geometry_set_sweep(blade, zero.data(), elements);
            oc_blade_geometry_set_xi(blade, zero.data(), elements);
            oc_blade_geometry_set_xi_p(blade, zero.data(), elements);
            oc_blade_geometry_set_blade_length(blade, R*(1.0 - r_c));
            oc_blade_geometry_compute_vectors(blade);
            EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &nw), 0);

            OC_Frame* az = oc_frame_create(v3(0, 0, 1), b*2.0*M_PI/num_blades, v3(0, 0, 0), nullptr, "blade_azimuth", OC_CONNECTION_FRAME);
            OC_Frame* cut = oc_frame_create(v3(1, 0, 0), 0.0, v3(R*r_c, 0, 0), az, "blade_cutout", OC_CONNECTION_FRAME);
            OC_Frame* bf = oc_frame_create(v3(1, 0, 0), 0.0, v3(0, 0, 0), cut, "blade", OC_BLADE_FRAME);
            OC_Frame* cc[] = { bf };
            oc_frame_set_children(cut, cc, 1);
            OC_Frame* ac[] = { cut };
            oc_frame_set_children(az, ac, 1);
            oc_blade_geometry_set_frame(blade, bf);
            blades.push_back(blade);
            az_frames.push_back(az);
            frames.insert(frames.end(), {bf, cut, az});
        }
        oc_rotor_geometry_set_blades(rotor, blades.data(), num_blades);
        oc_rotor_geometry_set_solidity(rotor, num_blades*(R*chord)/(M_PI*R));
        oc_frame_set_children(rotor_frame, az_frames.data(), num_blades);
        oc_rotor_geometry_set_frame(rotor, rotor_frame);
        OC_RotorGeometry* rotors[] = { rotor };
        oc_aircraft_set_rotors(aircraft, rotors, 1);
        oc_frame_set_frame_type(root, OC_AIRCRAFT_FRAME);
        oc_frame_rotate(root, v3(0, 1, 0), -6.5*M_PI/180.0);
        OC_Mat4 identity = oc_mat4_identity();
        oc_frame_update(root, &identity);

        size_t nb = num_blades;
        // Per-blade inputs (blade deflection API) need storage per chunk.
        size_t num_chunks = elements/8;
        input = blade_inputs ? oc_aircraft_input_state_create_with_chunks(1, &nb, 0, &num_chunks)
                             : oc_aircraft_input_state_create(1, &nb, 0);
        rotor_input = oc_aircraft_input_get_rotor_input(input, 0);
        oc_rotor_input_set_angular_velocity(rotor_input, omega);
        oc_rotor_input_set_angular_accel(rotor_input, 0.0);
        oc_rotor_input_set_azimuth(rotor_input, 0.0);
        std::vector<double> r0(num_blades, R*chord), zeros(num_blades, 0.0);
        oc_rotor_input_set_r_0(rotor_input, r0.data(), num_blades);
        oc_rotor_input_set_blade_flapping(rotor_input, zeros.data(), num_blades);
        oc_rotor_input_set_blade_flapping_rate(rotor_input, zeros.data(), num_blades);
        for (size_t b = 0; b < num_blades; b++) oc_aircraft_input_set_blade_pitch(input, 0, b, 3.2*M_PI/180.0);

        inflow = oc_huang_peters_create(4, 2, rotor, rotor_input, dt);
        double direction[1] = {1.0};
        size_t nb_arr[1] = {num_blades};
        state = oc_aircraft_state_create(1, nb_arr, elements, 0, nullptr, 0, 0, aircraft, &inflow, nullptr, direction);
        OC_Vec4 fs; fs.x = 32.9; fs.y = 0; fs.z = 0; fs.w = 0;
        oc_aircraft_state_set_freestream(state, &fs);
        size_t shed_history[1] = {45}, shed_release[1] = {1};
        wake = oc_wake_history_create(1, nb, 64, 2, elements, shed_history, shed_release, 6.5e-5, 0);
    }

    int step(size_t iteration) {
        oc_basic_aircraft_rotor_dynamics(input, dt);
        oc_frame_set_rotation(rotor_frame, v3(0, 0, 1), oc_rotor_input_get_azimuth(rotor_input));
        return oc_simulation_step(state, aircraft, input, wake, &atmo, iteration, dt, 0, 0);
    }

    ~SmallRotor() {
        for (OC_Frame* f : frames) oc_frame_destroy(f);
        oc_frame_destroy(rotor_frame);
        oc_frame_destroy(fixed_frame);
        oc_inflow_destroy(inflow);
        for (OC_BladeGeometry* b : blades) oc_blade_geometry_destroy(b);
        oc_rotor_geometry_destroy(rotor);
        oc_blade_airfoil_destroy(airfoil);
        oc_aircraft_state_destroy(state);
        oc_aircraft_input_state_destroy(input);
        oc_wake_history_destroy(wake);
        oc_aircraft_destroy(aircraft);
        free(r);
    }
};

}  // namespace

TEST(StepFailure, ConvergedStepsSucceed) {
    // The Prandtl-Glauert slope differs from 2 pi: a few iterations.
    SmallRotor rotor(0.0, true, 50);
    for (size_t i = 0; i < 5; i++) {
        ASSERT_EQ(rotor.step(i), 0) << oc_simulation_last_error();
        EXPECT_STREQ(oc_simulation_last_error(), "");
    }
}

TEST(StepFailure, IterationLimitReachesCaller) {
    // One iteration cannot reconcile the 2 pi solve with the corrected table.
    SmallRotor rotor(0.0, true, 1);
    EXPECT_EQ(rotor.step(0), 1);
    const std::string msg = oc_simulation_last_error();
    EXPECT_NE(msg.find("iteration_limit"), std::string::npos) << msg;
    EXPECT_NE(msg.find("rotor 0"), std::string::npos) << msg;
    EXPECT_NE(msg.find("blade 0"), std::string::npos) << msg;
    EXPECT_NE(msg.find("step 0"), std::string::npos) << msg;
    EXPECT_NE(msg.find("worst station"), std::string::npos) << msg;
}

TEST(StepFailure, NonfiniteTableReachesCaller) {
    // A NaN zero-lift angle stands in for a table that returns NaN.
    SmallRotor rotor(std::nan(""), false, 50);
    EXPECT_EQ(rotor.step(0), 1);
    const std::string msg = oc_simulation_last_error();
    EXPECT_NE(msg.find("nonfinite"), std::string::npos) << msg;
}

TEST(StepFailure, NullArgument) {
    EXPECT_EQ(oc_simulation_step(nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0.0, 0, 0), -1);
    EXPECT_NE(std::string(oc_simulation_last_error()).find("null"), std::string::npos);
}

TEST(BladeLoads, LateralFlowChangesTangentialLoading) {
    auto thrust = [](double lateral_velocity) {
        SmallRotor rotor(0.0, false, 50);
        OC_Vec4 flow{};
        flow.y = lateral_velocity;
        oc_aircraft_state_set_freestream(rotor.state, &flow);
        EXPECT_EQ(oc_simulation_step(rotor.state, rotor.aircraft, rotor.input, rotor.wake,
                                     &rotor.atmo, 0, rotor.dt, 0, 0), 0) << oc_simulation_last_error();
        auto* state = oc_aircraft_state_get_rotor_state(rotor.state, 0);
        return oc_blade_state_get_C_T(oc_rotor_state_get_blade_state(state, 0));
    };
    EXPECT_LT(thrust(20.0), thrust(-20.0));
}

TEST(BladeLoads, SpanwiseForceProjectsOntoShaft) {
    SmallRotor rotor(0.0, false, 50, true);
    const double cone = 0.2;
    oc_frame_set_rotation(rotor.frames[0], v3(0, 1, 0), cone);
    oc_blade_airfoil_set_yawed_flow(rotor.airfoil, OC_YAWED_FLOW_FRICTION);
    ASSERT_EQ(oc_simulation_step(rotor.state, rotor.aircraft, rotor.input, rotor.wake,
                                 &rotor.atmo, 0, rotor.dt, 0, 0), 0) << oc_simulation_last_error();
    auto* state = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    auto* coned = oc_rotor_state_get_blade_state(state, 0);
    const double radial = oc_blade_state_get_C_R(coned);
    ASSERT_GT(std::abs(radial), 1e-10);
    double expected = oc_blade_state_get_C_T(coned)*std::cos(cone) - radial*std::sin(cone);
    for (size_t b = 1; b < rotor.num_blades; ++b) {
        expected += oc_blade_state_get_C_T(oc_rotor_state_get_blade_state(state, b));
    }
    double thrust;
    oc_rotor_state_get_C_T(state, &thrust);
    EXPECT_NEAR(thrust, expected, 1e-12);
}

namespace {

std::vector<double> blade_vector(SmallRotor& rotor, size_t blade,
                                 void (*fill)(const OC_BladeState*, double*, size_t)) {
    auto* state = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    std::vector<double> v(rotor.elements);
    fill(oc_rotor_state_get_blade_state(state, blade), v.data(), v.size());
    return v;
}

void expect_same_loads(SmallRotor& a, SmallRotor& b) {
    for (size_t blade = 0; blade < a.num_blades; blade++) {
        auto ta = blade_vector(a, blade, oc_blade_state_fill_dC_T);
        auto tb = blade_vector(b, blade, oc_blade_state_fill_dC_T);
        for (size_t i = 0; i < ta.size(); i++) EXPECT_NEAR(ta[i], tb[i], 1e-12) << "blade " << blade << " station " << i;
    }
}

}  // namespace

TEST(BladeDeflections, FlapVelocityMatchesFlappingRate) {
    // An elastic flap velocity of beta_dot r/Omega at every station is the
    // rigid flapping rate beta_dot: both enter the section's normal flow once.
    const double beta_dot = 2.0;
    SmallRotor rigid(0.0, false, 50, false, true);
    std::vector<double> rates(rigid.num_blades, 0.0);
    rates[0] = beta_dot;
    oc_rotor_input_set_blade_flapping_rate(rigid.rotor_input, rates.data(), rates.size());

    SmallRotor elastic(0.0, false, 50, false, true);
    size_t len = 0;
    double* flap = oc_rotor_input_get_blade_flap_velocity_ref(elastic.rotor_input, 0, &len);
    ASSERT_NE(flap, nullptr);
    ASSERT_EQ(len, elastic.elements);
    for (size_t i = 0; i < len; i++) flap[i] = beta_dot/std::fabs(elastic.omega)*elastic.r[i];

    ASSERT_EQ(rigid.step(0), 0) << oc_simulation_last_error();
    ASSERT_EQ(elastic.step(0), 0) << oc_simulation_last_error();
    expect_same_loads(rigid, elastic);

    // Upward motion lowers the angle of attack and the load.
    SmallRotor still(0.0, false, 50, false, true);
    ASSERT_EQ(still.step(0), 0) << oc_simulation_last_error();
    auto moving = blade_vector(elastic, 0, oc_blade_state_fill_dC_T);
    auto fixed = blade_vector(still, 0, oc_blade_state_fill_dC_T);
    EXPECT_LT(moving[elastic.elements/2], fixed[elastic.elements/2]);
}

TEST(BladeDeflections, TwistDeflectionMatchesPitch) {
    // A uniform elastic twist adds to the section pitch like the blade pitch.
    const double delta = 0.5*M_PI/180.0;
    SmallRotor pitched(0.0, false, 50, false, true);
    oc_rotor_input_set_blade_input_pitch(pitched.rotor_input, 0, 3.2*M_PI/180.0 + delta);

    SmallRotor twisted(0.0, false, 50, false, true);
    size_t len = 0;
    double* twist = oc_rotor_input_get_blade_twist_deflection_ref(twisted.rotor_input, 0, &len);
    ASSERT_NE(twist, nullptr);
    for (size_t i = 0; i < len; i++) twist[i] = delta;

    ASSERT_EQ(pitched.step(0), 0) << oc_simulation_last_error();
    ASSERT_EQ(twisted.step(0), 0) << oc_simulation_last_error();
    expect_same_loads(pitched, twisted);
}

TEST(BladeDeflections, LagVelocityAddsToTangentialFlow) {
    const double lag = 0.01;
    SmallRotor still(0.0, false, 50, false, true);
    SmallRotor leading(0.0, false, 50, false, true);
    size_t len = 0;
    double* v = oc_rotor_input_get_blade_lag_velocity_ref(leading.rotor_input, 0, &len);
    ASSERT_NE(v, nullptr);
    for (size_t i = 0; i < len; i++) v[i] = lag;
    ASSERT_EQ(still.step(0), 0) << oc_simulation_last_error();
    ASSERT_EQ(leading.step(0), 0) << oc_simulation_last_error();
    auto a = blade_vector(still, 0, oc_blade_state_fill_u_t);
    auto b = blade_vector(leading, 0, oc_blade_state_fill_u_t);
    for (size_t i = 0; i < a.size(); i++) EXPECT_NEAR(b[i] - a[i], lag, 1e-12) << "station " << i;
}

TEST(BladeLoads, NormalAndChordwiseForces) {
    // dC_N is normal to the chord and dC_c along it, positive toward the
    // trailing edge: lift tilted forward by aoa_eff pulls toward the
    // leading edge, drag pushes aft.
    SmallRotor rotor(0.0, false, 50, true);
    ASSERT_EQ(rotor.step(0), 0) << oc_simulation_last_error();
    auto L = blade_vector(rotor, 0, oc_blade_state_fill_dC_L);
    auto D = blade_vector(rotor, 0, oc_blade_state_fill_dC_D);
    auto a = blade_vector(rotor, 0, oc_blade_state_fill_aoa_eff);
    auto N = blade_vector(rotor, 0, oc_blade_state_fill_dC_N);
    auto c = blade_vector(rotor, 0, oc_blade_state_fill_dC_c);
    size_t checked = 0;
    for (size_t i = 0; i < L.size(); i++) {
        EXPECT_NEAR(N[i], L[i]*std::cos(a[i]) + D[i]*std::sin(a[i]), 1e-14);
        EXPECT_NEAR(c[i], D[i]*std::cos(a[i]) - L[i]*std::sin(a[i]), 1e-14);
        EXPECT_NEAR(N[i]*N[i] + c[i]*c[i], L[i]*L[i] + D[i]*D[i], 1e-14);
        if (L[i] > 0 && a[i] > 0 && D[i] > 0) {
            EXPECT_LT(c[i], D[i]);
            checked++;
        }
    }
    EXPECT_GT(checked, 0u);
}
