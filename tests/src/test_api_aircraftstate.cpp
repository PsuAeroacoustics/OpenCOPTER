/* ------------------------------------------------------------------ */
/*  test_api_aircraftstate.cpp                                         */
/*                                                                    */
/*  Tests for AircraftState API:                                       */
/*    - Null-safe destroy                                             */
/*    - Rotor CT/CQ null-safe queries                                 */
/*    - Freestream set/get (full chain if constructible)               */
/*    - Rotor count & state retrieval                                  */
/*    - Blade count & state retrieval                                  */
/* ------------------------------------------------------------------ */

#include <gtest/gtest.h>
#include "opencopter.h"
#include "small_rotor.hpp"
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

static OC_Vec3 make_vec3(double x, double y, double z) {
    OC_Vec3 v; v.x = x; v.y = y; v.z = z;
    return v;
}

/* ================================================================== */
TEST(AircraftState, NullSafeDestroy) {
    oc_aircraft_state_destroy(nullptr); /* should not crash */
}

/* ================================================================== */
TEST(AircraftState, RotorCTNullSafe) {
    double out_val;
    // Passing nullptr state: function may do nothing or return 0
    oc_aircraft_state_get_rotor_C_T(nullptr, 0, &out_val);
}

/* ================================================================== */
TEST(AircraftState, RotorCQNullSafe) {
    double out_val;
    oc_aircraft_state_get_rotor_C_Q(nullptr, 0, &out_val);
}

// --------------------------------------------------------------------
//  Helper: build full frame hierarchy needed for NullInflow to work
// --------------------------------------------------------------------

// --------------------------------------------------------------------
//  Helper: create a rotor with proper blade geometry (elements, chord)
//  so that WeissingerL has blade.chunks to work with.
// --------------------------------------------------------------------
static OC_RotorGeometry* create_rotor_with_blades(size_t num_blades, double radius, double solidity) {
    OC_RotorGeometry* rotor = oc_rotor_geometry_create(num_blades, make_vec3(0, 0, 0), radius, solidity);
    if (rotor == nullptr) return nullptr;

    // Create a thin airfoil for the blades
    OC_AirfoilModel* af = oc_thin_airfoil_create(0.0);
    if (af == nullptr) {
        oc_rotor_geometry_destroy(rotor);
        return nullptr;
    }

    // Create blade geometries with proper elements
    size_t num_elements = 8; // one chunk of 8
    double avg_chord = 0.1;
    double r_c = 0.01;

    OC_BladeGeometry* blades[num_blades];
    for (size_t i = 0; i < num_blades; ++i) {
        blades[i] = oc_blade_geometry_create(num_elements, 0.0, avg_chord, (OC_BladeAirfoil*)af, r_c);
        if (blades[i] == nullptr) {
            // cleanup partial
            for (size_t j = 0; j < i; ++j) oc_blade_geometry_destroy(blades[j]);
            oc_airfoil_model_destroy(af);
            oc_rotor_geometry_destroy(rotor);
            return nullptr;
        }
        // Set constant chord and xi on each blade
        double chord_data[num_elements];
        for (int k = 0; k < (int)num_elements; ++k) chord_data[k] = avg_chord;
        oc_blade_geometry_set_chord(blades[i], chord_data, num_elements);

        double xi_data[num_elements];
        for (int k = 0; k < (int)num_elements; ++k) xi_data[k] = 0.0;
        oc_blade_geometry_set_xi(blades[i], xi_data, num_elements);

        double sweep_data[num_elements];
        for (int k = 0; k < (int)num_elements; ++k) sweep_data[k] = 0.0;
        oc_blade_geometry_set_sweep(blades[i], sweep_data, num_elements);

        double xi_p_data[num_elements];
        for (int k = 0; k < (int)num_elements; ++k) xi_p_data[k] = 0.0;
        oc_blade_geometry_set_xi_p(blades[i], xi_p_data, num_elements);

        // Set blade length (needed for aspect ratio in WeissingerL)
        oc_blade_geometry_set_blade_length(blades[i], 1.0);

        // Set twist distribution (avoids singular influence matrix)
        double twist_data[num_elements];
        for (int k = 0; k < (int)num_elements; ++k)
            twist_data[k] = 0.1 - 0.05 * ((double)k / (num_elements - 1));
        oc_blade_geometry_set_twist(blades[i], twist_data, num_elements);
    }

    oc_rotor_geometry_set_blades(rotor, (OC_BladeGeometry**)blades, num_blades);
    oc_airfoil_model_destroy(af);
    return rotor;
}

// --------------------------------------------------------------------
//  Helper: build full frame hierarchy needed for NullInflow to work
// --------------------------------------------------------------------
static void setup_rotor_frame(OC_Aircraft* ac, OC_RotorGeometry* rotor, int idx) {
    OC_Frame* root = oc_aircraft_get_root_frame(ac);
    ASSERT_NE(root, nullptr);

    // Create rotor_fixed_frame (connection frame under root)
    char name[64];
    snprintf(name, sizeof(name), "rotor_%d_fixed", idx);
    OC_Frame* fixed = oc_frame_create(
        make_vec3(1.0, 0.0, 0.0), 0.0,
        make_vec3(0.0, 0.0, 0.0),
        root, name, OC_CONNECTION_FRAME);
    ASSERT_NE(fixed, nullptr);
    oc_frame_set_children(root, &fixed, 1);

    // Create rotor_frame under fixed frame
    snprintf(name, sizeof(name), "rotor_%d", idx);
    OC_Frame* rotor_f = oc_frame_create(
        make_vec3(1.0, 0.0, 0.0), 0.0,
        make_vec3(0.0, 0.0, 0.0),
        fixed, name, OC_ROTOR_FRAME);
    ASSERT_NE(rotor_f, nullptr);
    oc_frame_set_children(fixed, &rotor_f, 1);

    oc_rotor_geometry_set_frame(rotor, rotor_f);
}

/* ================================================================== */
/*  TEST: Full chain - rotor count, state retrieval, blade access      */
/* ================================================================== */
TEST(AircraftState, RotorStateCTSetGet) {
    OC_Aircraft* ac = oc_aircraft_create(1, 0);
    ASSERT_NE(ac, nullptr);

    OC_RotorGeometry* rotor = create_rotor_with_blades(2, 1.0, 0.3);
    ASSERT_NE(rotor, nullptr);

    OC_RotorGeometry* rotors[1] = {rotor};
    oc_aircraft_set_rotors(ac, rotors, 1);

    // Set up frame hierarchy so NullInflow works
    setup_rotor_frame(ac, rotor, 0);

    size_t num_blades_arr[1] = {2};
    OC_AircraftInputState* ac_input = oc_aircraft_input_state_create(1, num_blades_arr, 0);
    ASSERT_NE(ac_input, nullptr);

    OC_RotorInputState* rotor_in = oc_aircraft_input_get_rotor_input(ac_input, 0);
    ASSERT_NE(rotor_in, nullptr);
    oc_rotor_input_set_angular_velocity(rotor_in, 100.0);

    OC_Inflow* inflow = oc_null_inflow_create(rotor, rotor_in);
    ASSERT_NE(inflow, nullptr);

    size_t nba[1] = {2};
    double dir_val = 1.0;
    OC_Inflow* rinfl[] = {inflow};
    OC_AircraftState* state = oc_aircraft_state_create(
        1, nba, 8, 0, nullptr, 1, 1,
        ac, rinfl, nullptr, &dir_val);

    ASSERT_NE(state, nullptr);

    // Verify rotor count
    size_t rotor_count = oc_aircraft_state_get_rotor_count(state);
    EXPECT_EQ(rotor_count, 1u);

    // Get rotor state and set/get C_T and C_Q
    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(state, 0);
    ASSERT_NE(rs, nullptr);

    oc_rotor_state_set_C_T(rs, 1.234);
    double ct;
    oc_rotor_state_get_C_T(rs, &ct);
    EXPECT_DOUBLE_EQ(ct, 1.234);

    oc_rotor_state_set_C_Q(rs, 0.567);
    double cq;
    oc_rotor_state_get_C_Q(rs, &cq);
    EXPECT_DOUBLE_EQ(cq, 0.567);

    // Verify blade count from rotor state
    size_t blade_count = oc_rotor_state_get_blade_count(rs);
    EXPECT_EQ(blade_count, 2u);

    // Get each blade state and verify accessor calls don't crash
    for (size_t i = 0; i < blade_count; ++i) {
        OC_BladeState* bs = oc_rotor_state_get_blade_state(rs, i);
        ASSERT_NE(bs, nullptr);
        oc_blade_state_get_azimuth(bs);  // just verify no crash
    }

    // Cleanup
    oc_aircraft_state_destroy(state);
    oc_inflow_destroy(inflow);
    oc_aircraft_input_state_destroy(ac_input);
    oc_rotor_geometry_destroy(rotor);
    oc_aircraft_destroy(ac);
}

/* ================================================================== */
/*  TEST: Hub-moment (C_Mx / C_My) getters — value + null-safe         */
/* ================================================================== */
TEST(AircraftState, HubMomentGettersValueAndNullSafe) {
    OC_Aircraft* ac = oc_aircraft_create(1, 0);
    ASSERT_NE(ac, nullptr);

    OC_RotorGeometry* rotor = create_rotor_with_blades(2, 1.0, 0.3);
    ASSERT_NE(rotor, nullptr);

    OC_RotorGeometry* rotors[1] = {rotor};
    oc_aircraft_set_rotors(ac, rotors, 1);

    setup_rotor_frame(ac, rotor, 0);

    size_t num_blades_arr[1] = {2};
    OC_AircraftInputState* ac_input = oc_aircraft_input_state_create(1, num_blades_arr, 0);
    ASSERT_NE(ac_input, nullptr);

    OC_RotorInputState* rotor_in = oc_aircraft_input_get_rotor_input(ac_input, 0);
    ASSERT_NE(rotor_in, nullptr);
    oc_rotor_input_set_angular_velocity(rotor_in, 100.0);

    OC_Inflow* inflow = oc_null_inflow_create(rotor, rotor_in);
    ASSERT_NE(inflow, nullptr);

    size_t nba[1] = {2};
    double dir_val = 1.0;
    OC_Inflow* rinfl[] = {inflow};
    OC_AircraftState* state = oc_aircraft_state_create(
        1, nba, 8, 0, nullptr, 1, 1,
        ac, rinfl, nullptr, &dir_val);

    ASSERT_NE(state, nullptr);

    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(state, 0);
    ASSERT_NE(rs, nullptr);

    double cmx = 1.0e9, cmy = 1.0e9;   // prove the write path
    oc_rotor_state_get_C_Mx(rs, &cmx);
    oc_rotor_state_get_C_My(rs, &cmy);
    EXPECT_NE(cmx, 1.0e9);
    EXPECT_NE(cmy, 1.0e9);
    EXPECT_TRUE(std::isfinite(cmx));
    EXPECT_TRUE(std::isfinite(cmy));

    EXPECT_DOUBLE_EQ(cmx, 0.0);        // pre-step POD default
    EXPECT_DOUBLE_EQ(cmy, 0.0);

    double dummy = 1.0e9;              // null-safety: the output is left alone
    oc_rotor_state_get_C_Mx(nullptr, &dummy);
    EXPECT_EQ(dummy, 1.0e9);
    oc_rotor_state_get_C_Mx(nullptr, nullptr);
    oc_rotor_state_get_C_My(nullptr, &dummy);
    EXPECT_EQ(dummy, 1.0e9);
    oc_rotor_state_get_C_My(nullptr, nullptr);
    oc_rotor_state_get_C_Mx(rs, nullptr);
    oc_rotor_state_get_C_My(rs, nullptr);

    // Cleanup
    oc_aircraft_state_destroy(state);
    oc_inflow_destroy(inflow);
    oc_aircraft_input_state_destroy(ac_input);
    oc_rotor_geometry_destroy(rotor);
    oc_aircraft_destroy(ac);
}

/* ================================================================== */
/*  TEST: Hub moments of a stepped rotor in edgewise flow               */
/* ================================================================== */
namespace {

struct HubLoads {
    double C_T, C_Q, C_Mx, C_My;
};

// Four steps of the shared small rotor (four identical blades) in a flow in
// the rotor plane. The shaft is not tilted, so a flow along x or y lies in
// the plane. The first step carries a start-up transient (the blades of a
// rotor in hover differ by about 1 percent after it), hence four.
HubLoads step_in_plane_flow(double vx, double vy) {
    oc_test::SmallRotor rotor(0.0, false, 50, false, false, nullptr, 0.0);
    OC_Vec4 flow{};
    flow.x = vx;
    flow.y = vy;
    oc_aircraft_state_set_freestream(rotor.state, &flow);
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(rotor.step(i), 0) << oc_simulation_last_error();
    }
    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    HubLoads h{};
    oc_rotor_state_get_C_T(rs, &h.C_T);
    oc_rotor_state_get_C_Q(rs, &h.C_Q);
    oc_rotor_state_get_C_Mx(rs, &h.C_Mx);
    oc_rotor_state_get_C_My(rs, &h.C_My);
    return h;
}

// The two values differ by more than 1 percent of the larger.
void expect_distinct(double a, double b, const char* what) {
    EXPECT_GT(std::fabs(a - b), 0.01*std::max(std::fabs(a), std::fabs(b))) << what;
}

}  // namespace

TEST(AircraftState, HubMomentsFollowInPlaneFlow) {
    const double V = 20.0;
    const HubLoads along_y = step_in_plane_flow(0.0, V);
    const HubLoads against_y = step_in_plane_flow(0.0, -V);
    const HubLoads along_x = step_in_plane_flow(V, 0.0);
    const HubLoads against_x = step_in_plane_flow(-V, 0.0);

    for (const HubLoads* h : {&along_y, &against_y, &along_x, &against_x}) {
        EXPECT_TRUE(std::isfinite(h->C_T) && std::isfinite(h->C_Q));
        EXPECT_TRUE(std::isfinite(h->C_Mx) && std::isfinite(h->C_My));
        EXPECT_GT(h->C_T, 0.0);
    }

    // A flow along y makes the blades on the x axis the advancing and the
    // retreating one, and their lift difference is a moment about y. A flow
    // along x makes it a moment about x. The other component is only a small
    // residue (a few tenths of a percent in this setup), and the dominant one
    // is a sizeable fraction of the thrust coefficient. A getter wired to the
    // other component, or to the thrust or torque, fails here.
    for (const HubLoads* h : {&along_y, &against_y}) {
        EXPECT_GT(std::fabs(h->C_My), 0.02*h->C_T);
        EXPECT_LT(std::fabs(h->C_Mx), 0.1*std::fabs(h->C_My));
    }
    for (const HubLoads* h : {&along_x, &against_x}) {
        EXPECT_GT(std::fabs(h->C_Mx), 0.02*h->C_T);
        EXPECT_LT(std::fabs(h->C_My), 0.1*std::fabs(h->C_Mx));
    }
    for (const HubLoads* h : {&along_y, &against_y}) {
        expect_distinct(h->C_My, h->C_Mx, "C_My vs C_Mx");
        expect_distinct(h->C_My, h->C_T, "C_My vs C_T");
        expect_distinct(h->C_My, h->C_Q, "C_My vs C_Q");
        expect_distinct(h->C_Mx, h->C_T, "C_Mx vs C_T");
        expect_distinct(h->C_Mx, h->C_Q, "C_Mx vs C_Q");
    }
    for (const HubLoads* h : {&along_x, &against_x}) {
        expect_distinct(h->C_Mx, h->C_My, "C_Mx vs C_My");
        expect_distinct(h->C_Mx, h->C_T, "C_Mx vs C_T");
        expect_distinct(h->C_Mx, h->C_Q, "C_Mx vs C_Q");
        expect_distinct(h->C_My, h->C_T, "C_My vs C_T");
        expect_distinct(h->C_My, h->C_Q, "C_My vs C_Q");
    }

    // Symmetry. Turning everything through 180 degrees about the shaft
    // reverses the flow and sends each of the four blades onto another, so the
    // reversed flow on this rotor is the same case turned half a revolution:
    // thrust and torque (along the shaft) are unchanged and the in-plane
    // moment vector turns with the rotor, both components changing sign.
    // Turning through 90 degrees takes the y flow to the x flow and (Mx, My)
    // to (My, -Mx). Both hold only to the accuracy of the solution, which the
    // start-up transient limits to a fraction of a percent here: 3 percent
    // of the dominant moment is a wide margin against it and small against the
    // moment itself. The sign of the moment under one flow is a convention of
    // the library and is not asserted, only how it changes.
    const double scale = std::fabs(along_y.C_My);
    EXPECT_LT(along_y.C_My*against_y.C_My, 0.0);
    EXPECT_NEAR(against_y.C_My, -along_y.C_My, 0.03*scale);
    EXPECT_NEAR(against_y.C_Mx, -along_y.C_Mx, 0.03*scale);
    EXPECT_LT(along_x.C_Mx*against_x.C_Mx, 0.0);
    EXPECT_NEAR(against_x.C_Mx, -along_x.C_Mx, 0.03*scale);
    EXPECT_NEAR(against_x.C_My, -along_x.C_My, 0.03*scale);
    for (const auto& pair : {std::make_pair(along_y, against_y), std::make_pair(along_x, against_x)}) {
        EXPECT_NEAR(pair.second.C_T, pair.first.C_T, 0.01*pair.first.C_T);
        EXPECT_NEAR(pair.second.C_Q, pair.first.C_Q, 0.01*std::fabs(pair.first.C_Q));
    }
    EXPECT_NEAR(along_x.C_Mx, along_y.C_My, 0.03*scale);
    EXPECT_NEAR(along_x.C_My, -along_y.C_Mx, 0.03*scale);
    EXPECT_NEAR(along_x.C_T, along_y.C_T, 0.01*along_y.C_T);
}

/* ================================================================== */
/*  TEST: BladeState dC_M fill function                                 */
/* ================================================================== */
TEST(AircraftState, BladeStateDCM) {
    OC_Aircraft* ac = oc_aircraft_create(1, 0);
    ASSERT_NE(ac, nullptr);

    OC_RotorGeometry* rotor = create_rotor_with_blades(2, 1.0, 0.3);
    ASSERT_NE(rotor, nullptr);

    OC_RotorGeometry* rotors[1] = {rotor};
    oc_aircraft_set_rotors(ac, rotors, 1);

    setup_rotor_frame(ac, rotor, 0);

    size_t num_blades_arr[1] = {2};
    OC_AircraftInputState* ac_input = oc_aircraft_input_state_create(1, num_blades_arr, 0);
    ASSERT_NE(ac_input, nullptr);

    OC_RotorInputState* rotor_in = oc_aircraft_input_get_rotor_input(ac_input, 0);
    ASSERT_NE(rotor_in, nullptr);
    oc_rotor_input_set_angular_velocity(rotor_in, 100.0);

    OC_Inflow* inflow = oc_null_inflow_create(rotor, rotor_in);
    ASSERT_NE(inflow, nullptr);

    size_t nba[1] = {2};
    double dir_val = 1.0;
    OC_Inflow* rinfl[] = {inflow};
    OC_AircraftState* state = oc_aircraft_state_create(
        1, nba, 8, 0, nullptr, 1, 1,
        ac, rinfl, nullptr, &dir_val);
    ASSERT_NE(state, nullptr);

    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(state, 0);
    ASSERT_NE(rs, nullptr);

    OC_BladeState* bs = oc_rotor_state_get_blade_state(rs, 0);
    ASSERT_NE(bs, nullptr);

    // Before the first step there are no loads (the values are unset, and so
    // not worth asserting), but the fill must still write the whole buffer:
    // that is the path from the blade's own storage to the caller.
    double dC_M[8];
    std::fill(dC_M, dC_M + 8, 7.0);
    oc_blade_state_fill_dC_M(bs, dC_M, 8);
    for (double v : dC_M) EXPECT_NE(v, 7.0);

    // Null-safe: neither a null blade state nor a null buffer may crash, and
    // a null blade state leaves the caller's buffer alone.
    std::fill(dC_M, dC_M + 8, 7.0);
    oc_blade_state_fill_dC_M(nullptr, dC_M, 8);
    for (double v : dC_M) EXPECT_EQ(v, 7.0);
    oc_blade_state_fill_dC_M(bs, nullptr, 8);

    // Cleanup
    oc_aircraft_state_destroy(state);
    oc_inflow_destroy(inflow);
    oc_aircraft_input_state_destroy(ac_input);
    oc_rotor_geometry_destroy(rotor);
    oc_aircraft_destroy(ac);
}

/* ================================================================== */
/*  TEST: BladeState dC_M after a step                                  */
/* ================================================================== */
TEST(AircraftState, BladeStateDCMZeroWhenAirfoilHasNoMoment) {
    // The thin airfoil model carries no moment data, so its section moment
    // coefficient is exactly zero at every angle: a section with a negative
    // zero-lift angle (the cambered case) lifts at zero incidence and still
    // has dC_M == 0. The lift is checked too, so the zeros are not simply a
    // step that computed nothing.
    oc_test::SmallRotor rotor(-2.0*M_PI/180.0, false, 50);
    ASSERT_EQ(rotor.step(0), 0) << oc_simulation_last_error();
    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    for (size_t b = 0; b < rotor.num_blades; ++b) {
        OC_BladeState* bs = oc_rotor_state_get_blade_state(rs, b);
        std::vector<double> dC_M(rotor.elements, 7.0), dC_L(rotor.elements, 7.0);
        oc_blade_state_fill_dC_M(bs, dC_M.data(), dC_M.size());
        oc_blade_state_fill_dC_L(bs, dC_L.data(), dC_L.size());
        double lift = 0.0;
        for (size_t i = 0; i < dC_M.size(); ++i) {
            EXPECT_EQ(dC_M[i], 0.0) << "blade " << b << " station " << i;
            ASSERT_TRUE(std::isfinite(dC_L[i])) << "blade " << b << " station " << i;
            lift += std::fabs(dC_L[i]);
        }
        EXPECT_GT(lift, 0.0) << "blade " << b;
    }
}

TEST(AircraftState, BladeTorquesSumToTheRotors) {
    // Each blade's C_Q is its share of the rotor's torque.
    oc_test::SmallRotor rotor(-2.0*M_PI/180.0, false, 50, true);
    for (size_t i = 0; i < 3; ++i) ASSERT_EQ(rotor.step(i), 0) << oc_simulation_last_error();

    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    double rotor_C_Q = 0.0;
    oc_rotor_state_get_C_Q(rs, &rotor_C_Q);
    ASSERT_TRUE(std::isfinite(rotor_C_Q));
    EXPECT_GT(rotor_C_Q, 0.0);

    double sum = 0.0;
    for (size_t b = 0; b < rotor.num_blades; ++b) {
        const double blade_C_Q = oc_blade_state_get_C_Q(oc_rotor_state_get_blade_state(rs, b));
        ASSERT_TRUE(std::isfinite(blade_C_Q)) << "blade " << b;
        EXPECT_GT(blade_C_Q, 0.0) << "blade " << b;
        sum += blade_C_Q;
    }
    EXPECT_NEAR(sum, rotor_C_Q, 1.0e-12*std::abs(rotor_C_Q));
}

TEST(AircraftState, BladeStateDCMFollowsAirfoilMoment) {
    if (!oc_neuralfoil_available()) GTEST_SKIP() << "built without libNeuralFoil";
    OC_NeuralFoilOptions options;
    oc_neuralfoil_options_default(&options);
    options.model_size = "xxsmall";
    options.table_alpha_step_deg = 0.5;
    options.table_n_re = 8;
    std::unique_ptr<OC_AirfoilModel, decltype(&oc_airfoil_model_destroy)> naca4412(
        oc_neuralfoil_create_naca4("4412", &options), oc_airfoil_model_destroy);
    ASSERT_NE(naca4412, nullptr) << oc_airfoil_last_error();

    oc_test::SmallRotor rotor(0.0, false, 50, false, false, naca4412.get());
    for (size_t i = 0; i < 2; ++i) ASSERT_EQ(rotor.step(i), 0) << oc_simulation_last_error();

    // A NACA 4412 is cambered, so its quarter-chord moment is nose-down at
    // every station. Only the sign is checked: dC_M is scaled like the lift,
    // (c/2 pi)(u_p^2 + u_t^2) C_m, which as a moment lacks one factor of the
    // chord, and that scale is not settled.
    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(rotor.state, 0);
    for (size_t b = 0; b < rotor.num_blades; ++b) {
        OC_BladeState* bs = oc_rotor_state_get_blade_state(rs, b);
        std::vector<double> dC_M(rotor.elements);
        oc_blade_state_fill_dC_M(bs, dC_M.data(), dC_M.size());
        for (size_t i = 0; i < dC_M.size(); ++i) {
            ASSERT_TRUE(std::isfinite(dC_M[i])) << "blade " << b << " station " << i;
            EXPECT_LT(dC_M[i], 0.0) << "blade " << b << " station " << i;
        }
    }
}

/* ================================================================== */
/*  TEST: Multi-rotor aircraft state retrieval                          */
/* ================================================================== */
TEST(AircraftState, MultiRotorStates) {
    const int NUM_ROTORS = 2;
    OC_Aircraft* ac = oc_aircraft_create(NUM_ROTORS, 0);
    ASSERT_NE(ac, nullptr);

    OC_RotorGeometry* rotors[NUM_ROTORS] = {};
    for (int i = 0; i < NUM_ROTORS; ++i) {
        rotors[i] = create_rotor_with_blades(3, 1.5, 0.4);
        ASSERT_NE(rotors[i], nullptr);
    }

    OC_RotorGeometry* rotor_ptrs[NUM_ROTORS];
    for (int i = 0; i < NUM_ROTORS; ++i) rotor_ptrs[i] = rotors[i];
    oc_aircraft_set_rotors(ac, rotor_ptrs, NUM_ROTORS);

    // Set up frame hierarchy for each rotor
    for (int i = 0; i < NUM_ROTORS; ++i) {
        setup_rotor_frame(ac, rotors[i], i);
    }

    size_t num_blades_arr[NUM_ROTORS] = {3, 3};
    OC_AircraftInputState* ac_input = oc_aircraft_input_state_create(NUM_ROTORS, num_blades_arr, 0);
    ASSERT_NE(ac_input, nullptr);

    for (int i = 0; i < NUM_ROTORS; ++i) {
        OC_RotorInputState* ri = oc_aircraft_input_get_rotor_input(ac_input, i);
        ASSERT_NE(ri, nullptr);
        oc_rotor_input_set_angular_velocity(ri, 100.0 + i);
    }

    OC_Inflow* inflows[NUM_ROTORS] = {};
    for (int i = 0; i < NUM_ROTORS; ++i) {
        OC_RotorInputState* ri = oc_aircraft_input_get_rotor_input(ac_input, i);
        inflows[i] = oc_null_inflow_create(rotors[i], ri);
        ASSERT_NE(inflows[i], nullptr);
    }

    size_t nba[NUM_ROTORS] = {3, 3};
    double dir_val = 1.0;
    OC_AircraftState* state = oc_aircraft_state_create(
        NUM_ROTORS, nba, 8, 0, nullptr, 1, 1,
        ac, inflows, nullptr, &dir_val);

    ASSERT_NE(state, nullptr);

    // Verify rotor count
    size_t rotor_count = oc_aircraft_state_get_rotor_count(state);
    EXPECT_EQ(rotor_count, static_cast<size_t>(NUM_ROTORS));

    // Set/get CT on each rotor
    for (int i = 0; i < NUM_ROTORS; ++i) {
        OC_RotorState* rs = oc_aircraft_state_get_rotor_state(state, i);
        ASSERT_NE(rs, nullptr);

        double expected_ct = 1.0 + i * 0.5;
        oc_rotor_state_set_C_T(rs, expected_ct);

        double ct;
        oc_rotor_state_get_C_T(rs, &ct);
        EXPECT_DOUBLE_EQ(ct, expected_ct);

        // Verify blade count per rotor
        size_t bc = oc_rotor_state_get_blade_count(rs);
        EXPECT_EQ(bc, 3u);
    }

    // Cleanup
    oc_aircraft_state_destroy(state);
    for (int i = 0; i < NUM_ROTORS; ++i) oc_inflow_destroy(inflows[i]);
    oc_aircraft_input_state_destroy(ac_input);
    for (int i = 0; i < NUM_ROTORS; ++i) oc_rotor_geometry_destroy(rotors[i]);
    oc_aircraft_destroy(ac);
}

/* ================================================================== */
/*  TEST: BladeState scalar getters                                     */
/* ================================================================== */
TEST(AircraftState, BladeStateScalarGetters) {
    OC_Aircraft* ac = oc_aircraft_create(1, 0);
    ASSERT_NE(ac, nullptr);

    OC_RotorGeometry* rotor = create_rotor_with_blades(2, 1.0, 0.3);
    ASSERT_NE(rotor, nullptr);

    OC_RotorGeometry* rotors[1] = {rotor};
    oc_aircraft_set_rotors(ac, rotors, 1);

    setup_rotor_frame(ac, rotor, 0);

    size_t num_blades_arr[1] = {2};
    OC_AircraftInputState* ac_input = oc_aircraft_input_state_create(1, num_blades_arr, 0);
    ASSERT_NE(ac_input, nullptr);

    OC_RotorInputState* rotor_in = oc_aircraft_input_get_rotor_input(ac_input, 0);
    ASSERT_NE(rotor_in, nullptr);
    oc_rotor_input_set_angular_velocity(rotor_in, 100.0);

    OC_Inflow* inflow = oc_null_inflow_create(rotor, rotor_in);
    ASSERT_NE(inflow, nullptr);

    size_t nba[1] = {2};
    double dir_val = 1.0;
    OC_Inflow* rinfl[] = {inflow};
    OC_AircraftState* state = oc_aircraft_state_create(
        1, nba, 8, 0, nullptr, 1, 1,
        ac, rinfl, nullptr, &dir_val);

    ASSERT_NE(state, nullptr);

    OC_RotorState* rs = oc_aircraft_state_get_rotor_state(state, 0);
    ASSERT_NE(rs, nullptr);

    // Get first blade and test scalar getters don't crash / return valid values
    OC_BladeState* bs = oc_rotor_state_get_blade_state(rs, 0);
    ASSERT_NE(bs, nullptr);

    // Verify accessor calls don't crash (values are uninitialized before first sim step)
    oc_blade_state_get_azimuth(bs);
    oc_blade_state_get_C_T(bs);
    oc_blade_state_get_C_Q(bs);
    oc_blade_state_get_C_L(bs);
    oc_blade_state_get_C_D(bs);

    // Cleanup
    oc_aircraft_state_destroy(state);
    oc_inflow_destroy(inflow);
    oc_aircraft_input_state_destroy(ac_input);
    oc_rotor_geometry_destroy(rotor);
    oc_aircraft_destroy(ac);
}

/* ================================================================== */
/*  TEST: A fuselage of source panels                                  */
/* ================================================================== */
namespace {

// A box from lo to hi, m, with n x n panels on each side.
std::vector<double> box(const double (&lo)[3], const double (&hi)[3], int n) {
    std::vector<double> corners;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1)%3, v = (axis + 2)%3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
                for (int k = 0; k < 4; ++k) {
                    // Counter-clockwise from outside, the other way around on the lower side.
                    const int c = side == 1 ? k : 3 - k;
                    const int a = i + (c == 1 || c == 2), b = j + (c == 2 || c == 3);
                    double p[3];
                    p[axis] = side == 1 ? hi[axis] : lo[axis];
                    p[u] = lo[u] + (hi[u] - lo[u])*a/n;
                    p[v] = lo[v] + (hi[v] - lo[v])*b/n;
                    corners.insert(corners.end(), p, p + 3);
                }
            }
        }
    }
    return corners;
}

// Thrust after some steps of the small rotor over a box, or without one.
double thrust_over(const std::vector<double>* corners, double V, size_t steps_per_update = 1, std::vector<double>* pressures = nullptr) {
    oc_test::SmallRotor rotor(0.0, false, 50, false, false, nullptr, 0.0);
    OC_Vec4 flow{};
    flow.x = V;
    oc_aircraft_state_set_freestream(rotor.state, &flow);
    EXPECT_EQ(oc_aircraft_state_fuselage_panels(rotor.state), 0u);
    if (corners != nullptr) {
        EXPECT_EQ(oc_aircraft_state_set_fuselage(rotor.state, rotor.fixed_frame, corners->data(), corners->size()/12), 0);
        EXPECT_EQ(oc_aircraft_state_set_fuselage_update(rotor.state, steps_per_update), 0);
        EXPECT_EQ(oc_aircraft_state_fuselage_panels(rotor.state), corners->size()/12);
    }
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(rotor.step(i), 0) << oc_simulation_last_error();
    }
    if (pressures != nullptr) {
        pressures->resize(corners->size()/12);
        std::vector<double> u(corners->size()/4);
        EXPECT_EQ(oc_aircraft_state_get_fuselage_pressures(rotor.state, pressures->data()), 0);
        EXPECT_EQ(oc_aircraft_state_get_fuselage_velocities(rotor.state, u.data()), 0);
        for (double x : u) EXPECT_TRUE(std::isfinite(x));
    }
    double C_T = 0.0;
    oc_rotor_state_get_C_T(oc_aircraft_state_get_rotor_state(rotor.state, 0), &C_T);
    return C_T;
}

}  // namespace

// A body whose nose is under the hub lifts the flow at the blades; one that
// ends there draws it down. A distant one changes nothing much.
TEST(AircraftState, FuselageChangesThrust) {
    const double none = thrust_over(nullptr, 32.9);
    ASSERT_GT(none, 0.0);
    const auto nose = box({-0.5, -2.0, -1.5}, {6.0, 2.0, -0.4}, 5);
    const auto tail = box({-6.0, -2.0, -1.5}, {0.5, 2.0, -0.4}, 5);
    const auto distant = box({-1.0, -1.0, -101.0}, {1.0, 1.0, -100.0}, 2);
    std::vector<double> p;
    const double lifted = thrust_over(&nose, 32.9, 1, &p);
    EXPECT_GT(lifted, 1.01*none);
    EXPECT_LT(thrust_over(&tail, 32.9), 0.99*none);
    EXPECT_NEAR(thrust_over(&distant, 32.9), none, 1e-3*none);
    // The front, the first 25 panels, is pushed back by close to the stagnation pressure at most.
    double highest = -1e9;
    for (int i = 0; i < 25; ++i) highest = std::max(highest, p[i]/(0.5*32.9*32.9));
    EXPECT_GT(highest, 0.7);
    EXPECT_LT(highest, 1.5);
    // The strengths of the first step are kept for a while.
    EXPECT_NEAR(thrust_over(&nose, 32.9, 100), lifted, 0.1*lifted);
}

TEST(AircraftState, FuselageRejectsInvalidValues) {
    oc_test::SmallRotor rotor(0.0, false, 50, false, false, nullptr, 0.0);
    const auto closed = box({-1.0, -1.0, -2.0}, {1.0, 1.0, -1.0}, 2);
    const size_t n = closed.size()/12;
    std::vector<double> out(3*n);
    EXPECT_NE(oc_aircraft_state_set_fuselage_update(rotor.state, 2), 0) << "no fuselage yet";
    EXPECT_NE(oc_aircraft_state_get_fuselage_pressures(rotor.state, out.data()), 0);
    EXPECT_NE(oc_aircraft_state_get_fuselage_velocities(rotor.state, out.data()), 0);
    EXPECT_NE(oc_aircraft_state_set_fuselage(nullptr, rotor.fixed_frame, closed.data(), n), 0);
    EXPECT_NE(oc_aircraft_state_set_fuselage(rotor.state, nullptr, closed.data(), n), 0);
    EXPECT_NE(oc_aircraft_state_set_fuselage(rotor.state, rotor.fixed_frame, nullptr, n), 0);
    EXPECT_NE(oc_aircraft_state_set_fuselage(rotor.state, rotor.fixed_frame, closed.data(), n - 1), 0) << "open surface";
    EXPECT_EQ(oc_aircraft_state_fuselage_panels(rotor.state), 0u);
    ASSERT_EQ(oc_aircraft_state_set_fuselage(rotor.state, rotor.fixed_frame, closed.data(), n), 0);
    EXPECT_NE(oc_aircraft_state_set_fuselage_update(rotor.state, 0), 0);
    EXPECT_EQ(oc_aircraft_state_get_fuselage_pressures(rotor.state, out.data()), 0);
}
