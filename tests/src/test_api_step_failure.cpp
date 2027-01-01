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

#include "small_rotor.hpp"

using oc_test::SmallRotor;
using oc_test::v3;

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
    // One step at azimuth 0 with the flow along y (in the rotor plane). Blade
    // 0 then points along +x and moves toward +y, blade 2 points along -x and
    // moves toward -y, and blades 1 and 3 point along the flow.
    struct Loads {
        double thrust;
        std::vector<double> u_t[4];  // section tangential velocity, over the tip speed
        double in_plane[4];          // blade force in the plane of rotation, C_Db
    };
    double tip_speed = 0.0;
    auto step_with = [&tip_speed](double lateral_velocity) {
        SmallRotor rotor(0.0, false, 50);
        tip_speed = std::fabs(rotor.omega)*rotor.R;
        OC_Vec4 flow{};
        flow.y = lateral_velocity;
        oc_aircraft_state_set_freestream(rotor.state, &flow);
        EXPECT_EQ(oc_simulation_step(rotor.state, rotor.aircraft, rotor.input, rotor.wake,
                                     &rotor.atmo, 0, rotor.dt, 0, 0), 0) << oc_simulation_last_error();
        auto* state = oc_aircraft_state_get_rotor_state(rotor.state, 0);
        Loads loads;
        loads.thrust = oc_blade_state_get_C_T(oc_rotor_state_get_blade_state(state, 0));
        for (size_t b = 0; b < 4; ++b) {
            auto* blade = oc_rotor_state_get_blade_state(state, b);
            loads.u_t[b].assign(rotor.elements, 0.0);
            oc_blade_state_fill_u_t(blade, loads.u_t[b].data(), loads.u_t[b].size());
            loads.in_plane[b] = oc_blade_state_get_C_Db(blade);
        }
        return loads;
    };
    const double flow_speed = 20.0;
    const Loads toward = step_with(flow_speed);   // blade 0 moves with the flow
    const Loads against = step_with(-flow_speed); // blade 0 moves into the flow

    EXPECT_LT(toward.thrust, against.thrust);

    // The blade that moves into the flow sees it as a headwind: its tangential
    // velocity rises by the flow speed, the other loses it, so the two cases
    // differ by 2 V over the tip speed at every station. A blade that points
    // along the flow takes it spanwise, which leaves u_t alone.
    const double jump = 2.0*flow_speed/tip_speed;
    ASSERT_EQ(against.u_t[0].size(), toward.u_t[0].size());
    for (size_t i = 0; i < toward.u_t[0].size(); ++i) {
        EXPECT_GT(against.u_t[0][i], toward.u_t[0][i]) << "station " << i;
        EXPECT_NEAR(against.u_t[0][i] - toward.u_t[0][i], jump, 1e-9) << "blade 0 station " << i;
        EXPECT_NEAR(against.u_t[2][i] - toward.u_t[2][i], -jump, 1e-9) << "blade 2 station " << i;
        EXPECT_NEAR(against.u_t[1][i], toward.u_t[1][i], 1e-9) << "blade 1 station " << i;
        EXPECT_NEAR(against.u_t[3][i], toward.u_t[3][i], 1e-9) << "blade 3 station " << i;
    }

    // The faster section sees more dynamic pressure, so the headwind blade
    // pushes harder in the plane of rotation: blade 0 when the flow opposes
    // it, blade 2 when the flow is reversed.
    EXPECT_GT(against.in_plane[0], toward.in_plane[0]);
    EXPECT_LT(against.in_plane[2], toward.in_plane[2]);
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

TEST(BladeLoads, ShortBufferIsNotOverrun) {
    SmallRotor rotor(0.0, false, 50, false, true);
    ASSERT_EQ(rotor.step(0), 0) << oc_simulation_last_error();
    auto* blade = oc_rotor_state_get_blade_state(oc_aircraft_state_get_rotor_state(rotor.state, 0), 0);
    ASSERT_GT(rotor.elements, size_t(8));
    std::vector<double> v(rotor.elements, -1.0);
    oc_blade_state_fill_dC_T(blade, v.data(), 3);
    for (size_t i = 0; i < v.size(); i++) {
        if (i < 3) EXPECT_NE(v[i], -1.0);
        else EXPECT_EQ(v[i], -1.0) << "element " << i;
    }
}

TEST(BladeLoads, DragPartsAddUp) {
    SmallRotor rotor(0.0, false, 50, false, true);
    ASSERT_EQ(rotor.step(0), 0) << oc_simulation_last_error();
    auto total = blade_vector(rotor, 0, oc_blade_state_fill_dC_Db);
    auto induced = blade_vector(rotor, 0, oc_blade_state_fill_dC_Db_induced);
    auto profile = blade_vector(rotor, 0, oc_blade_state_fill_dC_Db_profile);
    auto torque = blade_vector(rotor, 0, oc_blade_state_fill_dC_Q);
    for (size_t i = 0; i < total.size(); i++) {
        EXPECT_NE(total[i], 0.0);
        EXPECT_NEAR(induced[i] + profile[i], total[i], 1e-14);
        // A straight blade in the hub plane
        EXPECT_NEAR(torque[i], total[i]*rotor.r[i], 1e-14);
    }
}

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

TEST(BladeDeflections, PitchRateMovesTheThreeQuarterChord) {
    // A nose-up rate moves the three-quarter chord down at theta_dot c/2, so
    // it gives the circulation of a section plunging at that speed. A uniform
    // twist rate is the same as the blade's pitch rate.
    const double theta_dot = 2.0;
    SmallRotor still(0.0, false, 50, false, true);
    SmallRotor pitching(0.0, false, 50, false, true);
    SmallRotor twisting(0.0, false, 50, false, true);
    SmallRotor plunging(0.0, false, 50, false, true);
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch_rate(pitching.rotor_input, 0), 0.0);
    oc_rotor_input_set_blade_input_pitch_rate(pitching.rotor_input, 0, theta_dot);
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch_rate(pitching.rotor_input, 0), theta_dot);
    size_t len = 0;
    double* rate = oc_rotor_input_get_blade_twist_rate_ref(twisting.rotor_input, 0, &len);
    ASSERT_NE(rate, nullptr);
    ASSERT_EQ(len, twisting.elements);
    for (size_t i = 0; i < len; i++) rate[i] = theta_dot;
    double* flap = oc_rotor_input_get_blade_flap_velocity_ref(plunging.rotor_input, 0, &len);
    ASSERT_NE(flap, nullptr);
    for (size_t i = 0; i < len; i++) flap[i] = -0.5*plunging.chord*theta_dot/std::fabs(plunging.omega);
    for (auto* r : {&still, &pitching, &twisting, &plunging}) ASSERT_EQ(r->step(0), 0) << oc_simulation_last_error();
    expect_same_loads(pitching, twisting);
    auto base = blade_vector(still, 0, oc_blade_state_fill_gamma);
    auto a = blade_vector(pitching, 0, oc_blade_state_fill_gamma);
    auto b = blade_vector(plunging, 0, oc_blade_state_fill_gamma);
    for (size_t i = 0; i < a.size(); i++) {
        EXPECT_GT(std::fabs(a[i]), std::fabs(base[i])) << "station " << i;
        EXPECT_NEAR(a[i] - base[i], b[i] - base[i], 0.02*std::fabs(b[i] - base[i])) << "station " << i;
    }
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
    // trailing edge: lift tilted forward pulls toward the leading edge, drag
    // pushes aft. The tilt is the angle of the wind at the quarter chord: the
    // near wake's downwash there is less than at the three-quarter chord,
    // where aoa_eff is found, and more than none, as in aoa.
    SmallRotor rotor(0.0, false, 50, true);
    ASSERT_EQ(rotor.step(0), 0) << oc_simulation_last_error();
    auto L = blade_vector(rotor, 0, oc_blade_state_fill_dC_L);
    auto D = blade_vector(rotor, 0, oc_blade_state_fill_dC_D);
    auto aoa = blade_vector(rotor, 0, oc_blade_state_fill_aoa);
    auto aoa_eff = blade_vector(rotor, 0, oc_blade_state_fill_aoa_eff);
    auto N = blade_vector(rotor, 0, oc_blade_state_fill_dC_N);
    auto c = blade_vector(rotor, 0, oc_blade_state_fill_dC_c);
    size_t checked = 0;
    for (size_t i = 0; i < L.size(); i++) {
        EXPECT_NEAR(N[i]*N[i] + c[i]*c[i], L[i]*L[i] + D[i]*D[i], 1e-14);
        if (L[i] > 0 && aoa_eff[i] > 0 && D[i] > 0) {
            const double tilt = std::atan2(N[i]*D[i] - c[i]*L[i], N[i]*L[i] + c[i]*D[i]);
            EXPECT_GT(tilt, aoa_eff[i]);
            EXPECT_LT(tilt, aoa[i]);
            EXPECT_LT(c[i], D[i]);
            checked++;
        }
    }
    EXPECT_GT(checked, 0u);
}
