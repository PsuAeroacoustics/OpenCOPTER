// Near-wake settings (OC_NearWakeSettings): defaults, validation, the
// reversed tip vortex and the outboard sheet.
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

extern "C" {
#include "opencopter.h"
}

#include "small_rotor.hpp"

using oc_test::SmallRotor;

TEST(NearWakeSettings, DefaultsAndValidation) {
    OC_NearWakeSettings nw = oc_near_wake_settings_default();
    EXPECT_EQ(nw.shed_core_radius, 0.0);
    EXPECT_EQ(nw.reversed_tip_vortex, 0);
    EXPECT_EQ(nw.sheet_filaments, 0u);
    EXPECT_EQ(nw.chord_samples, 0u);
    EXPECT_EQ(nw.far_wake_distance, 0.0);

    SmallRotor rotor(0.0, false, 50);
    OC_BladeGeometry* blade = rotor.blades[0];
    nw = oc_blade_geometry_get_near_wake(blade);
    nw.shed_core_radius = 0.4;
    nw.reversed_tip_vortex = 1;
    nw.sheet_filaments = 3;
    nw.chord_samples = 2;
    nw.far_wake_distance = INFINITY;
    ASSERT_EQ(oc_blade_geometry_set_near_wake(blade, &nw), 0);
    OC_NearWakeSettings back = oc_blade_geometry_get_near_wake(blade);
    EXPECT_EQ(back.shed_core_radius, 0.4);
    EXPECT_EQ(back.reversed_tip_vortex, 1);
    EXPECT_EQ(back.sheet_filaments, 3u);
    EXPECT_EQ(back.chord_samples, 2u);
    EXPECT_EQ(back.far_wake_distance, INFINITY);

    OC_NearWakeSettings bad = back;
    bad.shed_core_radius = -0.1;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.sheet_filaments = 17;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.chord_samples = 9;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.far_wake_distance = -1.0;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.model = 0;  // the removed legacy model
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    EXPECT_EQ(oc_blade_geometry_get_near_wake(blade).shed_core_radius, 0.4);
}

// A tip loaded like the rest of the blade trails no reversed vortex: the
// setting then adds a filament without circulation, and changes nothing.
TEST(ReversedTipVortex, IsInertWithoutAReversedTip) {
    SmallRotor off(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, 0, 1);
    SmallRotor on(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, 1, 1);
    for (size_t i = 0; i < 40; i++) {
        ASSERT_EQ(off.step(i), 0) << oc_simulation_last_error();
        ASSERT_EQ(on.step(i), 0) << oc_simulation_last_error();
    }
    std::vector<double> z_off(64), z_on(64);
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(oc_wake_get_rotor_wake(oc_wake_history_get_wake(off.wake, 0), 0), 0), z_off.data(), z_off.size());
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(oc_wake_get_rotor_wake(oc_wake_history_get_wake(on.wake, 0), 0), 0), z_on.data(), z_on.size());
    for (size_t i = 0; i < 36; i++) EXPECT_EQ(z_off[i], z_on[i]) << i;
}

// The outboard sheet is carried by filaments of equal circulation, of which
// the tip vortex is one, and by default it is lumped far from the blades at
// little cost to the loads.
TEST(OutboardSheet, SharesTheCirculationAndLumpsFarAway) {
    SmallRotor whole(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, 0, 1);
    SmallRotor sheet(0.0, false, 50);
    SmallRotor exact(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, 0, 0, INFINITY);
    for (size_t i = 0; i < 40; i++) {
        ASSERT_EQ(whole.step(i), 0) << oc_simulation_last_error();
        ASSERT_EQ(sheet.step(i), 0) << oc_simulation_last_error();
        ASSERT_EQ(exact.step(i), 0) << oc_simulation_last_error();
    }
    auto tip_gamma = [](SmallRotor& rotor) {
        std::vector<double> gamma(64);
        oc_vortex_filament_fill_gamma(oc_rotor_wake_get_tip_vortex(oc_wake_get_rotor_wake(oc_wake_history_get_wake(rotor.wake, 0), 0), 0), gamma.data(), gamma.size());
        return gamma[8];
    };
    EXPECT_NEAR(tip_gamma(sheet)/tip_gamma(whole), 0.25, 0.03);
    double c_t_sheet = 0, c_t_exact = 0;
    oc_rotor_state_get_C_T(oc_aircraft_state_get_rotor_state(sheet.state, 0), &c_t_sheet);
    oc_rotor_state_get_C_T(oc_aircraft_state_get_rotor_state(exact.state, 0), &c_t_exact);
    ASSERT_GT(std::fabs(c_t_exact), 1.0e-4);
    EXPECT_NEAR(c_t_sheet/c_t_exact, 1.0, 2.0e-3);
}
