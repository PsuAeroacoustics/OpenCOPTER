// Near-wake settings (OC_NearWakeSettings): defaults, validation, and the
// reversed tip vortex.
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

    SmallRotor rotor(0.0, false, 50);
    OC_BladeGeometry* blade = rotor.blades[0];
    nw = oc_blade_geometry_get_near_wake(blade);
    nw.shed_core_radius = 0.4;
    nw.reversed_tip_vortex = 1;
    ASSERT_EQ(oc_blade_geometry_set_near_wake(blade, &nw), 0);
    OC_NearWakeSettings back = oc_blade_geometry_get_near_wake(blade);
    EXPECT_EQ(back.shed_core_radius, 0.4);
    EXPECT_EQ(back.reversed_tip_vortex, 1);

    OC_NearWakeSettings bad = back;
    bad.shed_core_radius = -0.1;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.model = 0;  // the removed legacy model
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    EXPECT_EQ(oc_blade_geometry_get_near_wake(blade).shed_core_radius, 0.4);
}

// A tip loaded like the rest of the blade trails no reversed vortex: the
// setting then adds a filament without circulation, and changes nothing.
TEST(ReversedTipVortex, IsInertWithoutAReversedTip) {
    SmallRotor off(0.0, false, 50);
    SmallRotor on(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, 1);
    for (size_t i = 0; i < 40; i++) {
        ASSERT_EQ(off.step(i), 0) << oc_simulation_last_error();
        ASSERT_EQ(on.step(i), 0) << oc_simulation_last_error();
    }
    std::vector<double> z_off(64), z_on(64);
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(oc_wake_get_rotor_wake(oc_wake_history_get_wake(off.wake, 0), 0), 0), z_off.data(), z_off.size());
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(oc_wake_get_rotor_wake(oc_wake_history_get_wake(on.wake, 0), 0), 0), z_on.data(), z_on.size());
    for (size_t i = 0; i < 36; i++) EXPECT_EQ(z_off[i], z_on[i]) << i;
}
