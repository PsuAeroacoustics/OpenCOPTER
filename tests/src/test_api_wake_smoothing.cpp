// Trailed-wake smoothing settings (OC_NearWakeSettings.release_smoothing and
// coherence_angle): defaults off, validated, and acting on the wake.
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

extern "C" {
#include "opencopter.h"
}

#include "small_rotor.hpp"

using oc_test::SmallRotor;

TEST(WakeSmoothing, DefaultsOffAndValidated) {
    OC_NearWakeSettings nw = oc_near_wake_settings_default();
    EXPECT_EQ(nw.release_smoothing, 0.0);
    EXPECT_EQ(nw.coherence_angle, 0.0);

    SmallRotor rotor(0.0, false, 50);
    OC_BladeGeometry* blade = rotor.blades[0];
    nw = oc_blade_geometry_get_near_wake(blade);
    nw.release_smoothing = 0.1;
    nw.coherence_angle = 0.25;
    ASSERT_EQ(oc_blade_geometry_set_near_wake(blade, &nw), 0);
    OC_NearWakeSettings back = oc_blade_geometry_get_near_wake(blade);
    EXPECT_EQ(back.release_smoothing, 0.1);
    EXPECT_EQ(back.coherence_angle, 0.25);

    OC_NearWakeSettings bad = back;
    bad.release_smoothing = -0.1;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.coherence_angle = NAN;
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    bad = back;
    bad.model = 0;  // the removed legacy model
    EXPECT_EQ(oc_blade_geometry_set_near_wake(blade, &bad), -1);
    EXPECT_EQ(oc_blade_geometry_get_near_wake(blade).coherence_angle, 0.25);
}

namespace {
// Tip vortex of blade 0 after steps, with the given smoothing on every blade.
std::vector<double> tip_vortex_z(double release_smoothing, double coherence_angle, size_t steps) {
    // The rotor keeps copies of its blades, so the settings go in before
    // it is assembled.
    SmallRotor rotor(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, release_smoothing, coherence_angle);
    for (size_t i = 0; i < steps; i++) {
        EXPECT_EQ(rotor.step(i), 0) << oc_simulation_last_error();
    }
    OC_RotorWake* rw = oc_wake_get_rotor_wake(oc_wake_history_get_wake(rotor.wake, 0), 0);
    std::vector<double> z(64);
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(rw, 0), z.data(), z.size());
    return z;
}
}  // namespace

TEST(WakeSmoothing, SmoothedWakeStaysFiniteAndMoves) {
    const auto plain = tip_vortex_z(0.0, 0.0, 40);
    const auto smooth = tip_vortex_z(6.0*M_PI/180.0, 10.0*M_PI/180.0, 40);
    double change = 0.0;
    for (size_t i = 0; i < 40; i++) {
        ASSERT_TRUE(std::isfinite(smooth[i])) << i;
        change = std::fmax(change, std::fabs(smooth[i] - plain[i]));
    }
    // The newest point leaves the blade where it is; older ones move differently.
    EXPECT_NEAR(smooth[0], plain[0], 1.0e-3);
    EXPECT_GT(change, 0.0);
}

namespace {
// Tip vortex of blade 0 after the rotor turns for some steps and then stops.
std::vector<double> stopped_tip_vortex_z(double release_smoothing, double coherence_angle, int* last_step) {
    SmallRotor rotor(0.0, false, 50, false, false, nullptr, -6.5*M_PI/180.0, release_smoothing, coherence_angle);
    for (size_t i = 0; i < 30; i++) EXPECT_EQ(rotor.step(i), 0) << oc_simulation_last_error();
    oc_rotor_input_set_angular_velocity(rotor.rotor_input, 0.0);
    *last_step = 0;
    for (size_t i = 30; i < 34; i++) *last_step |= rotor.step(i);
    OC_RotorWake* rw = oc_wake_get_rotor_wake(oc_wake_history_get_wake(rotor.wake, 0), 0);
    std::vector<double> z(64);
    oc_vortex_filament_fill_z(oc_rotor_wake_get_tip_vortex(rw, 0), z.data(), z.size());
    return z;
}
}  // namespace

TEST(WakeSmoothing, StoppedRotorIsNotSmoothed) {
    // With no rotation there is no angle to smooth over: the steps after the
    // rotor stops treat the wake as unsmoothed ones would, and stay finite.
    int plain_step = 0, smooth_step = 0;
    const auto plain = stopped_tip_vortex_z(0.0, 0.0, &plain_step);
    const auto smooth = stopped_tip_vortex_z(6.0*M_PI/180.0, 10.0*M_PI/180.0, &smooth_step);
    EXPECT_EQ(smooth_step, plain_step);
    if (plain_step == 0) {
        for (size_t i = 0; i < 30; i++) ASSERT_TRUE(std::isfinite(smooth[i])) << i;
    }
}
