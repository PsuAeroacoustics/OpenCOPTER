#include "opencopter.hpp"
#include "opencopter.h"
#include <gtest/gtest.h>
#include <cmath>
#include <limits>

using namespace opencopter;

namespace {

// Helper: create a 1-rotor, 2-blade, 16-chunk input state
class BladeInputTestFixture : public ::testing::Test {
protected:
    AircraftInputState input;
    RotorInputState rotor;

    void SetUp() override {
        input = AircraftInputState(1, {2}, 0, {16});
        rotor = input.get_rotor_input(0);
    }
};

// ========================================================================
// Per-blade scalar round-trip tests
// ========================================================================

TEST_F(BladeInputTestFixture, BladeInputPitchRoundTrip) {
    double val = 0.5;
    rotor.set_blade_input_pitch(0, val);
    EXPECT_DOUBLE_EQ(rotor.get_blade_input_pitch(0), val);
}

TEST_F(BladeInputTestFixture, BladeInputPitchBlade1RoundTrip) {
    double val = -0.3;
    rotor.set_blade_input_pitch(1, val);
    EXPECT_DOUBLE_EQ(rotor.get_blade_input_pitch(1), val);
}

TEST_F(BladeInputTestFixture, BladeInputFlappingRoundTrip) {
    double val = 0.12;
    rotor.set_blade_input_flapping(0, val);
    EXPECT_DOUBLE_EQ(rotor.get_blade_input_flapping(0), val);
}

TEST_F(BladeInputTestFixture, BladeInputFlappingRateRoundTrip) {
    double val = 1.5;
    rotor.set_blade_input_flapping_rate(0, val);
    EXPECT_DOUBLE_EQ(rotor.get_blade_input_flapping_rate(0), val);
}

TEST_F(BladeInputTestFixture, BladeInputR0RoundTrip) {
    double val = 0.05;
    rotor.set_blade_input_r0(1, val);
    EXPECT_DOUBLE_EQ(rotor.get_blade_input_r0(1), val);
}

// Every per-blade scalar starts as +infinity, the "not set" sentinel that
// tells the solver to fall back to the legacy per-blade arrays. The getters
// report it as it is, and read the same infinity for a blade that does not
// exist, so the two cases are told apart only by the blade index.
constexpr double kUnset = std::numeric_limits<double>::infinity();

TEST_F(BladeInputTestFixture, BladeInputScalarsUnsetUntilSet) {
    for (size_t blade = 0; blade < 2; ++blade) {
        EXPECT_EQ(rotor.get_blade_input_pitch(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_flapping(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_flapping_rate(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_r0(blade), kUnset) << "blade " << blade;
    }

    // Each setter changes its own field of its own blade and nothing else.
    rotor.set_blade_input_pitch(1, 0.5);
    EXPECT_EQ(rotor.get_blade_input_pitch(1), 0.5);
    EXPECT_EQ(rotor.get_blade_input_flapping(1), kUnset);
    EXPECT_EQ(rotor.get_blade_input_flapping_rate(1), kUnset);
    EXPECT_EQ(rotor.get_blade_input_r0(1), kUnset);
    EXPECT_EQ(rotor.get_blade_input_pitch(0), kUnset);

    rotor.set_blade_input_flapping(0, 0.12);
    rotor.set_blade_input_flapping_rate(0, 1.5);
    rotor.set_blade_input_r0(0, 0.05);
    EXPECT_EQ(rotor.get_blade_input_flapping(0), 0.12);
    EXPECT_EQ(rotor.get_blade_input_flapping_rate(0), 1.5);
    EXPECT_EQ(rotor.get_blade_input_r0(0), 0.05);
    EXPECT_EQ(rotor.get_blade_input_pitch(0), kUnset);
    EXPECT_EQ(rotor.get_blade_input_flapping(1), kUnset);
    EXPECT_EQ(rotor.get_blade_input_pitch(1), 0.5);
}

TEST_F(BladeInputTestFixture, BladeInputScalarsOOBSafe) {
    // A blade index past the last blade reads the unset sentinel, exactly
    // infinity and not 0.0, from every scalar getter, and a set at that
    // index is dropped without touching the blades that exist.
    rotor.set_blade_input_pitch(99, 0.5);
    rotor.set_blade_input_flapping(99, 0.5);
    rotor.set_blade_input_flapping_rate(99, 0.5);
    rotor.set_blade_input_r0(99, 0.5);
    EXPECT_EQ(rotor.get_blade_input_pitch(99), kUnset);
    EXPECT_EQ(rotor.get_blade_input_flapping(99), kUnset);
    EXPECT_EQ(rotor.get_blade_input_flapping_rate(99), kUnset);
    EXPECT_EQ(rotor.get_blade_input_r0(99), kUnset);
    // The first index past the end, too.
    EXPECT_EQ(rotor.get_blade_input_pitch(2), kUnset);
    for (size_t blade = 0; blade < 2; ++blade) {
        EXPECT_EQ(rotor.get_blade_input_pitch(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_flapping(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_flapping_rate(blade), kUnset) << "blade " << blade;
        EXPECT_EQ(rotor.get_blade_input_r0(blade), kUnset) << "blade " << blade;
    }
}

// ========================================================================
// Per-station array span tests (zero-copy writable spans)
// ========================================================================

TEST_F(BladeInputTestFixture, FlapDeflectionSpanSize) {
    auto span = rotor.blade_flap_deflection(0);
    EXPECT_EQ(span.size(), 128u);  // 16 chunks * 8 doubles
    EXPECT_NE(span.data(), nullptr);
}

TEST_F(BladeInputTestFixture, FlapDeflectionSpanReadWrite) {
    auto span = rotor.blade_flap_deflection(0);
    // Write through span
    span[0] = 0.1;
    span[8] = 0.2;
    span[127] = 0.3;
    // Read back
    EXPECT_DOUBLE_EQ(span[0], 0.1);
    EXPECT_DOUBLE_EQ(span[8], 0.2);
    EXPECT_DOUBLE_EQ(span[127], 0.3);
    // Verify via fresh span (same backing memory)
    auto span2 = rotor.blade_flap_deflection(0);
    EXPECT_DOUBLE_EQ(span2[0], 0.1);
    EXPECT_DOUBLE_EQ(span2[8], 0.2);
    EXPECT_DOUBLE_EQ(span2[127], 0.3);
}

TEST_F(BladeInputTestFixture, LagDeflectionSpanReadWrite) {
    auto span = rotor.blade_lag_deflection(1);
    EXPECT_EQ(span.size(), 128u);
    span[4] = -0.05;
    span[100] = 0.7;
    auto span2 = rotor.blade_lag_deflection(1);
    EXPECT_DOUBLE_EQ(span2[4], -0.05);
    EXPECT_DOUBLE_EQ(span2[100], 0.7);
}

TEST_F(BladeInputTestFixture, TwistDeflectionSpanReadWrite) {
    auto span = rotor.blade_twist_deflection(0);
    EXPECT_EQ(span.size(), 128u);
    span[4] = M_PI / 12.0;
    auto span2 = rotor.blade_twist_deflection(0);
    EXPECT_DOUBLE_EQ(span2[4], M_PI / 12.0);
}

TEST_F(BladeInputTestFixture, FlapVelocitySpanReadWrite) {
    auto span = rotor.blade_flap_velocity(0);
    EXPECT_EQ(span.size(), 128u);
    for (size_t i = 0; i < 128; ++i) span[i] = 0.001 * static_cast<double>(i);
    auto span2 = rotor.blade_flap_velocity(0);
    EXPECT_DOUBLE_EQ(span2[0], 0.0);
    EXPECT_DOUBLE_EQ(span2[127], 0.001 * 127.0);
}

TEST_F(BladeInputTestFixture, LagVelocitySpanReadWrite) {
    auto span = rotor.blade_lag_velocity(1);
    EXPECT_EQ(span.size(), 128u);
    std::fill(span.begin(), span.end(), 0.5);
    auto span2 = rotor.blade_lag_velocity(1);
    for (size_t i = 0; i < 128; ++i) EXPECT_DOUBLE_EQ(span2[i], 0.5);
}

TEST_F(BladeInputTestFixture, SpanZeroCopySameBacking) {
    // Verify that two spans to the same blade share the same backing memory
    auto s1 = rotor.blade_flap_deflection(0);
    auto s2 = rotor.blade_flap_deflection(0);
    EXPECT_EQ(s1.data(), s2.data());
}

TEST_F(BladeInputTestFixture, SpanDifferentBladesDifferentBacking) {
    auto s0 = rotor.blade_flap_deflection(0);
    auto s1 = rotor.blade_flap_deflection(1);
    EXPECT_NE(s0.data(), s1.data());
}

// ========================================================================
// Null-safety tests
// ========================================================================

TEST_F(BladeInputTestFixture, NullRotorSpansThrow) {
    RotorInputState null_rotor;
    EXPECT_THROW(null_rotor.blade_flap_deflection(0), std::runtime_error);
    EXPECT_THROW(null_rotor.blade_lag_deflection(0), std::runtime_error);
    EXPECT_THROW(null_rotor.blade_twist_deflection(0), std::runtime_error);
    EXPECT_THROW(null_rotor.blade_flap_velocity(0), std::runtime_error);
    EXPECT_THROW(null_rotor.blade_lag_velocity(0), std::runtime_error);
}

TEST_F(BladeInputTestFixture, NullScalarSettersThrow) {
    RotorInputState null_rotor;
    EXPECT_THROW(null_rotor.set_blade_input_pitch(0, 1.0), std::runtime_error);
    // Unset, like the C API: infinity rather than a pitch of zero.
    EXPECT_EQ(null_rotor.get_blade_input_pitch(0), kUnset);
    EXPECT_EQ(null_rotor.get_blade_input_flapping(0), kUnset);
    EXPECT_EQ(null_rotor.get_blade_input_flapping_rate(0), kUnset);
    EXPECT_EQ(null_rotor.get_blade_input_r0(0), kUnset);
}

// ========================================================================
// C-level API tests (using opencopter.h directly)
// ========================================================================

TEST_F(BladeInputTestFixture, CLevelCreateWithChunks) {
    size_t num_blades[1] = {3};
    size_t num_chunks[1] = {8};
    auto* raw = oc_aircraft_input_state_create_with_chunks(1, num_blades, 0, num_chunks);
    ASSERT_NE(raw, nullptr);

    auto* rotor = oc_aircraft_input_get_rotor_input(raw, 0);
    ASSERT_NE(rotor, nullptr);

    // Test scalar set/get
    oc_rotor_input_set_blade_input_pitch(rotor, 0, 0.7);
    EXPECT_DOUBLE_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 0), 0.7);

    // Test span access via _ref
    size_t len = 0;
    double* ptr = oc_rotor_input_get_blade_flap_deflection_ref(rotor, 0, &len);
    ASSERT_NE(ptr, nullptr);
    EXPECT_EQ(len, 64u);  // 8 chunks * 8
    for (size_t i = 0; i < 64; ++i) ptr[i] = 0.01;
    // Read back
    double* ptr2 = oc_rotor_input_get_blade_flap_deflection_ref(rotor, 0, &len);
    for (size_t i = 0; i < 64; ++i) {
        EXPECT_DOUBLE_EQ(ptr2[i], 0.01) << "C-level mismatch at index " << i;
    }

    oc_aircraft_input_state_destroy(raw);
}

TEST_F(BladeInputTestFixture, CLevelFreshInputReadsUnsetSentinel) {
    // With and without per-station storage, a new input reads infinity from
    // every scalar getter of every blade until one is set, and then the set
    // value, for that field and blade only.
    size_t num_blades[1] = {2};
    size_t num_chunks[1] = {4};
    OC_AircraftInputState* inputs[2] = {
        oc_aircraft_input_state_create(1, num_blades, 0),
        oc_aircraft_input_state_create_with_chunks(1, num_blades, 0, num_chunks)};
    for (auto* raw : inputs) {
        ASSERT_NE(raw, nullptr);
        auto* rotor = oc_aircraft_input_get_rotor_input(raw, 0);
        ASSERT_NE(rotor, nullptr);
        for (size_t blade = 0; blade < 2; ++blade) {
            EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, blade), kUnset) << "blade " << blade;
            EXPECT_EQ(oc_rotor_input_get_blade_input_flapping(rotor, blade), kUnset) << "blade " << blade;
            EXPECT_EQ(oc_rotor_input_get_blade_input_flapping_rate(rotor, blade), kUnset) << "blade " << blade;
            EXPECT_EQ(oc_rotor_input_get_blade_input_r0(rotor, blade), kUnset) << "blade " << blade;
        }

        oc_rotor_input_set_blade_input_pitch(rotor, 1, 0.7);
        EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 1), 0.7);
        EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 0), kUnset);
        EXPECT_EQ(oc_rotor_input_get_blade_input_flapping(rotor, 1), kUnset);
        oc_rotor_input_set_blade_input_flapping(rotor, 0, 0.1);
        oc_rotor_input_set_blade_input_flapping_rate(rotor, 0, 2.0);
        oc_rotor_input_set_blade_input_r0(rotor, 0, 0.03);
        EXPECT_EQ(oc_rotor_input_get_blade_input_flapping(rotor, 0), 0.1);
        EXPECT_EQ(oc_rotor_input_get_blade_input_flapping_rate(rotor, 0), 2.0);
        EXPECT_EQ(oc_rotor_input_get_blade_input_r0(rotor, 0), 0.03);
        EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 0), kUnset);
        oc_aircraft_input_state_destroy(raw);
    }
}

TEST_F(BladeInputTestFixture, CLevelOOBSafe) {
    size_t num_blades[1] = {1};
    size_t num_chunks[1] = {4};
    auto* raw = oc_aircraft_input_state_create_with_chunks(1, num_blades, 0, num_chunks);
    ASSERT_NE(raw, nullptr);

    auto* rotor = oc_aircraft_input_get_rotor_input(raw, 0);
    ASSERT_NE(rotor, nullptr);

    // An out-of-range blade index reads exactly infinity (the unset sentinel,
    // not 0.0) from every scalar getter, and a set there is dropped.
    oc_rotor_input_set_blade_input_pitch(rotor, 99, 1.0);
    oc_rotor_input_set_blade_input_flapping(rotor, 99, 1.0);
    oc_rotor_input_set_blade_input_flapping_rate(rotor, 99, 1.0);
    oc_rotor_input_set_blade_input_r0(rotor, 99, 1.0);
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 99), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_flapping(rotor, 99), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_flapping_rate(rotor, 99), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_r0(rotor, 99), kUnset);
    // The one blade that exists was not touched, and the first index past it
    // is out of range too.
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 0), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(rotor, 1), kUnset);

    // A null input reads the same sentinel.
    EXPECT_EQ(oc_rotor_input_get_blade_input_pitch(nullptr, 0), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_flapping(nullptr, 0), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_flapping_rate(nullptr, 0), kUnset);
    EXPECT_EQ(oc_rotor_input_get_blade_input_r0(nullptr, 0), kUnset);

    // OOB _ref should return null
    size_t len = 999;
    double* ptr = oc_rotor_input_get_blade_flap_deflection_ref(rotor, 99, &len);
    EXPECT_EQ(ptr, nullptr);
    EXPECT_EQ(len, 0u);

    oc_aircraft_input_state_destroy(raw);
}

}  // namespace