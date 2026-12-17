/* ------------------------------------------------------------------ */
/*  test_api_vtk.cpp                                                   */
/*                                                                    */
/*  Tests for VTK API:                                                 */
/*    - Null-safe destroy for all VTK types                            */
/*    - The blade surface takes one height per point of each element    */
/* ------------------------------------------------------------------ */

#include <gtest/gtest.h>
#include "small_rotor.hpp"

/* ================================================================== */
TEST(VTK, DestroyRotorNull) {
    oc_vtk_rotor_destroy(nullptr); /* should not crash */
}

/* ================================================================== */
TEST(VTK, DestroyWingNull) {
    oc_vtk_wing_destroy(nullptr); /* should not crash */
}

/* ================================================================== */
TEST(VTK, DestroyWakeNull) {
    oc_vtk_wake_destroy(nullptr); /* should not crash */
}

/* ================================================================== */
TEST(VTK, DestroyWingWakeNull) {
    oc_vtk_wing_wake_destroy(nullptr); /* should not crash */
}
/* ================================================================== */
TEST(VTK, DestroyRotorSurfaceNull) {
    oc_vtk_rotor_surface_destroy(nullptr); /* should not crash */
}

/* ================================================================== */
TEST(VTK, RotorSurfaceChecksTheContour) {
    oc_test::SmallRotor rotor(0.0, false, 1);
    std::vector<double> x{1.0, 0.5, 0.0, 0.5}, z(rotor.num_blades*rotor.elements*x.size(), 0.05);

    EXPECT_EQ(oc_build_vtu_rotor_surface(nullptr, x.data(), x.size(), z.data(), z.size()), nullptr);
    EXPECT_EQ(oc_build_vtu_rotor_surface(rotor.rotor, x.data(), x.size(), z.data(), z.size() - 1), nullptr);

    OC_VtkRotorSurface* surface = oc_build_vtu_rotor_surface(rotor.rotor, x.data(), x.size(), z.data(), z.size());
    ASSERT_NE(surface, nullptr);
    oc_vtk_rotor_surface_destroy(surface);
}
