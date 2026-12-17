/* ------------------------------------------------------------------ */
/*  test_api_neuralfoil.cpp                                            */
/*                                                                    */
/*  Tests for the libNeuralFoil and compressibility airfoil API:       */
/*    - option defaults and the Prandtl-Glauert + drag-divergence preset */
/*    - NeuralFoil creation from a NACA code and from coordinates      */
/*    - error reporting through oc_airfoil_last_error                  */
/*    - Prandtl-Glauert and drag-divergence wrapping                   */
/*    - BladeAirfoil tip relief                                        */
/*    - the C++ wrapper                                                */
/*  NeuralFoil tests skip when the library was built without it.      */
/* ------------------------------------------------------------------ */

#include <gtest/gtest.h>
#include "opencopter.h"
#include "opencopter.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

static const double PI = 3.14159265358979;

// Small, fast network and coarse table: these tests check the plumbing, not
// the aerodynamics (the D unit tests do that).
static OC_NeuralFoilOptions quick_options() {
    OC_NeuralFoilOptions o;
    oc_neuralfoil_options_default(&o);
    o.model_size = "xxsmall";
    o.table_alpha_step_deg = 0.5;
    o.table_n_re = 8;
    return o;
}

#define REQUIRE_NEURALFOIL() \
    do { if (!oc_neuralfoil_available()) GTEST_SKIP() << "built without libNeuralFoil"; } while (0)

TEST(NeuralFoil, OptionDefaults) {
    OC_NeuralFoilOptions o;
    oc_neuralfoil_options_default(&o);
    EXPECT_EQ(o.model_size, nullptr);
    EXPECT_DOUBLE_EQ(o.n_crit, 9.0);
    EXPECT_EQ(o.cst_weights_per_side, 8);
    EXPECT_DOUBLE_EQ(o.reference_reynolds, 1.0e6);
    EXPECT_EQ(o.tabulate, 1);
    EXPECT_EQ(o.table_n_re, 48);
    EXPECT_EQ(o.table_viterna_post_stall, 1);
    oc_neuralfoil_options_default(nullptr);  // must not crash
}

TEST(NeuralFoil, CreateNaca4) {
    REQUIRE_NEURALFOIL();
    OC_NeuralFoilOptions o = quick_options();
    OC_AirfoilModel* af = oc_neuralfoil_create_naca4("0012", &o);
    ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
    EXPECT_STREQ(oc_airfoil_last_error(), "");

    EXPECT_NEAR(oc_airfoil_zero_lift_aoa(af), 0.0, 0.2 * PI / 180.0);
    EXPECT_GT(oc_airfoil_lift_curve_slope(af), 5.0);
    EXPECT_LT(oc_airfoil_lift_curve_slope(af), 7.5);

    const double a = 4.0 * PI / 180.0;
    const double cl = oc_airfoil_get_Cl_at(af, a, 0.0, 1.0e6, 0.0);
    EXPECT_GT(cl, 0.3);
    EXPECT_LT(cl, 0.55);
    // Drag falls with Reynolds number.
    EXPECT_GT(oc_airfoil_get_Cd_at(af, a, 0.0, 1.0e5, 0.0), oc_airfoil_get_Cd_at(af, a, 0.0, 5.0e6, 0.0));
    // NaN Reynolds number and the (alpha, Mach) query use the reference Re.
    EXPECT_DOUBLE_EQ(oc_airfoil_get_Cl_at(af, a, 0.0, NAN, 0.0), oc_airfoil_get_Cl_at(af, a, 0.0, 1.0e6, 0.0));
    EXPECT_DOUBLE_EQ(oc_airfoil_get_Cl(af, a, 0.3), oc_airfoil_get_Cl_at(af, a, 0.3, 1.0e6, 0.0));
    // NeuralFoil itself ignores Mach.
    EXPECT_DOUBLE_EQ(oc_airfoil_get_Cl_at(af, a, 0.6, 1.0e6, 0.0), oc_airfoil_get_Cl_at(af, a, 0.0, 1.0e6, 0.0));
    // The tabulated polar covers the whole circle.
    EXPECT_NEAR(oc_airfoil_get_Cl_at(af, PI, 0.0, 1.0e6, 0.0), 0.0, 1e-9);

    oc_airfoil_model_destroy(af);
}

TEST(NeuralFoil, CreateFromCoordinates) {
    REQUIRE_NEURALFOIL();
    // NACA 2412, 200 points per side, Selig order.
    const int n = 200;
    std::vector<double> x, y;
    std::vector<double> ux(n), uy(n), lx(n), ly(n);
    const double m = 0.02, p = 0.4, t = 0.12;
    for (int i = 0; i < n; ++i) {
        const double xi = 0.5 * (1.0 - std::cos(i * PI / (n - 1)));
        double yc, dyc;
        if (xi < p) { yc = m / (p * p) * (2 * p * xi - xi * xi); dyc = 2 * m / (p * p) * (p - xi); }
        else { yc = m / ((1 - p) * (1 - p)) * ((1 - 2 * p) + 2 * p * xi - xi * xi); dyc = 2 * m / ((1 - p) * (1 - p)) * (p - xi); }
        const double yt = 5 * t * (0.2969 * std::sqrt(xi) - 0.1260 * xi - 0.3516 * xi * xi + 0.2843 * xi * xi * xi - 0.1015 * xi * xi * xi * xi);
        const double th = std::atan(dyc);
        ux[i] = xi - yt * std::sin(th); uy[i] = yc + yt * std::cos(th);
        lx[i] = xi + yt * std::sin(th); ly[i] = yc - yt * std::cos(th);
    }
    for (int i = n - 1; i >= 0; --i) { x.push_back(ux[i]); y.push_back(uy[i]); }
    for (int i = 1; i < n; ++i) { x.push_back(lx[i]); y.push_back(ly[i]); }

    OC_NeuralFoilOptions o = quick_options();
    OC_AirfoilModel* af = oc_neuralfoil_create(x.data(), y.data(), x.size(), &o);
    ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
    // Camber: negative zero-lift angle, positive lift at zero incidence.
    EXPECT_LT(oc_airfoil_zero_lift_aoa(af), -1.0 * PI / 180.0);
    EXPECT_GT(oc_airfoil_get_Cl_at(af, 0.0, 0.0, 1.0e6, 0.0), 0.1);
    oc_airfoil_model_destroy(af);
}

TEST(NeuralFoil, ErrorsAreReported) {
    OC_AirfoilModel* af = oc_neuralfoil_create_naca4("23012", nullptr);
    EXPECT_EQ(af, nullptr);
    EXPECT_GT(std::string(oc_airfoil_last_error()).size(), 0u);

    EXPECT_EQ(oc_neuralfoil_create_naca4(nullptr, nullptr), nullptr);
    EXPECT_EQ(oc_neuralfoil_create(nullptr, nullptr, 0, nullptr), nullptr);
    EXPECT_EQ(oc_neuralfoil_create_from_selig_file("/nonexistent/airfoil.dat", nullptr), nullptr);
    EXPECT_NE(std::string(oc_airfoil_last_error()).find("not found"), std::string::npos);

    if (oc_neuralfoil_available()) {
        OC_NeuralFoilOptions o = quick_options();
        o.data_file = "/nonexistent/weights.npz";
        EXPECT_EQ(oc_neuralfoil_create_naca4("0012", &o), nullptr);
        EXPECT_NE(std::string(oc_airfoil_last_error()).find("weights.npz"), std::string::npos);
    }
}

TEST(Compressibility, OptionPresets) {
    OC_CompressibilityOptions d;
    oc_compressibility_options_default(&d);
    EXPECT_EQ(d.prandtl_glauert, 1);
    EXPECT_DOUBLE_EQ(d.reference_mach, 0.0);
    EXPECT_TRUE(std::isnan(d.stall_pos_deg));
    EXPECT_DOUBLE_EQ(d.m_dd0, 0.0);

    OC_CompressibilityOptions v;
    oc_compressibility_options_prandtl_glauert_drag_divergence(&v);
    EXPECT_EQ(v.prandtl_glauert, 1);
    EXPECT_DOUBLE_EQ(v.m_dd0, 0.76);
    EXPECT_DOUBLE_EQ(v.k_alpha, 1.35);
    EXPECT_DOUBLE_EQ(v.k_dd, 30.0);
    EXPECT_DOUBLE_EQ(v.m_dd_floor, 0.3);
}

TEST(Compressibility, WrapThinAirfoil) {
    OC_AirfoilModel* thin = oc_thin_airfoil_create(0.0);
    ASSERT_NE(thin, nullptr);
    OC_CompressibilityOptions v;
    oc_compressibility_options_prandtl_glauert_drag_divergence(&v);
    OC_AirfoilModel* af = oc_compressible_airfoil_create(thin, &v);
    ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
    // The wrapper keeps the base alive after its handle is destroyed.
    oc_airfoil_model_destroy(thin);

    const double a = 4.0 * PI / 180.0;
    // Prandtl-Glauert: 1/beta = 1/0.8 at M = 0.6.
    EXPECT_NEAR(oc_airfoil_get_Cl(af, a, 0.6), 2.0 * PI * a / 0.8, 1e-12);
    EXPECT_NEAR(oc_airfoil_lift_curve_slope_at(af, 0.6), 2.0 * PI / 0.8, 1e-12);
    EXPECT_NEAR(oc_airfoil_lift_curve_slope(af), 2.0 * PI, 1e-12);
    // Drag divergence: 30 (0.86 - 0.76)^3 at zero incidence; tip relief lowers M_eff.
    EXPECT_NEAR(oc_airfoil_get_Cd_at(af, 0.0, 0.86, NAN, 0.0), 30.0 * 0.001, 1e-12);
    EXPECT_NEAR(oc_airfoil_get_Cd_at(af, 0.0, 0.86, NAN, 0.08), 30.0 * 0.02 * 0.02 * 0.02, 1e-12);
    EXPECT_DOUBLE_EQ(oc_airfoil_get_Cd(af, 0.0, 0.70), 0.0);

    // Applying Prandtl-Glauert twice is refused.
    EXPECT_EQ(oc_compressible_airfoil_create(af, nullptr), nullptr);
    EXPECT_GT(std::string(oc_airfoil_last_error()).size(), 0u);
    EXPECT_EQ(oc_compressible_airfoil_create(nullptr, nullptr), nullptr);

    oc_airfoil_model_destroy(af);
}

TEST(Compressibility, WrapNeuralFoil) {
    REQUIRE_NEURALFOIL();
    OC_NeuralFoilOptions o = quick_options();
    OC_AirfoilModel* nf = oc_neuralfoil_create_naca4("4412", &o);
    ASSERT_NE(nf, nullptr) << oc_airfoil_last_error();
    OC_AirfoilModel* af = oc_compressible_airfoil_create(nf, nullptr);
    ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
    const double a = 2.0 * PI / 180.0;
    EXPECT_NEAR(oc_airfoil_get_Cl_at(af, a, 0.6, 1.0e6, 0.0), oc_airfoil_get_Cl_at(nf, a, 0.6, 1.0e6, 0.0) / 0.8, 1e-12);
    oc_airfoil_model_destroy(af);
    oc_airfoil_model_destroy(nf);
}

TEST(BladeAirfoil, TipRelief) {
    OC_BladeAirfoil* ba = oc_blade_airfoil_create_basic(16, 0.0);
    ASSERT_NE(ba, nullptr);
    double dmach = -1.0, chords = -1.0;
    oc_blade_airfoil_get_tip_relief(ba, &dmach, &chords);
    EXPECT_DOUBLE_EQ(dmach, 0.0);
    EXPECT_DOUBLE_EQ(chords, 1.0);
    oc_blade_airfoil_set_tip_relief(ba, 0.08, 1.5);
    oc_blade_airfoil_get_tip_relief(ba, &dmach, &chords);
    EXPECT_DOUBLE_EQ(dmach, 0.08);
    EXPECT_DOUBLE_EQ(chords, 1.5);
    oc_blade_airfoil_set_tip_relief(nullptr, 0.1, 1.0);       // must not crash
    oc_blade_airfoil_get_tip_relief(nullptr, &dmach, &chords);
    oc_blade_airfoil_destroy(ba);
}

TEST(CppNeuralFoil, WrapperRoundTrip) {
    using namespace opencopter;
    auto thin = AirfoilModel::thin_airfoil(0.0);
    auto pg = AirfoilModel::compressible(thin, CompressibilityOptions::prandtl_glauert_drag_divergence());
    EXPECT_NEAR(pg.get_Cl(0.05, 0.6), 2.0 * PI * 0.05 / 0.8, 1e-12);
    EXPECT_NEAR(pg.get_Cd_at(0.0, 0.86, NAN), 0.03, 1e-12);
    EXPECT_THROW(AirfoilModel::compressible(pg), std::runtime_error);
}

TEST(CppNeuralFoil, Naca4) {
    using namespace opencopter;
    if (!AirfoilModel::neuralfoil_available()) GTEST_SKIP() << "built without libNeuralFoil";
    NeuralFoilOptions o;
    o.model_size = "xxsmall";
    o.table_alpha_step_deg = 0.5;
    o.table_n_re = 8;
    auto af = AirfoilModel::neuralfoil_naca4("0012", o);
    EXPECT_GT(af.lift_curve_slope(), 5.0);
    EXPECT_THROW(AirfoilModel::neuralfoil_naca4("12"), std::runtime_error);
    try {
        AirfoilModel::neuralfoil_naca4("12");
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("four digits"), std::string::npos);
    }
}

TEST(NeuralFoil, NonDivisorAngleSpacingIsPeriodic) {
    REQUIRE_NEURALFOIL();
    for (double spacing : {0.7, 1.3}) {
        auto options = quick_options();
        options.table_alpha_step_deg = spacing;
        auto* af = oc_neuralfoil_create_naca4("0012", &options);
        ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
        const double alpha = -175.0*PI/180.0;
        EXPECT_NEAR(oc_airfoil_get_Cl(af, alpha, 0.0), oc_airfoil_get_Cl(af, alpha + 2*PI, 0.0), 1e-12);
        EXPECT_NEAR(oc_airfoil_get_Cd(af, alpha, 0.0), oc_airfoil_get_Cd(af, alpha - 2*PI, 0.0), 1e-12);
        oc_airfoil_model_destroy(af);
    }
}

TEST(NeuralFoil, NonDivisorAngleSpacingIsContinuousAcrossTheSeam) {
    REQUIRE_NEURALFOIL();
    // The table runs from -180 to +180 degrees and wraps. A spacing that does
    // not divide 360 degrees is where a wrapped table can end up with a seam
    // interval of the wrong width, so check the polar across +-180 degrees
    // itself: just below +180 and just above -180 are 2 eps apart in angle,
    // and the table cannot change by more than its steepest slope over that.
    // The airfoil models expose no moment coefficient through the C API, so
    // Cl and Cd only.
    const double deg = PI/180.0;
    for (double spacing : {0.7, 1.3}) {
        auto options = quick_options();
        options.table_alpha_step_deg = spacing;
        auto* af = oc_neuralfoil_create_naca4("0012", &options);
        ASSERT_NE(af, nullptr) << oc_airfoil_last_error();
        const double h = spacing*deg;

        // The steepest slope of each polar within three grid steps of the seam,
        // by differences over one step on either side of it.
        double cl_slope = 0.0, cd_slope = 0.0;
        for (int j = 0; j < 3; ++j) {
            for (double side : {1.0, -1.0}) {
                const double a = side*(PI - j*h), b = side*(PI - (j + 1)*h);
                cl_slope = std::max(cl_slope, std::fabs(oc_airfoil_get_Cl(af, a, 0.0) - oc_airfoil_get_Cl(af, b, 0.0))/h);
                cd_slope = std::max(cd_slope, std::fabs(oc_airfoil_get_Cd(af, a, 0.0) - oc_airfoil_get_Cd(af, b, 0.0))/h);
            }
        }
        EXPECT_GT(cl_slope, 1.0) << "the lift slope near 180 degrees is of order 1 per radian";

        for (double eps_deg : {0.01, 0.05, 0.2, 0.5*spacing, 0.99*spacing}) {
            const double eps = eps_deg*deg;
            const double below = PI - eps, above = -PI + eps;
            // The slope bound with a 50 percent margin for the interpolant
            // not being exactly linear between nodes.
            EXPECT_NEAR(oc_airfoil_get_Cl(af, below, 0.0), oc_airfoil_get_Cl(af, above, 0.0), 1.5*cl_slope*2*eps + 1e-12)
                << "Cl, spacing " << spacing << ", eps " << eps_deg;
            EXPECT_NEAR(oc_airfoil_get_Cd(af, below, 0.0), oc_airfoil_get_Cd(af, above, 0.0), 1.5*cd_slope*2*eps + 1e-12)
                << "Cd, spacing " << spacing << ", eps " << eps_deg;
        }

        // Within one grid step of the seam, on either side, every value is finite.
        for (int k = -16; k <= 16; ++k) {
            const double alpha = PI + k*h/16.0;
            EXPECT_TRUE(std::isfinite(oc_airfoil_get_Cl(af, alpha, 0.0))) << "Cl at 180 deg + " << k*spacing/16.0;
            EXPECT_TRUE(std::isfinite(oc_airfoil_get_Cd(af, alpha, 0.0))) << "Cd at 180 deg + " << k*spacing/16.0;
        }
        oc_airfoil_model_destroy(af);
    }
}

TEST(NeuralFoil, InvalidAngleGridsAreRejected) {
    REQUIRE_NEURALFOIL();
    for (double spacing : {200.0, 1e-20, HUGE_VAL}) {
        auto options = quick_options();
        options.table_viterna_post_stall = 0;
        options.table_alpha_step_deg = spacing;
        EXPECT_EQ(oc_neuralfoil_create_naca4("0012", &options), nullptr);
        EXPECT_NE(std::string(oc_airfoil_last_error()).find("table"), std::string::npos);
    }
}
