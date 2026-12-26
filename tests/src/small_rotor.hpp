// A small four-bladed rotor in forward flight, built and stepped through the
// C API only. Shared by the tests that need a rotor with real loads.
#pragma once

#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>
#include <vector>

extern "C" {
#include "opencopter.h"
}

namespace oc_test {

inline OC_Vec3 v3(double x, double y, double z) { OC_Vec3 v; v.x = x; v.y = y; v.z = z; return v; }

// A small four-bladed rotor in forward flight. Its airfoil is a thin airfoil
// with zero-lift angle alpha_0, optionally Prandtl-Glauert corrected so the
// table lift differs from the solve's 2 pi and the near-wake solve iterates.
// A base_model replaces the thin airfoil (alpha_0 is then unused); the caller
// keeps it and destroys it after the rotor. The aircraft frame is tipped
// about y by shaft_tilt, so a freestream in the aircraft's x-z plane is not
// in the rotor plane unless the tilt is zero; a flow along y always is.
struct SmallRotor {
    size_t num_blades = 4;
    double R = 2.0, r_c = 0.22, omega = 109.12, dt = 0;
    double chord = 1.0/16.5;  // non-dimensional, constant along the span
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

    SmallRotor(double alpha_0, bool compressible, size_t max_iterations, bool profile_drag = false, bool blade_inputs = false,
               OC_AirfoilModel* base_model = nullptr, double shaft_tilt = -6.5*M_PI/180.0,
               int reversed_tip_vortex = 0, size_t sheet_filaments = 0, double far_wake_distance = 0.0) {
        dt = (M_PI/180.0)/std::fabs(omega);
        r = oc_generate_radius_points(&elements, r_c);
        std::vector<double> c(elements, chord), zero(elements, 0.0), twist(elements), cla(elements, 2.0*M_PI);
        for (size_t i = 0; i < elements; i++) twist[i] = (r[i] - 0.75)*(-6.5*M_PI/180.0);

        aircraft = oc_aircraft_create(1, 0);
        OC_AirfoilModel* af = base_model != nullptr ? base_model : oc_thin_airfoil_create(alpha_0);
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
        nw.reversed_tip_vortex = reversed_tip_vortex;
        nw.sheet_filaments = sheet_filaments;
        nw.far_wake_distance = far_wake_distance;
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
        oc_frame_rotate(root, v3(0, 1, 0), shaft_tilt);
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

}  // namespace oc_test
