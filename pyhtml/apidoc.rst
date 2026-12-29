Simulation
=============

Classes
-------

.. autoclass:: libopencopter.Atmosphere
   :members:
   :undoc-members:

Functions
---------

.. autofunction:: libopencopter.step(ac_state, aircraft, ac_input_state, wake_history, atmo, iteration, dt, trackBWIevents, converged)

.. autofunction:: libopencopter.basic_aircraft_rotor_dynamics(input_state, dt)

.. autofunction:: libopencopter.basic_single_rotor_dynamics(input_state, dt)

.. autofunction:: libopencopter.chunk_size

Geometry
========

Classes
-------

.. autoclass:: libopencopter.Aircraft
   :members:
   :undoc-members:

.. autoclass:: libopencopter.RotorGeometry
   :members:
   :undoc-members:

.. autoclass:: libopencopter.BladeGeometry
   :members:
   :undoc-members:

.. autoclass:: libopencopter.BladeGeometryChunk
   :members:
   :undoc-members:

Functions
---------

.. autofunction:: libopencopter.set_r(bg, data)

.. autofunction:: libopencopter.set_twist(bg, data)

.. autofunction:: libopencopter.set_chord(bg, data)

.. autofunction:: libopencopter.set_C_l_alpha(bg, data)

.. autofunction:: libopencopter.set_alpha_0(bg, data)

.. autofunction:: libopencopter.set_sweep(bg, data)

.. autofunction:: libopencopter.set_xi(bg, data)

.. autofunction:: libopencopter.set_thickness(bg, data)

.. autofunction:: libopencopter.sweep_from_quarter_chord(r, xi)

.. autofunction:: libopencopter.generate_radius_points(n_sections, root_cutout)

.. py:function:: libopencopter.compute_blade_vectors(blade)

   Compute the directions along the quarter-chord line of a :class:`BladeGeometry`. Call it after the radius, quarter chord and sweep are set.

The values set are read back with ``get_r``, ``get_twist``, ``get_chord``, ``get_xi`` and ``get_thickness``.

A blade's circulation and near-wake settings, from ``BladeGeometry.set_near_wake``, are read back with:

.. autofunction:: libopencopter.get_near_wake_model(blade)

.. autofunction:: libopencopter.get_near_wake_angle(blade)

.. autofunction:: libopencopter.get_num_trailers(blade)

.. autofunction:: libopencopter.get_shed_core_radius(blade)

.. autofunction:: libopencopter.get_reversed_tip_vortex(blade)

.. autofunction:: libopencopter.get_sheet_filaments(blade)

.. autofunction:: libopencopter.get_chord_samples(blade)

.. autofunction:: libopencopter.get_far_wake_distance(blade)

Airfoils
========

The sections of a blade take their coefficients from a ``BladeAirfoil``, built from a list of airfoil models and the range of elements each covers. The models are ``ThinAirfoil``, ``AeroDAS``, ``C81``, ``NeuralFoil`` and ``CompressibleAirfoil``, which wraps one of the others.

Functions
---------

.. py:function:: libopencopter.load_c81_file(filename)

   Read a ``C81`` deck, tables of lift, drag and moment over angle of attack and Mach number.

.. py:function:: libopencopter.create_aerodas_from_xfoil_polar(filename, tbyc)

   Build an ``AeroDAS`` model from an XFOIL polar and the thickness over the chord.

.. py:function:: libopencopter.neuralfoil_available()

   Whether the library was built with libNeuralFoil.

.. py:function:: libopencopter.create_neuralfoil(x, y, model_size="xlarge", reference_reynolds=1.0e6, ...)

   Build a ``NeuralFoil`` model from the coordinates of an airfoil in Selig order: trailing edge, upper surface, leading edge, lower surface, trailing edge.

.. py:function:: libopencopter.create_neuralfoil_naca4(code, model_size="xlarge", reference_reynolds=1.0e6, ...)

   The same for a NACA 4-digit section, such as ``"0012"``.

.. py:function:: libopencopter.create_neuralfoil_from_selig_file(filename, model_size="xlarge", reference_reynolds=1.0e6, ...)

   The same for a file of coordinates in Selig order.

.. py:function:: libopencopter.create_compressible_airfoil(base, prandtl_glauert=True, reference_mach=0.0, ...)

   Wrap an airfoil model with compressibility corrections. See the README for the options.

.. py:function:: libopencopter.create_compressible_airfoil_prandtl_glauert_drag_divergence(base)

   Wrap an airfoil model with the Prandtl-Glauert correction and drag divergence, with the standard constants.

.. py:function:: libopencopter.standard_drag_divergence()

   The standard constants of the drag-divergence correction.

.. py:function:: libopencopter.standard_tip_relief()

   The standard tip relief: the Mach number decrement at the tip and the chords it acts over.

.. py:function:: libopencopter.embeds_compressibility(airfoil)

   Whether the data of a model already contain the effects of compressibility, as a C81 deck does.

.. autofunction:: libopencopter.set_tip_relief(blade_airfoil, dmach, chords)

.. autofunction:: libopencopter.set_yawed_flow(blade_airfoil, model)

State
=====

Classes
-------

.. autoclass:: libopencopter.AircraftState
   :members:
   :undoc-members:

.. autoclass:: libopencopter.RotorState
   :members:
   :undoc-members:

.. autoclass:: libopencopter.BladeState
   :members:
   :undoc-members:

.. autoclass:: libopencopter.BladeStateChunk
   :members:
   :undoc-members:

Functions
---------

.. autofunction:: libopencopter.get_dC_T(blade_state)

.. autofunction:: libopencopter.get_dC_Q(blade_state)

.. autofunction:: libopencopter.get_aoa(blade_state)

.. autofunction:: libopencopter.get_gamma(blade_state)

.. autofunction:: libopencopter.get_d_gamma(blade_state)

.. autofunction:: libopencopter.get_dC_L(blade_state)

.. autofunction:: libopencopter.get_dC_D(blade_state)

.. autofunction:: libopencopter.get_aoa_eff(blade_state)

.. autofunction:: libopencopter.get_inflow_angle(blade_state)

.. autofunction:: libopencopter.get_theta(blade_state)

.. autofunction:: libopencopter.get_u_p(blade_state)

.. autofunction:: libopencopter.get_u_t(blade_state)

.. autofunction:: libopencopter.get_dC_N(blade_state)

.. autofunction:: libopencopter.get_dC_c(blade_state)

.. autofunction:: libopencopter.get_x(blade_state)

.. autofunction:: libopencopter.get_y(blade_state)

Functions named ``fill_`` write the same into an existing array rather than returning a new one, in double (``d``) or single (``f``) precision by the last letter of the name. These quantities have no ``get_`` function:

.. autofunction:: libopencopter.fill_dC_Db(blade_state, data)

.. autofunction:: libopencopter.fill_dC_R(blade_state, data)

.. autofunction:: libopencopter.fill_u_rd(blade_state, data)

.. py:function:: libopencopter.CreateAircraftState(num_rotors, num_blades, num_elements, num_wings, num_wing_parts, num_span_nodes, num_chord_nodes, ac, rotor_inflows, wing_inflows, direction)

   Build an :class:`AircraftState`, with the inflow model of each rotor and wing. ``num_blades`` and ``num_wing_parts`` have one value per rotor and per wing, and ``direction`` is 1 for each counter-clockwise rotor and -1 for each clockwise one.

Input State
===========

Classes
-------

.. autoclass:: libopencopter.AircraftInputState
   :members:
   :undoc-members:

.. autoclass:: libopencopter.RotorInputState
   :members:
   :undoc-members:

Functions
---------

.. py:function:: libopencopter.set_blade_pitch(ac_input, rotor_idx, blade_idx, pitch)

   Set the pitch of one blade, radians. ``get_blade_pitch(ac_input, rotor_idx, blade_idx)`` returns it.

.. py:function:: libopencopter.set_blade_pitch_rate(ac_input, rotor_idx, blade_idx, rate)

   Set the rate of that pitch, rad/s, which adds to the angle that sets the circulation.

.. py:function:: libopencopter.set_blade_twist_deflection(ac_input, rotor_idx, blade_idx, twist)

   Set the elastic twist at each radial station, radians, added to the built-in twist.

.. py:function:: libopencopter.set_blade_twist_rate(ac_input, rotor_idx, blade_idx, rate)

   Set the rate of the elastic twist at each radial station, rad/s.

.. py:function:: libopencopter.get_blade_azimuth(ac, ac_input, rotor_idx, blade_idx)

   The azimuth of one blade, radians.

Inflow Models
=============

Classes
-------
.. autoclass:: libopencopter.HuangPeters
   :members:
   :undoc-members:

.. autoclass:: libopencopter.NullInflow
   :members:
   :undoc-members:

.. autoclass:: libopencopter.WingInflow
   :members:
   :undoc-members:

Wake
====

Classes
-------

.. autoclass:: libopencopter.WakeHistory
   :members:
   :undoc-members:

.. autoclass:: libopencopter.Wake
   :members:
   :undoc-members:

.. autoclass:: libopencopter.RotorWake
   :members:
   :undoc-members:

.. autoclass:: libopencopter.ShedVortex
   :members:
   :undoc-members:

.. autoclass:: libopencopter.VortexFilament
   :members:
   :undoc-members:

.. autoclass:: libopencopter.FilamentChunk
   :members:
   :undoc-members:

Functions
---------

.. autofunction:: libopencopter.get_wake_x_component(vortex_filament)

.. autofunction:: libopencopter.get_wake_y_component(vortex_filament)

.. autofunction:: libopencopter.get_wake_z_component(vortex_filament)

.. autofunction:: libopencopter.get_wake_gamma_component(vortex_filament)

.. autofunction:: libopencopter.get_wake_r_c_component(vortex_filament)

.. autofunction:: libopencopter.get_wake_v_z_component(vortex_filament)

.. py:function:: libopencopter.compute_wake_induced_velocities(wake, x, y, z, ac_state, rotor_idx, single_rotor=False)

   The velocity that the vortex filaments of the wake, trailed and shed, induce at a chunk of points. With ``single_rotor``, those of rotor ``rotor_idx`` alone.

Vtk integration
===============

Classes
-------

.. autoclass:: libopencopter.VtkWake
   :members:
   :undoc-members:

.. autoclass:: libopencopter.VtkRotor
   :members:
   :undoc-members:

Functions
---------

.. autofunction:: libopencopter.build_base_vtu_rotor(rotor)

.. autofunction:: libopencopter.write_rotor_vtu(base_filename, iteration, rotor_idx, vtk_rotor, rotor_state, rotor_geom)

.. autofunction:: libopencopter.build_base_vtu_wake(wake)

.. autofunction:: libopencopter.write_wake_vtu(base_filename, iteration, vtk_wake, wake)

.. autofunction:: libopencopter.build_base_vtu_rotor_surface(rotor, contour_x, contour_z)

.. autofunction:: libopencopter.write_rotor_surface_vtu(base_filename, iteration, rotor_idx, surface, rotor_state, rotor_geom)

.. autofunction:: libopencopter.write_wake_field_vtu(filename, ac_state, wake, delta, starts, num_x, num_y, num_z)

.. autofunction:: libopencopter.write_inflow_vtu(filename, ac_state, wake, delta, starts, num_x, num_y, num_z)
