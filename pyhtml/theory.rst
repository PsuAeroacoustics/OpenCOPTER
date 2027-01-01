High Level Overview
===================

OpenCOPTER computes the loads of rotors, and of wings and a fuselage in their flow, with vortex methods. Each blade is a lifting line whose circulation is solved together with the airfoil tables of its sections. It leaves a wake of vortex filaments, which act on every blade through the Biot-Savart law.

The filaments are not moved by each other's velocity, which would take a time that grows with the square of their number. They are carried by a dynamic inflow model, which gives the velocity a rotor induces anywhere in the flow from a small set of states. The model is based on potential flow theory, so the fields of several rotors add up to the flow of a multirotor.

Each kind of source is thus represented once for each use: the wake is moved by the inflow models, and the blades, wings and fuselage take the velocity of the vortex filaments.

Solution Procedure
===================
The present model is inspired by Van der Wall's :cite:p:`van_der_wall_extensions_2012` generalization of Beddoes' prescribed wake model :cite:p:`beddoes_wake_1985`, with a nonuniformly loaded actuator disk in place of an empirical inflow. A run starts with no wake, and with the inflow states in equilibrium with a small load. It is stepped in time until the loads repeat. Each time step does the following:

#. The frames, and with them the blades, are moved to their new positions.
#. For each blade, the velocity at its sections is summed from the wake left by the previous step, the bound vortices of the other blades, the wings, the fuselage and the freestream.
#. The blade's circulation is solved together with the airfoil tables, and the section loads follow from it (`Lift Model`_ and `Circulation Model`_).
#. New trailed vortex elements, and at set intervals a new shed filament, leave the blade. All wake elements are moved with the velocity of the inflow models, the wings, the fuselage and the freestream (`Wake Model`_).
#. If there is a fuselage and it is due, its panels are solved in the new flow (`Fuselage`_).
#. The blade loads are integrated into the pressure coefficients of each rotor's inflow model, and its states, equations :eq:`main_system` and :eq:`adjoint_system`, are advanced (`Dynamic Inflow Model`_).
#. The wings' vortex lattices are solved.

The wake moves with the inflow, wing and fuselage states of the previous step, and the blades see the fuselage and the wings as the previous step left them. The wake is advanced with the forward Euler method, and the states of the Huang-Peters inflow with the trapezoidal rule.

Dynamic Inflow Model
--------------------
The dynamic inflow model used for this work is an implementation of the model of Huang et al. :cite:p:`huang_converged_2015`, changed in the ways listed under `Differences from the Published Model`_. It gives the velocity an actuator disk induces anywhere in space by blending several solutions, each used where it is best suited. As part of the Peters dynamic inflow model lineage :cite:p:`peters_finite_1989,peters_correlation_1991,morillo_velocity_2002`, this model solves the incompressible potential flow equations along the free-stream line. By the nature of the potential flow equations being a form of Laplace's equation, the system can be solved in ellipsoidal coordinates for the pressure discontinuity on the disk using a separation of variables solution with the pressure potential being one of either:

.. math::
      \Phi^m_n &= \frac{1}{\nu}P^m_n(\nu)Q^m_n(i\eta)\cos(m\psi)

      \Phi^m_n &= P^m_n(\nu)Q^m_n(i\eta)\cos(m\psi)

The first form is used with Nowak-He (NH) state variables and the second with Morillo-Duffy (MD) state variables. The NH form converges well on the disk while the MD form converges well everywhere else.

The model works in coordinates normalized by the rotor radius, with :math:`x` positive upstream, :math:`z` positive down through the disk, and time in radians of rotor rotation.

The derivation of the model will largely be skipped here for brevity, but an overview of the implementation details follows. There are two base velocity formulations and their adjoints that the rest of the solution builds upon, based on the two different potential forms:

.. math::
	:nowrap:

	\begin{align}
		V_{MD} &= \sum_{m,n}^\infty a^m_n P^m_n(\nu)Q^m_n(i\eta)\cos(m\psi) \\
		V_{NH} &= \sum_{m+n=odd}^\infty \alpha^m_n \frac{1}{\nu}P^m_n(\nu)Q^m_{m+1}(i\eta)\cos(m\psi) \nonumber \\
		&+ \sum_{m+n=even}^\infty a^m_n P^m_n(\nu)Q^m_{m+1}(i\eta)\cos(m\psi)  \\
		V_{MD}^* &= \sum_{m,n}^\infty \Delta^m_n P^m_n(\nu)Q^m_n(i\eta)\cos(m\psi) \\
		V_{NH}^* &= \sum_{m+n=odd}^\infty \Lambda^m_n \frac{1}{\nu}P^m_n(\nu)Q^m_{m+1}(i\eta)\cos(m\psi) \nonumber \\
		&+ \sum_{m+n=even}^\infty \Delta^m_n P^m_n(\nu)Q^m_{m+1}(i\eta)\cos(m\psi)
	\end{align}

where :math:`a^m_n` are the MD state variables and :math:`\alpha^m_n` are the NH state variables and :math:`\Delta^m_n` and :math:`\Lambda^m_n` are their respective adjoint states. The sums are truncated at a highest harmonic :math:`M_o` for the terms with :math:`m+n` odd, which carry the pressure, and :math:`M_e` for those with :math:`m+n` even, the mass sources. This pair is the order of the model. Only the cosine terms are written here; each with :math:`m > 0` has a sine counterpart with states of its own, which obey the same equations. These state variables are transformations of one-another through the following relation:

.. math::
	:nowrap:

	\begin{align}
		&\{a^m_j\} = [A^m_{nj}]^{-1}\{\alpha^m_n\} \\
		&\{\Delta^m_j\} = [A^m_{nj}]^{-1}\{\Lambda^m_n\} \\
		&[A^m_{nj}] = \frac{(-1)^\frac{n + j - 2m}{2}2\sqrt{2n + 1}\sqrt{2j + 1}}{\sqrt{H^m_n}\sqrt{H^m_j}(n + j)(n + j + 2)\left[(n - j)^2 - 1 \right]} \\
		&H^m_n = \frac{(n + m - 1)!!(n - m - 1)!!}{(n + m)!!(n - m)!!}
	\end{align}

The state variables are computed through the following system:

.. math::
	:label: main_system

	\boldsymbol{M}_{NH}\{\dot\alpha^m_n\} + \boldsymbol{D}\boldsymbol{V}\boldsymbol{L}^{-1}\boldsymbol{M}_{NH}\{\alpha^m_n\} = \boldsymbol{D}\{\tau^m_n\}
	
.. math::
	:label: adjoint_system

	-\boldsymbol{M}_{NH}\{\dot\Lambda^m_n\} + \boldsymbol{D}\boldsymbol{V}\boldsymbol{L}^{-1}\boldsymbol{M}_{NH}\{\Lambda^m_n\} = \boldsymbol{D}
	\begin{bmatrix}\ddots & & \\ & (-1)^{j + 1} & \\ & & \ddots\end{bmatrix}\{\tau^m_n\}

Where :math:`\boldsymbol{V}` is the diagonal mass flow matrix:

.. math::
   \boldsymbol{V} = \begin{bmatrix} 
   V_T & & & \\
   & V & &\\
   && V & \\
   &&& \ddots
   \end{bmatrix}

Where :math:`V_T`, for the first state, is the total flow at the rotor and :math:`V`, for all the others, is the mass-flow parameter :cite:p:`peters_correlation_1991`:

.. math::
	:label: mass_flow

	&V_T = \sqrt{\mu^2 + (\lambda_f + \bar v_z)^2}

	&V = \frac{\mu^2 + (\lambda_f + \bar v_z)(\lambda_f + 2\bar v_z)}{V_T}

Here :math:`\mu` and :math:`\lambda_f` are the components of the freestream in the plane of the disk and down through it, over the tip speed, and :math:`\bar v_z` is the average induced velocity at the rotor:

.. math::
	\bar v_z = \frac{2}{\sqrt{3}}\begin{bmatrix}
		1 & 0 & \hdots
	\end{bmatrix}\boldsymbol{L}^{-1}\boldsymbol{M}_{NH}\{\alpha\}

The matrix :math:`\boldsymbol L` and the blends below depend on the wake skew angle

.. math::
	\chi = \tan^{-1}\left(\frac{\mu}{\lambda_f + \bar v_z}\right)

which is zero in hover and near 90° in fast edgewise flight. When the net flow is up through the disk, :math:`\chi > 90°`, the closed-form :math:`\boldsymbol L` :cite:p:`peters_correlation_1991` does not hold. The field is then the mirror image in the plane of the disk of the one at :math:`180° - \chi`.

The loads enter through the pressure coefficients, integrals over the blades of the section thrust :math:`\mathrm{d}C_T` along the rotor's axis:

.. math::
	\tau^m_n = c_m \sum_{k=1}^{N_B} \int_{r_c}^1 \frac{\mathrm{d}C_{T_k}}{\mathrm{d}r}\phi^m_n(r)\cos(m\psi_k)\,\mathrm{d}r, \qquad c_0 = \tfrac{1}{4}, \quad c_{m>0} = \tfrac{1}{2}

where :math:`\phi^m_n` is the radial shape function of the term and :math:`\psi_k` is the azimuth of the section, which on a swept blade includes the offset of its quarter chord. These factors, and the :math:`2/\sqrt 3` above, give the velocity field that the rotor's thrust calls for, with a mean inflow of :math:`C_T/(2V_T)`. They are the pressure integrals of Peters and He :cite:p:`peters_correlation_1991`, whose factors are printed as :math:`1/(2\pi)` and :math:`1/\pi`: there the load is divided by :math:`\rho\Omega^2R^3`, which makes it :math:`\pi\,\mathrm{d}C_T`, and the equations have :math:`2V` in place of :math:`V`. An older scale is kept as an option (``inflow_thrust_scaled_loads`` set to ``false`` in OC Fly): it uses :math:`1/(2\pi)`, :math:`1/\pi` and :math:`\sqrt 3`, which give nearly the same average inflow, but a field away from the disk only :math:`2/\pi` as strong.

The equations for the rest of the matrices can be found in reference :cite:p:`morillo_velocity_2002`.
        
With the system in place to time-march the required states, the final induced velocity computation can take place. For the unsteady part of the loads (see `Steady Loads in Closed Form`_ for the rest) the final induced velocity contains several different blends to ensure an accurate solution can be found both above and below the rotor as well as upstream and down stream. The first blended solution, called :math:`V_{BL}`, blends together the NH solution on the disk, and the MD off the disk, i.e.,

.. math::
    V_{BL} = \frac{1}{1 + bh}V_{NH} + \frac{bh}{1 + bh}V_{MD}

    V_{BL}^* = \frac{1}{1 + bh}V_{NH}^* + \frac{bh}{1 + bh}V_{MD}^*

where

.. math::
	h = \begin{cases}
		0 & \text{if } \eta < \varepsilon \\
		\eta - \varepsilon & \text{if } \eta \geq \varepsilon
	\end{cases}

and

.. math::

	b = \begin{cases}
		20\left[1 - \frac{y^2\sin{\chi}}{1 + \eta^2}\right] & x \leq 0, |y| \leq 1 \\
		& \\
		20\left[1 - \frac{y^2\sin{\chi}}{1 + \eta^2 + 0.615(y^2 - 1)}\right] & x \leq 0, |y| > 1 \\
		& \\
		20\left[1 - \frac{(x^2 + y^2)\sin{\chi}}{1 + \eta^2}\right] & x > 0, |y| \leq 1 \\
		&\\
		20\left[1 - \frac{(x^2 + y^2)\sin{\chi}}{1 + \eta^2 + 0.615(y^2 - 1)}\right] & x > 0, |y| > 1
	\end{cases}

A value of :math:`\varepsilon = 0.01` was used in this work.

Next, the downstream solution is constructed to account for the fact that the trailed rotor wake does not immediately decay to zero in edgewise flight. Leveraging the adjoint theorem :cite:p:`fei_rigorous_2013,huang_potential-flow_2015` and the blended solution the downstream velocity and its adjoint are given by

.. math::
	:label: downstream_vel

	V_{DS}(x, y, z, t) &= V_{BL}\left(-s_0, y, z, t - \frac{\sigma\sin{\chi}}{V}\right) \\
	& + V_{BL}^*\left(+s_0, -y, z, t - \frac{\sigma\sin{\chi}}{V}\right)  \\
	& - V_{BL}^*(\sigma+s_0, -y, z, t)

.. math::
	:label: downstream_vel_adjoint

	V_{DS}^*(x, y, z, t) &= V_{BL}^*\left(-s_0, y, z, t + \frac{\sigma\sin{\chi}}{V}\right) \\
	& + V_{BL}\left(+s_0, -y, z, t + \frac{\sigma\sin{\chi}}{V}\right) \\
	& - V_{BL}(\sigma+s_0, -y, z, t)

where :math:`s_0` is the x-distance downstream where the blended solution is converged:

.. math::

	s_0 = \begin{cases}
		\sqrt{1 - y^2 - z^2} & \text{if } y^2 + z^2 < 1 \\
		0 & \text{if } y^2 + z^2 \geq 1
	\end{cases}

and :math:`\sigma` is the distance downstream to the desired point from :math:`s_0`, such that :math:`\sigma = -x - s_0`. A disturbance is carried along the wake at the mass-flow parameter :math:`V`, so it takes a time :math:`\sigma\sin\chi/V` to get there. The final velocity and its adjoint are then given by

.. math::
	:label: final_vel

	V_F = V_{BL}[1 - f(\sigma, \chi, y)] + V_{DS}[f(\sigma, \chi, y)]
	
	V_F^* = V_{BL}^*[1 - f(\sigma, \chi, y)] + V_{DS}^*[f(\sigma, \chi, y)]

where

.. math::

	f(\sigma, \chi, y) = \begin{cases}
		\frac{\sin^2{\chi}}{\sin^2{\chi} + \sigma g(\chi)} & \text{if } |y| \leq 1 \\
		\frac{\sin^2{\chi}}{\sin^2{\chi} + (\sigma + 1.5\sqrt{y^2 - 1})g(\chi)} & \text{if } |y| > 1 
	\end{cases}

and

.. math::

	g(\chi) = 1.84\cos^{1/2}{\chi} - 4.06\cos{\chi} + 11.84\cos^{3/2}{\chi}

Upstream of the downstream region, :math:`\sigma < 0`, :math:`f` is zero.


For the flow above the rotor disk, equation :eq:`final_vel` is all that is needed. Below the disk one last application of the adjoint theorem is required:

.. math::
	:label: final_dyn_vel

	V(x, y, z, t) = V_F\left(x_0, y, 0, t - \frac{s}{V}\right) + V_F^*\left(-x_0, -y, 0, t - \frac{s}{V}\right) - V_F^*(-x, -y, -z, t)

where :math:`x_0 = x + z\tan\chi` is where the free-stream line through the point meets the disk and :math:`s = z\sqrt{1 + \tan^2\chi}` is the distance along it.

Equations :eq:`downstream_vel` and :eq:`final_dyn_vel` need the states at earlier times. They are stored at every step and interpolated linearly. The mass-flow parameter of the present is used for the whole delay, so a wake that speeds up below the disk, and fast maneuvers, are approximate.

Steady Loads in Closed Form
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The series above converge slowly in skewed flow, and the blends are fits. For steady loads neither is needed, since the linear theory can be solved exactly. Mangler and Squire :cite:p:`mangler_induced_1953` obtained the velocity of a skewed disk by integrating the gradient of the same pressure terms along the streamlines, and gave the downwash on the disk for two axisymmetric loadings. Conway :cite:p:`conway_analytical_2003` gave all three components everywhere, for any harmonic of the load, as an integral along the wake of closed-form expressions. The form used here is the same solution with the integration along the wake done first, which leaves an integral over an angle, over a finite range and with no singularity at 90° of skew. The states are split into those that would hold the loads averaged over the last revolution, :math:`\bar\tau^m_n`, steady, and the rest. Equation :eq:`final_dyn_vel` gives the velocity of the rest. The velocity of the steady part follows from the potential itself, since each term with :math:`m + n` odd is also, at a height :math:`h` above the disk,

.. math::
	P^m_n(\nu)Q^m_n(i\eta)\cos(m\psi) = c^m_n \int_0^{2\pi} Q_n(w)\cos(ma)\,\mathrm{d}a, \qquad w = x\cos a + y\sin a - ih

with :math:`Q_n` the Legendre function of the second kind and :math:`c^m_n` a constant, and likewise for :math:`\sin(m\psi)`. In this form the integral of the pressure gradient along a straight streamline from far upstream, which is the velocity, is elementary:

.. math::
	:label: linear_field_above

	\boldsymbol u^m_n(x, y, h) = \frac{\bar\tau^m_n}{V}c^m_n\,\mathrm{Re}\int_0^{2\pi} \frac{(-i\cos a,\, -i\sin a,\, 1)}{\cos\chi + i\sin\chi\cos a}\,Q_n(w)\cos(ma)\,\mathrm{d}a

(:math:`V_T` in place of :math:`V` for the first term). Below the disk the velocity is the integral along the whole streamline less the part beyond the point, which by symmetry is equation :eq:`linear_field_above` at the opposite point:

.. math::
	:label: linear_field_below

	\boldsymbol v^m_n(x, y, z) = 2\,\boldsymbol u^m_n(x_0, y, 0)\big|_{w\ \mathrm{real}} - (-1)^{n+1}\boldsymbol u^m_n(-x, -y, z)

where the first term takes the principal value of :math:`Q_n`. The two were compared numerically with Conway's equations (107) to (109) for elliptic loads of the harmonics 0, 1 and 2 at 30°, 60° and 80° of skew, above and below the disk and outside its radius: they agree within 0.01%, but for a factor of the loads' scale. A unit test compares them with the formulas of Mangler and Squire on the disk, from 0 to 90° and with their strength: they agree within 0.6%, all of it from the smoothing described below. There is no blend, and no singularity in hover. Both integrals are sums over 64 equally spaced angles :math:`a_j`, with the weights that take in exactly the harmonics of the denominator that so many angles have.

The integrand of the first term peaks at :math:`a = 90°` as the skew nears 90°, and no fixed set of angles resolves it there. Its residues can be summed instead. With :math:`Q_n(w)` written as the integral of :math:`P_n(\xi)/2(w - \xi)` over :math:`\xi` from -1 to 1, those of :math:`w = \xi` are imaginary, and that at :math:`e^{ia} = 0` is a polynomial in :math:`\xi` of a degree below :math:`m < n`, which :math:`P_n` integrates to zero. Where the streamline passes the disk by, :math:`x_0^2 + y^2 > 1`, only the zero of the denominator is left:

.. math::
	:label: linear_field_residue

	2\,\boldsymbol u^m_n(x_0, y, 0)\big|_{w\ \mathrm{real}} = 4\pi\frac{\bar\tau^m_n}{V}c^m_n\,\mathrm{Re}\left[\left(\cot\chi,\, \frac{i}{\sin\chi},\, 1\right)Q_n(w)\cos(ma)\right], \qquad e^{ia} = i\tan\frac{\chi}{2}, \quad w = \frac{y}{\sin\chi} - i(z + x\cot\chi)

At a skew of 90° this is the potential flow in the plane across the far wake, and the velocity is continuous there. Where the streamline crosses the disk the sum is used.

What is left of the sums' error comes from the logarithms of :math:`Q_n` at :math:`w = \pm 1`. Outside the disk and near its plane they lie close to the real angles. :math:`Q_n(w)` jumps by :math:`\pi i P_n(w)` across a cut, which is laid from where :math:`w = \pm 1` to :math:`Z = e^{ia} = 0`. A sum over :math:`N` angles whose weights have the harmonics :math:`K^{|k|}` of :math:`1/(\cos\chi + i\sin\chi\cos a)`, :math:`K = -i\tan(\chi/2)`, up to :math:`|k| = N/2` is then off by the integral along the cut, over :math:`\ln Z`, of the rest of the integrand times

.. math::

	\frac{Z^N}{1 + Z^N}\sum_{|k| \leq N/2} K^{|k|}Z^{-k} + \sum_{k > N/2} (KZ)^k

with half of the terms at :math:`N/2` in each sum: the harmonics that the angles mistake for others, and those they leave out. It falls as :math:`Z^{N/2}` along the cut, so fifteen points of the Gauss-Laguerre rule are enough for all the terms the model takes, once the parts that are nearly singular at :math:`Z^N = -1` and :math:`KZ = 1` are integrated in closed form with the rest of the integrand held at its value at the start of the cut. For any single term of order (4, 2) the velocity is then within about 1% (RMS) wherever it is not next to nothing, at any skew and as near the plane as 0.002 radii, and over the disk much closer. The logarithms are smoothed over 0.001 radii. More smoothing makes the tip vortices leave the disk's edge faster, and changes the thrust in hover. The first term of equation :eq:`linear_field_below` is carried by the wake, and uses the average loads of the time at which the air crossed the disk or passed under its upstream edge.

The lift of the blades is a pressure jump, so it loads only the terms with :math:`m + n` odd. The mass-source terms take part through the matrices alone.

Adjoint States
^^^^^^^^^^^^^^

Equation :eq:`adjoint_system` has the opposite sign on its time derivative, so it is stable only when it is integrated backward in time :cite:p:`fei_rigorous_2013`. At every time step it is marched back over the last twelve revolutions, with the trapezoidal rule like the states, and replaces the adjoint states stored for them. The march needs a start in the future. It begins three revolutions ahead of the present, with the loads of the last revolution repeated, from the steady solution of equation :eq:`adjoint_system` for their mean. That start is exact for a steady load. For a periodic one the three revolutions let the periodic part settle. This replaces the quasi-steady approximation of Guner et al. :cite:p:`guner_approximate_2021`, which earlier versions used.

Equation :eq:`downstream_vel_adjoint` asks for states at later times. These are taken from the latest whole number of revolutions earlier that is not in the future.

In-Plane Velocity
^^^^^^^^^^^^^^^^^

The equations above give the velocity along the rotor's axis. The two in-plane components can be computed as well, from the gradient of the same MD potentials, with no new states and with compositions like :eq:`downstream_vel` and :eq:`final_dyn_vel` :cite:p:`huang_potential-flow_2015`. The radial component is what contracts the wake. In OC Fly it is used in hover, through the streamtube map below; ``inflow_in_plane`` turns it on everywhere. In forward flight it is not validated.

Streamtube Map
^^^^^^^^^^^^^^

In the linear theory the wake of a hovering rotor is a cylinder of the disk's radius, in which the velocity doubles without the wake contracting. In OC Fly the field below a hovering rotor is therefore mapped into the streamtube that the rotor's own tip vortices bound. Huang :cite:p:`huang_potential-flow_2015` introduced such a mapping, shown for a constant load in axial flow, with the radius that continuity gives for the mean of the model's velocity at each depth, :math:`\sqrt{(V_\infty + \bar v_0)/(V_\infty + \bar v_1)}`. Here the radius is that of the tip vortices instead, and continuity sets the velocity inside it. The radius of the tube :math:`R_t(z)` is the mean radius of the rotor's tip vortices at each depth. Inside the tube the axial velocity is

.. math::
	v_z(r, z) = k(z)\,\bar V\!\left(r_p(z)\frac{r}{R_t(z)}, z\right)

where :math:`\bar V` is the azimuthal mean of the model's velocity. The factor :math:`r_p` goes from 1 at the disk to the radius of the peak of the far wake's profile at 0.1 radii below it, since the part of the sheet outboard of the peak rolls up into the tip vortex. The factor :math:`k` keeps the flux through the tube equal to that through the disk:

.. math::
	k(z) = \frac{(\lambda_f + \bar v_{disk})/R_t^2(z) - \lambda_f}{\bar v_{tube}(z)}

where :math:`\bar v_{disk}` and :math:`\bar v_{tube}` are the means of the model's velocity over the disk, and of the stretched profile over the tube. Outside the tube the velocity is the model's as far outside its cylinder, less the edge's half width, and falls off as a dipole's beyond 1.6 radii; the two blend linearly between 0.9 and 1.1 of the tube's radius, so a tip vortex moves at about the mean of the jet and the still air. Above the disk the map gives way to the model's own field over 0.1 radii. The in-plane components are those of the steady loads, scaled in the same proportion as their axial velocity. Like the axial mean, they leave out what the loads change by over a revolution: with it in one part of the field only, mass would not be conserved. :math:`R_t` follows the vortices with a relaxation of 2% per step and is held between 0.5 and 1.05, and :math:`k` between 0.3 and 2.

The map has a weight, one in hover, that falls to zero between 5° and 15° of wake skew, and between 2 and 5 times the average induced velocity of axial freestream. In forward flight and in cruise as a propeller the model is as without it. With the same weight it brings in the in-plane velocity and the thrust's load factors where they are not already on, and the mean axial velocity of the other rotors at the disk, which is added to :math:`\lambda_f`.

The map does not contract the wake itself. The tube is only as narrow as the in-plane velocity has made it, which after the first blade passage is too slow against measurements.

The map is off by default in the library and on in OC Fly (``inflow_streamtube``). It can be set from D and Python.

Differences from the Published Model
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The states and their matrices, the blends, the use of the adjoint downstream of the disk and below it, the in-plane velocity and the mass flow follow Huang :cite:p:`huang_potential-flow_2015,huang_converged_2015`, who built on Peters and He :cite:p:`peters_correlation_1991`, Morillo and Peters :cite:p:`morillo_velocity_2002` and Fei :cite:p:`fei_rigorous_2013`. The differences are:

- **Steady loads.** The velocity of the loads averaged over the last revolution comes from the exact solution of the linear theory, and the finite-state model gives only that of the rest (`Steady Loads in Closed Form`_). In the published model the states carry all of the loads.
- **Start of the adjoint march.** Fei marches the adjoint states back from zero at the present, since the start cancels from equation :eq:`final_dyn_vel` when the series are complete. With the few states used here it does not cancel fully, and the march starts three revolutions ahead (`Adjoint States`_).
- **States of later times**, which equation :eq:`downstream_vel_adjoint` asks for, are taken from whole revolutions before.
- **Upward flow through the disk.** The field at a skew above 90° is the mirror image of that at :math:`180° - \chi`.
- **Wake contraction in hover** follows the rotor's own tip vortices, and the outboard part of the sheet is taken as rolled up into them (`Streamtube Map`_).
- **Several rotors.** In hover the mean axial velocity of the other rotors is part of :math:`\lambda_f`.
- **Left out.** Huang also gives a coupling of the inflow with the curvature of the wake in maneuvers, and first-order lags on :math:`V`, :math:`V_T`, the skew and the curvature. Neither is included.

Lift Model
----------

Blade loads are computed using blade element theory. The lift, drag and pitching moment of each blade element come from the coefficients of its airfoil,

.. math::

	\mathrm{d}L = \frac{1}{2}\rho U_n^2 c\, C_l(\alpha_{eff})\, \mathrm{d}r

and likewise for the drag, with :math:`c` the chord along the wind of an unswept section and :math:`\mathrm{d}r` a step along the radius.

Velocity of the Section
^^^^^^^^^^^^^^^^^^^^^^^

The wind a section meets is the velocity of the air there less that of the section itself:

.. math::

	\boldsymbol U = \boldsymbol V_\infty + \boldsymbol v - \boldsymbol\Omega\times\boldsymbol x - \boldsymbol V_b

The induced velocity :math:`\boldsymbol v` is the Biot-Savart sum over the vortex filaments (see `Velocity Induced by the Wake`_), with that of the wings and the fuselage. The inflow model does not act on the blades directly. The velocity of the blade's motion :math:`\boldsymbol V_b` comes from its flapping, lead-lag and pitching rates.

:math:`\boldsymbol U` is resolved on the quarter-chord line of the deflected blade, which a swept blade's pitch moves out of the plane of the span: :math:`u_t` is across the line, positive for rotation in still air, :math:`u_p` is normal to the line and to that direction, positive down through the disk, and :math:`u_r` is along the line, positive outward. All three are normalized by the tip speed. By the independence principle :cite:p:`jones_effects_1947` the section sees only the flow across the line, of speed

.. math::

	U_n = \Omega R\sqrt{u_t^2 + u_p^2}

which also sets its Mach number. Its Reynolds number uses the chord across the line, :math:`c\cos\Lambda`, with :math:`\Lambda` the local sweep.

The inflow angle into the blade element is computed as

.. math::

	\phi = \operatorname{atan2}(u_p, u_t)

which then allows the computation of the local angle of attack

.. math::

	\alpha = \theta - \phi

where :math:`\theta` is the angle of the section across the quarter-chord line, from the blade's pitch and its twist, built-in and elastic. The twist is that of the section along the wind of an unswept blade, so across a swept line it counts as twist over :math:`\cos\Lambda`. On an unswept blade :math:`\theta` is the sum of pitch and twist. This angle of attack is then fed into the circulation model.

A pitching section meets the air at its three-quarter chord at a different angle. This adds :math:`\Delta\alpha_q \approx c\dot\theta/(2U_n)` to the angle that sets the circulation. It does not turn the forces.

Forces
^^^^^^

The section loads are those of its airfoil at the effective angle of attack :math:`\alpha_{eff}` that the circulation model finds. The lift is normal to the wind at the quarter chord, where the bound vortex is. That wind is turned from :math:`\phi` by the angle :math:`\varepsilon` which the blade's own near wake induces there, and by the difference between two means over the chord of the velocity of the other trailed vortices: the one over the bound vorticity of a section at an angle of attack, weighted by :math:`(1 - \xi)/\sqrt{1 - \xi^2}`, and the one in :math:`\phi`, which sets the circulation. For a gust that varies linearly along the chord these are its values at the quarter and the three-quarter chord.

.. math::

	\mathrm{d}T &= \mathrm{d}L\cos(\phi + \varepsilon) - \mathrm{d}D\sin(\phi + \varepsilon)

	\mathrm{d}D_b &= \mathrm{d}L\sin(\phi + \varepsilon) + \mathrm{d}D\cos(\phi + \varepsilon)

These act across the quarter-chord line. On a swept blade they are turned into the axes of the blade, which gives a force along the span as well. Two options add drag: the skin friction of the flow along the span, and the drag of the shank between the hub and the first section.

Unsteady Lift
^^^^^^^^^^^^^

The lift responds to a change of the flow with a lag, since the shed wake it leaves opposes the change. This *circulatory* part comes from the shed filaments themselves, so the airfoil coefficients are used as they are in steady flow; an indicial model in addition would count it twice.

The *noncirculatory* lift is modelled only for the vortices that pass a blade. The velocity of the trailed filaments is taken at several points along the chord, four by default, and averaged with the weights of thin-airfoil theory :cite:p:`von_karman_airfoil_1938`, with :math:`\xi` from -1 at the leading edge to 1 at the trailing edge:

.. math::

	\bar w = \frac{1}{\pi}\int_{-1}^{1} w(\xi)\sqrt{\frac{1 + \xi}{1 - \xi}}\,\mathrm{d}\xi, \qquad
	M = \frac{1}{\pi}\int_{-1}^{1} w(\xi)\sqrt{1 - \xi^2}\,\mathrm{d}\xi

:math:`\bar w` sets the circulation, and

.. math::

	\Delta C_l = \frac{2\pi b}{(\Omega R u_t)^2}\frac{\mathrm{d}M}{\mathrm{d}t}

with :math:`b = \frac{1}{2}c\cos\Lambda` is added to the lift but not to the circulation. It is left out where :math:`u_t < 0.1`. The apparent mass of the blade's own motion is not modelled, nor is dynamic stall.

Airfoil Coefficients
^^^^^^^^^^^^^^^^^^^^

The coefficients of a section come from one of these models:

- thin airfoil theory, :math:`C_l = 2\pi(\alpha - \alpha_0)` without drag;
- AERODAS :cite:p:`spera_models_2008`, fitted to a polar;
- C81 tables of angle of attack and Mach number;
- NeuralFoil :cite:p:`sharpe_neuralfoil_2025`, a neural network trained on XFOIL :cite:p:`drela_xfoil_1989`, tabulated once over angle of attack and Reynolds number and extended past stall by the method of Viterna and Corrigan :cite:p:`viterna_fixed_1982`.

C81 tables contain the effects of compressibility. For the others, corrections can be added: the Prandtl-Glauert factor :cite:p:`glauert_effect_1928` on the lift, and a rise of the drag past a drag-divergence Mach number,

.. math::

	\Delta C_d = k_{dd}\left(M - \Delta M_{tip} - M_{dd}\right)^3, \qquad M_{dd} = M_{dd_0} - k_\alpha|\alpha - \alpha_0|

where :math:`\Delta M_{tip}` is the relief the flow gets near the tip. The relief acts on the drag only, of C81 tables too. The constants are fitted to rotor profile power :cite:p:`carpenter_lift_1958,harris_rotor_2008`. The README describes these options.

Circulation Model
-----------------
To compute the bound circulation on the blade the Weissinger-L model :cite:p:`weissinger_lift_1947` is used with extensions provided by Wickenheiser and Garcia :cite:p:`wickenheiser_aerodynamic_2007`. The Weissinger-L model treats a tapered and swept blade as a lifting line with a known angle of attack at each blade section. The extensions provided by Wickenheiser and Garcia allow for arbitrarily curved blade planforms. Two changes adapt it to a rotor: the trailers behind the blade end after a set angle of rotation, where the vortex filaments of the wake take over, and the lift of each section is that of its airfoil rather than :math:`2\pi\alpha`.

Near Wake
^^^^^^^^^

The blade is divided into :math:`N` collocation points with a cosine spacing such that:

.. math::

	\phi_\nu &= \frac{\nu\pi}{N + 1}

	y_\nu &= \cos(\phi_\nu)

where :math:`\nu = 1,...,N` and :math:`-1 < y < 1` from the root to the tip, neither of which has a point. The local angle of attack at the blade is then related to the normalized circulation strength :math:`G` and blade geometry through the following integral:

.. math::
	:label: circ_int

	\alpha(\phi_\nu) = \frac{1}{2\pi}\int_0^\pi \frac{G'(\phi)}{\cos(\phi) - \cos(\phi_\nu)}\mathrm{d}\phi - \frac{1}{4\pi}\int_0^\pi P(\phi_\nu, \phi) G'(\phi)\mathrm{d}\phi + \frac{A_\nu^2}{4\pi}\int_0^\pi R(\phi_\nu, \phi) G(\phi)\sin(\phi)\mathrm{d}\phi

with the circulation normalized by the length of the blade :math:`l_b = R - R_c`, from its root at :math:`R_c` to the tip,

.. math::

	G = \frac{\Gamma}{\frac{1}{2}l_b U_n}, \qquad A_\nu = \frac{l_b}{2c(\phi_\nu)}

:math:`G'` is the derivative of the circulation strength of the bound vortex. It has the form:

.. math::
	:label: circ_der

	G'(\phi) &= \sum_{n=1}^N G_n h_n(\phi)

	G(\phi) &= \sum_{n=1}^N G_n f_n(\phi)

where

.. math::

	h_n(\phi) &= \frac{2}{1 + N}\sum_{k=1}^N k\sin(k\phi_n)\cos(k\phi)

	f_n(\phi) &= \frac{2}{1 + N}\sum_{k=1}^N \sin(k\phi_n)\sin(k\phi)


The functions :math:`P` and :math:`R` are functions of the blade geometry. With

.. math::

	d &= \xi(\phi_\nu) - \xi(\phi) + \tfrac{1}{2}

	y &= \cos(\phi_\nu) - \cos(\phi)

they are

.. math::

	P(\phi_\nu, \phi) &= \frac{1}{y}\left[\frac{d}{\sqrt{d^2 + A_\nu^2 y^2}} - 1 + \frac{L - d}{\sqrt{(L - d)^2 + A_\nu^2 y^2}} - 1\right]

	R(\phi_\nu, \phi) &= \frac{d - \xi'(\phi)\,y}{\left(d^2 + A_\nu^2 y^2\right)^{3/2}}

where :math:`\xi(\phi) = x(\phi)/c(\phi_\nu)` is the position of the blade quarter chord line, positive aft, normalized by the chord at the collocation station :math:`\phi_\nu` and :math:`\xi'(\phi)` is its derivative with respect to :math:`\cos(\phi)`.

:math:`L` is the length of the trailer that leaves the blade at :math:`\phi`, in the same chords. It is the arc that point sweeps in the near-wake angle :math:`\Delta\psi_{nw}`, and at least one chord:

.. math::

	L(\phi) = \max\left(1, \frac{r(\phi)\Delta\psi_{nw}}{c(\phi_\nu)}\right)

The angle is 40° by default, rounded to whole groups of eight elements of the wake. With :math:`L \to \infty` the last two terms of :math:`P` vanish and the model is that of a fixed wing.

A system of equations can be assembled by plugging in equation :eq:`circ_der` into equation :eq:`circ_int`. The first integral can be solved analytically, and the other two are computed with the midpoint rule at :math:`M = 2(N + 1)` points, which keeps them clear of the collocation points:

.. math::

	\phi_\mu = \frac{\left(\mu + \frac{1}{2}\right)\pi}{M}, \qquad \mu = 0,...,M - 1

This results in a coefficient matrix :math:`\boldsymbol A`:

.. math::

	\begin{split}
		A_{\nu n} =& \frac{1}{1 + N} \sum_{k=1}^N \frac{k\sin(k\phi_n)\sin(k\phi_\nu)}{\sin(\phi_\nu)}
		- \frac{1}{4M}\sum_{\mu=0}^{M-1}P(\phi_\nu, \phi_\mu)h_n(\phi_\mu) \\
		&+ \frac{A_\nu^2}{4M}\sum_{\mu=0}^{M-1} R(\phi_\nu, \phi_\mu) f_n(\phi_\mu)\sin(\phi_\mu)
	\end{split}

The angle :math:`\varepsilon` that turns the lift is the one induced at the quarter chord, by the trailers alone:

.. math::

	\varepsilon_\nu = \sum_{n=1}^N B_{\nu n}G_n, \qquad
	B_{\nu n} = \frac{1}{2(1 + N)} \sum_{k=1}^N \frac{k\sin(k\phi_n)\sin(k\phi_\nu)}{\sin(\phi_\nu)}
		- \frac{1}{4M}\sum_{\mu=0}^{M-1}\frac{h_n(\phi_\mu)}{y}\left[\frac{L}{\sqrt{L^2 + A_\nu^2 y^2}} - 1\right]

The velocity a swept bound vortex induces on itself is left out here, and so is the distance :math:`\xi(\phi_\mu) - \xi(\phi_\nu)` of the trailers' starts from the station.

Coupling to the Airfoils
^^^^^^^^^^^^^^^^^^^^^^^^

For thin airfoils of zero camber the circulation would follow from :math:`\boldsymbol\alpha = \boldsymbol A\boldsymbol G`. In general it must agree with the lift that the airfoil has at the effective angle of attack,

.. math::
	:label: kutta_joukowski

	\frac{2\Gamma}{U_n c\cos\Lambda} = C_l(\alpha_{eff})

while the near wake sets that angle:

.. math::
	:label: near_wake_coupled

	\sum_{n=1}^N A_{\nu n}\frac{\Gamma_n}{\frac{1}{2}l_b U_{n,\nu}} = \left[\alpha + \Delta\alpha_q - \alpha_{eff} + \frac{C_l(\alpha_{eff})}{2\pi}\right]_\nu

where :math:`U_{n,\nu}` is the speed across the line at the collocation point, since on a rotor it differs from section to section. The same speed divides the circulations in :math:`\varepsilon_\nu`. For :math:`C_l = 2\pi\alpha_{eff}` this is the linear system again. The two equations are solved together at every blade and time step with Newton's method, starting from the last step's solution. Past stall, where the lift falls with the angle, there can be several solutions or none that the iteration reaches. The solver then starts again from the lift of the sections without their near wake. If that fails too, it holds the difference between the lift of separated sections and the linear lift at the value it has there, a few sections at a time. Sections slower than 0.1% of the tip speed carry no circulation. If no solution is found the step stops with an error.

The circulation sets the strength of the trailed and shed filaments, as described in `Wake Model`_.

Vortex Core Model
-----------------

The vortex core model used in this work is based on the model developed by Ramasamy and Leishman :cite:p:`ramasamy_reynolds_2007`. This is a semi-empirical model that takes into account the stretching a vortex filament undergoes as it evolves in time. As presented by Ramasamy and Leishman, it takes the following form

.. math::
	:label: core_growth

	r_c = \sqrt{r_0^2 + 4\alpha_L \nu \delta \int_{\zeta_0}^{\zeta} \frac{1}{\Omega(1 + \varepsilon)}\mathrm{d}\zeta}

where :math:`r_0` is the initial core radius, :math:`\zeta` is the wake age in radians of rotation, :math:`\alpha_L` is Lamb's constant (:math:`\alpha_L = 1.25643`), :math:`\nu` is the kinematic viscosity, and :math:`\varepsilon` is the filament strain:

.. math::

	\varepsilon = \frac{\Delta l}{l}

taken over each time step. Trailed filaments grow in this way. The core of a shed filament stays as it was released. Where a filament carries a part of the rolling-up sheet (see `Wake Model`_), :math:`\Gamma_v` is its own circulation and :math:`r_0^2` includes the square of the rms radius that part has spread to.

The parameter :math:`\delta` is the ratio of apparent viscosity to actual viscosity. This accounts for core growth due to turbulent eddies present in the vortex core. Squire :cite:p:`squire_growth_1965` assumed that the eddy viscosity is only function of the kinematic viscosity and vortex circulation yielding the following expression for :math:`\delta`

.. math::

	\delta = 1 + a_1\frac{|\Gamma_v|}{\nu} = 1 + a_1 Re_v

The constant :math:`a_1` is another empirical parameter that depends on the way eddy viscosity varies radially in the vortex core. Estimates of it from measurements cover a broad range, from :math:`5\times 10^{-5}` to :math:`4\times 10^{-4}`. The default is the value Ramasamy and Leishman fitted, :math:`a_1 = 6.5\times 10^{-5}` :cite:p:`ramasamy_reynolds_2007`; an earlier fit of theirs gave :math:`6\times 10^{-5}` :cite:p:`ramasamy_generalized_2006`.

To avoid integrating the strain integral over the wake age every timestep, the integral is transformed into an ODE that can be time-marched. The integral is assigned a variable :math:`\eta` and the wake age derivative is taken:

.. math::
	:label: core_der_wake_age

	\eta &= \int_{\zeta_0}^{\zeta} \frac{1}{\Omega(1 + \varepsilon)}\mathrm{d}\zeta

	\frac{\mathrm{d}\eta}{\mathrm{d}\zeta} &= \frac{1}{\Omega(1 + \varepsilon)}

To make it a time derivative instead of a wake age derivative the following is used:

.. math::

	\frac{\mathrm{d}\eta}{\mathrm{d}t} = \frac{\mathrm{d}\eta}{\mathrm{d}\zeta}\frac{\mathrm{d}\zeta}{\mathrm{d}t}

The change of wake age in time is just the rotor speed :math:`\Omega` and we can plug in equation :eq:`core_der_wake_age` to yield:

.. math::

	\frac{\mathrm{d}\eta}{\mathrm{d}t} = \frac{1}{(1 + \varepsilon)}

This ODE can now be time-marched, solving for :math:`\eta`, which reduces the cost of computing core growth.

Wake Model
----------

.. _wake_components:

.. figure:: wake_components.png

	The tip vortex and the shed wake of a single blade. The outboard sheet that rolls up into the tip vortex and the inboard trailers are not shown

The wake of a blade is made of straight vortex segments and has three parts: the sheet trailed outboard of the peak of the bound circulation, which rolls up into the tip vortex; the sheet trailed inboard of it; and the shed wake, left behind when the circulation changes. :numref:`wake_components` shows the tip vortex and the shed wake of one blade.

Trailed Wake
^^^^^^^^^^^^

Let :math:`\Gamma_p` be the circulation of largest magnitude on the blade, with its sign, and :math:`r_p` its radius. A new point is added to every trailed filament at each time step, on the quarter-chord line of the blade as it is deflected.

*Outboard sheet.* The circulation between :math:`r_p` and the tip is divided among a few filaments, four by default, of equal circulation. The sheet they stand for winds up over about a revolution. That motion is computed once for each release, in two dimensions, in the plane of the blade's span and the rotor's shaft. The sheet is cut into 64 particles, which move under their own velocity, smoothed at close range as in Krasny's computations of a wing's sheet :cite:p:`krasny_computation_1987`,

.. math::
	\boldsymbol v(\boldsymbol x_i) = \sum_{j} \frac{\gamma_j}{2\pi}\frac{\hat{\boldsymbol k}\times(\boldsymbol x_i - \boldsymbol x_j)}{|\boldsymbol x_i - \boldsymbol x_j|^2 + r_0^2}

for two revolutions or the length of the wake, whichever is shorter. The path of the center of each filament's particles is added to the filament's motion, and their rms distance from the center enters its core. Nothing in this is fitted. The curvature of the wake, its stretching and the other vortices are left out.

*Reversed tip.* On the advancing side the tip can carry a circulation of the opposite sign. If it exceeds 2% of :math:`\Gamma_p`, the sheet between the peak and that extreme is divided among the four filaments, which then carry more than :math:`\Gamma_p`, and a fifth carries the rest, of the opposite sign. Otherwise the fifth has no circulation.

*Inboard sheet.* The span from the root to :math:`r_p` is divided into bins of equal width, one by default. Each has a filament with the change of circulation across the bin, released at its centroid. Together they carry :math:`-\Gamma_p`, so the circulation a blade trails sums to zero.

Shed Wake
^^^^^^^^^

At set intervals a filament along the span is shed. Its circulation is the difference between the bound circulation at the previous release and now, which conserves the total circulation. The shed wake gives the lag of the lift in unsteady flow. For that its core must be small: the default is 0.25 chords, with which the lift of a section follows Theodorsen's function :cite:p:`theodorsen_general_1935` closely up to the frequencies of blade-vortex interaction. Shed filaments are kept for part of a revolution.

Motion of the Wake
^^^^^^^^^^^^^^^^^^

All the elements of the wake, trailed and shed, move with the velocity

.. math::
	:label: wake_convect

	\boldsymbol{\dot x} = \boldsymbol V_\infty + \sum_{j = 1}^{N_R} \boldsymbol V_j(\boldsymbol x) + \sum_{w = 1}^{N_W} \boldsymbol V_w(\boldsymbol x) + \boldsymbol V_f(\boldsymbol x)

where :math:`\boldsymbol V_j` is the velocity of the inflow model of rotor :math:`j`, :math:`\boldsymbol V_w` that of wing :math:`w`, and :math:`\boldsymbol V_f` that of the fuselage. The filaments do not move each other, apart from the roll-up above. The equation is time-marched with the forward Euler method, as Greenwood et al. :cite:p:`greenwood_semiempirical_2015` did for the tip vortices of a maneuvering helicopter. This is the same basic concept behind Beddoes' wake model :cite:p:`beddoes_wake_1985`, but using a dynamic inflow model to solve for the velocity induced by a nonuniformly loaded actuator disk in place of an empirical inflow model.

An option, the hybrid wake, moves the trailed wake of the second rotor with the Biot-Savart velocity of the first rotor's trailed filaments in place of the first rotor's inflow model.

Velocity Induced by the Wake
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The velocity a filament induces on a blade, a wing or the fuselage follows from the Biot-Savart law with a finite vortex core. A segment from :math:`\boldsymbol a` to :math:`\boldsymbol b` with circulation :math:`\Gamma` and midpoint :math:`\boldsymbol m` contributes, at a distance :math:`\boldsymbol d = \boldsymbol x - \boldsymbol m`,

.. math::
	:label: biot_savart

	\boldsymbol v(\boldsymbol x) = \frac{\Gamma}{4\pi}\frac{\left\langle(\boldsymbol b - \boldsymbol a)\times\boldsymbol d\right\rangle}{\left(\left\langle|\boldsymbol d|^2\right\rangle + \langle r_c\rangle^2\right)^{3/2}}

where :math:`\langle\,\rangle` is the average over the segment and its two neighbors along the filament, which smooths the velocity close to it. Near a long straight vortex the velocity is :math:`\Gamma h/[2\pi(h^2 + r_c^2)]` at a distance :math:`h`, the core model of Scully :cite:p:`scully_computation_1975`.

A blade takes the velocity of all the filaments of all the rotors and of the other blades' bound vortices, except for its own trailed filaments younger than the near-wake angle, which are part of the circulation solution (see `Circulation Model`_). To save time, trailed elements farther than six chords from the point act with the filaments of the outboard sheet lumped at their center.

Wings
-----

A wing is a vortex lattice, with the chordwise stations of Lan :cite:p:`lan_quasi-vortex-lattice_1974`, solved at each step in the flow of the rotors' filaments, the other wings, the fuselage and the freestream. The left and right halves are solved together, as the sum of a symmetric and an antisymmetric circulation; for the latter, which has no downwash at the center of the wing, the equations there are that the circulation is zero. Its trailing legs are straight and end two spans behind it: a wing leaves no wake that moves. It acts on the blades, the rotors' wakes, the other wings and the fuselage, but not on the inflow models' loads or mass flow.

Fuselage
--------

A fuselage is a closed surface of flat panels, each with a source of constant strength :cite:p:`hess_calculation_1967`. The strengths :math:`\sigma` make the velocity normal to the surface zero at the center of each panel:

.. math::
	\sum_j A_{ij}\sigma_j = -\left(\boldsymbol V_\infty + \boldsymbol v\right)\cdot\hat{\boldsymbol n}_i

where :math:`A_{ij}` is the normal velocity panel :math:`j` induces at panel :math:`i`, and :math:`\boldsymbol v` is the velocity of the rotors' filaments and the wings. The matrix is inverted once. The library solves for the strengths at every step by default; OC Fly does so every 5° of rotation, and at every step once it saves results. The panels act on the blades, the wake and the wings from the next step on. They do not act on the inflow models.

The pressure on the surface comes from the unsteady Bernoulli equation. With :math:`\boldsymbol u` the total velocity,

.. math::
	\frac{p - p_\infty}{\rho} = \frac{V_\infty^2 - |\boldsymbol u|^2}{2} + \frac{p_r}{\rho} + \boldsymbol V_\infty\cdot\boldsymbol v - \frac{\partial\phi_f}{\partial t}

where :math:`\boldsymbol v` is the velocity of the rotors' blades and wake, :math:`\phi_f` is the potential of the panels and :math:`p_r` is the pressure field of the forces :math:`\boldsymbol F_k` that the blade elements exert on the air, each at :math:`\boldsymbol d_k` from the panel:

.. math::
	p_r = \sum_k \frac{\boldsymbol F_k\cdot\boldsymbol d_k}{4\pi|\boldsymbol d_k|^3}

The potential of the wake is not used, as the shed wake is kept for only part of a revolution. The velocity of a wing is in :math:`\boldsymbol u` but not in :math:`\boldsymbol v`: its lattice does not move, so in steady flow the pressure field of its lift is :math:`-\rho\boldsymbol V_\infty\cdot\boldsymbol v_w`, with :math:`\boldsymbol v_w` its velocity, and the two cancel. The pressure of a change of the wing's lift is left out, as the lattice sheds no vorticity. Boundary layers, separation and the thickness of the blades are not modelled.

References
==========

.. bibliography::
   :style: aiaa
