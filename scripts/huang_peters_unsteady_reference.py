#!/usr/bin/env python3
"""Reference values for the unsteady-field unit tests of the Huang-Peters model.

The tests at the end of source/opencopter/inflow/huangpeters/system.d compare the
model's induced velocity, for loads that vary in time in axial flow, with the
tables `turning`, `switched_on` and `expected`. This script computes those
values without the model's states, adjoint or time delays. It takes the
pressure field of the loads and integrates the linear momentum equation along
the streamlines:

    dv/dt + V dv/dz = -grad P,   so   v(x, t) = -int_0^inf grad P(x - V s e_z, t - s) ds,

in the model's units (lengths in radii, velocities in tip speeds, time in radians
of rotor rotation; z positive below the disk, along the flow).

The pressure field is the model's own (Peters and He; Morillo and Peters):

    P = -sum tau_n^m(t) Pbar_n^m(nu) Qbar_n^m(i eta) (cos m psi, sin m psi),

with Pbar_n^m the normalised associated Legendre function of the first kind,
P_n^m/sqrt((n + m)!/((2n + 1)(n - m)!)), without the Condon-Shortley phase,
Qbar_n^m(i eta) = Q_n^m(i eta)/Q_n^m(i 0) and nu, eta, psi the model's
ellipsoidal coordinates (to_eliptical in huangpeters/package.d: nu >= 0 above
the disk, and on it). The disk carries the jump of P across it as a force on
the fluid, so the delta function of dP/dz at the disk is left out of the
integral (the actuator disk: the velocity is continuous through it, and
doubles far below). The loads, points and times are those of the tests,
including the switched-on load's 143 steps of pi/90 (lround(5/h)), which stop
just short of the time the fluid at the fourth point crossed the disk.

What it shows:

- The hover table `expected` is reproduced to about 2e-5 of its values.
- The tables `turning` and `switched_on` differ from this script's values by
  constant factors per mode, the same in both tables, at every point and
  component: (m, n) = (0, 1) x1.0000, (1, 2) x0.99897, (2, 3) x0.99838,
  (1, 3) x1.0500. With those factors, and T = 5 rad for `switched_on`
  (without the disk crossing at the fourth point, which T = 5 just reaches),
  they agree to about 5e-5. As printed here, with no factors and the 143
  steps the test runs, each component is within 1-7% of the table's value,
  except the weak v_x at the last point of `switched_on` (-0.30 in the table,
  -0.36 here). Where the factors come from is not known: they are not in the
  model's normalisation (the self-checks below). The tests' tolerances are far
  wider than these differences.

Self-checks, which support the normalisation used here:

- Pbar against the model's polynomial coefficients (legendre_polynomial_factor
  in system.d), and the Chebyshev series of Qbar against mpmath (both below).
- In the model, a steady load in axial flow gives states a_n^m = tau_n^m/V
  exactly for all four modes, so its velocity above the disk is -P/V
  (checked in the model, not here).
- The steady in-plane velocities of the switched-on loads at the five points
  equal the model's (below; values from the model's steady solution).

Requires numpy, scipy and mpmath (pip install numpy scipy mpmath). Run with no
arguments; it prints each table, its difference from the one in system.d, and
the self-checks, in a few seconds.
"""

import math

import mpmath as mp
import numpy as np
from numpy.polynomial import chebyshev, legendre

# The loads of load_modes in system.d: (m, n, amplitude).
MODES = [(0, 1, 1.0), (1, 2, 0.5), (2, 3, 0.5), (1, 3, 0.25)]

# unsteady_points in system.d, in radii, z positive below the disk.
POINTS = [
    (0.5, 0.3, -0.2),
    (0.5, 0.3, 0.05),
    (0.5, 0.3, 0.15),
    (-0.2, 0.6, 0.3),
    (-0.1, -0.4, 0.5),
]


def pbar(m, n, nu):
    """Normalised Pbar_n^m(nu) = (1 - nu^2)^(m/2) d^m P_n/dnu^m / rho."""
    c = np.zeros(n + 1)
    c[n] = 1.0
    d = legendre.legder(c, m) if m > 0 else c
    rho = math.sqrt(math.factorial(n + m)/((2*n + 1)*math.factorial(n - m)))
    return (1.0 - nu*nu)**(0.5*m)*legendre.legval(nu, d)/rho


class QBar:
    """Qbar_n^m(i eta) = Q_n^m(i eta)/Q_n^m(i 0), from mpmath's legenq (type 3),
    held as a Chebyshev series in u = arctan(eta) over [0, pi/2]: it is analytic
    there, including eta -> infinity, where it vanishes like eta^-(n + 1)."""

    def __init__(self, m, n, degree=90):
        mp.mp.dps = 30
        self.m, self.n = m, n
        self.q0 = mp.legenq(n, m, 1j*mp.mpf("1e-40"), type=3)
        self.series = chebyshev.Chebyshev.interpolate(
            lambda x: np.array([self.exact_u(0.25*math.pi*(xi + 1.0)) for xi in np.atleast_1d(x)]),
            degree,
        )

    def exact_u(self, u):
        if u >= 0.5*math.pi - 1.0e-15:
            return 0.0
        return self.exact(math.tan(u))

    def exact(self, eta):
        q = mp.legenq(self.n, self.m, 1j*mp.mpf(eta) + 1j*mp.mpf("1e-40"), type=3)/self.q0
        assert abs(mp.im(q)) < 1.0e-20*max(1.0, abs(mp.re(q)))
        return float(mp.re(q))

    def __call__(self, eta):
        u = np.arctan(eta)
        return self.series(4.0*u/math.pi - 1.0)


QBARS = {(m, n): QBar(m, n) for m, n, _ in MODES}


def check_qbar():
    """The Chebyshev series against mpmath at points between the nodes."""
    worst = 0.0
    for q in QBARS.values():
        for eta in [0.0, 0.013, 0.17, 0.5, 0.93, 2.7, 11.0, 140.0]:
            worst = max(worst, abs(q(eta) - q.exact(eta)))
    assert worst < 1.0e-12, worst
    return worst


def ellipsoidal(x, y, z):
    """nu, eta and psi as to_eliptical and azimuth_cos_sin take them, for arrays."""
    S = x*x + y*y + z*z
    a = 1.0 - S
    t = np.sqrt(a*a + 4.0*z*z)
    sign = np.where(z > 0.0, 1.0, -1.0)
    nu = np.clip(-sign*np.sqrt(np.maximum(0.5*(a + t), 0.0)), -1.0, 1.0)
    eta = np.sqrt(np.maximum(0.5*(t - a), 0.0))
    return nu, eta, np.arctan2(y, x)


def pressure(loads, x, y, z):
    """The complex pressure amplitude at arrays of points; loads is a list of
    (m, n, tau_c, tau_s)."""
    x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
    nu, eta, psi = ellipsoidal(x, y, z)
    p = np.zeros(x.shape, complex)
    for m, n, tau_c, tau_s in loads:
        shape = pbar(m, n, nu)*QBARS[(m, n)](eta)
        p -= shape*(tau_c*np.cos(m*psi) + tau_s*np.sin(m*psi))
    return p


def pressure_gradient_xy(loads, x, y, z, h=1.0e-6):
    gx = (pressure(loads, x + h, y, z) - pressure(loads, x - h, y, z))/(2.0*h)
    gy = (pressure(loads, x, y + h, z) - pressure(loads, x, y - h, z))/(2.0*h)
    return gx, gy


def disk_jump(loads, x, y):
    """P just below the disk less P just above it: the disk's load, which it
    puts on the fluid as a force."""
    return complex(pressure(loads, x, y, 1.0e-13) - pressure(loads, x, y, -1.0e-13))


# How far upstream the integrals go, in radii. The pressure falls off like the
# inverse square of the distance, its gradient faster.
UPSTREAM = 400.0
GAUSS = np.polynomial.legendre.leggauss(24)


def pieces(s_from, s_to, V, w):
    """Edges of the pieces of [s_from, s_to]: 0.01 radii long at s_from, then
    a quarter longer each, and never over half a period."""
    edges = [s_from]
    length = 0.01/V
    cap = math.pi/w if w > 0.0 else np.inf
    while edges[-1] < s_to:
        edges.append(min(edges[-1] + min(length, cap), s_to))
        length *= 1.25
    return np.array(edges)


def integrate(f, edges, w=0.0):
    """int f(s) exp(-i w s) ds over the pieces, f taking an array of s."""
    x, g = GAUSS
    a, b = edges[:-1, None], edges[1:, None]
    s = 0.5*(b - a)*x[None, :] + 0.5*(a + b)
    values = f(s.ravel()).reshape(s.shape)*np.exp(-1j*w*s)
    return complex(np.sum(0.5*(b - a)*g[None, :]*values))


def streamline_integral(f, point, V, w, s_end=None):
    """int_0^s_end f(s) exp(-i w s) ds along the streamline upstream of the
    point (to UPSTREAM radii if s_end is None), split where it crosses the disk."""
    z = point[2]
    s_disk = z/V if z > 0.0 else 0.0
    s_end = s_disk + UPSTREAM/V if s_end is None else s_end
    total = 0.0j
    if 0.0 < s_disk < s_end:
        # Fine at both ends of the stretch below the disk.
        half = 0.5*s_disk
        total += integrate(f, pieces(0.0, half, V, w), w)
        total += integrate(f, (s_disk - pieces(0.0, half, V, w))[::-1], w)
        total += integrate(f, pieces(s_disk, s_end, V, w), w)
    else:
        total += integrate(f, pieces(0.0, s_end, V, w), w)
    return total


def harmonic_response(loads, point, V, w):
    """Complex amplitude of v = Re(v_hat exp(i w t)) for loads Re(tau exp(i w t))."""
    x, y, z = point
    along = lambda s: (x, y, z - V*s)
    v = []
    for k in range(2):
        v.append(-streamline_integral(lambda s, k=k: pressure_gradient_xy(loads, *along(s))[k], point, V, w))
    # The axial component by parts, which takes the jump at the disk out:
    # -int dP/dz exp(-i w s) ds = (1/V)(-P(x) + i w int P exp(-i w s) ds + J exp(-i w s_disk)).
    vz = -complex(pressure(loads, x, y, z)) + 1j*w*streamline_integral(lambda s: pressure(loads, *along(s)), point, V, w)
    if z > 0.0:
        vz += disk_jump(loads, x, y)*np.exp(-1j*w*z/V)
    v.append(vz/V)
    return v


def step_response(loads, point, V, T):
    """v for loads switched on T ago and held."""
    x, y, z = point
    along = lambda s: (x, y, z - V*s)
    v = []
    for k in range(2):
        v.append(-streamline_integral(lambda s, k=k: pressure_gradient_xy(loads, *along(s))[k], point, V, 0.0, T))
    vz = complex(pressure(loads, *along(T)) - pressure(loads, x, y, z))
    if z > 0.0 and z/V < T:
        vz += disk_jump(loads, x, y)
    v.append(vz/V)
    return [c.real for c in v]


# The tables in system.d, as they stand.
TABLE_TURNING = [
    [0.383, 0.2762, -1.3498, 1.1881, -0.9845, -3.9439],
    [-0.4111, -0.3205, 0.9809, 3.9705, -4.7318, -5.5314],
    [-0.0833, 1.2458, 6.4867, -1.5577, -3.5837, 0.4294],
    [1.0709, -3.2822, -4.5794, -0.0638, -1.6595, -3.3464],
    [-3.4173, -1.5014, -2.6754, 3.7264, -0.6049, -3.8778],
]
TABLE_SWITCHED_ON = [
    [-1.9105, -3.1749, 14.7675],
    [-0.9453, -3.5276, 28.2358],
    [-1.3473, -1.0657, 26.9405],
    [-3.6657, 8.1443, 2.7567],
    [-0.3006, -4.8751, 5.6631],
]
TABLE_HOVER = [
    [3.06514, -3.86247],
    [5.6123, -6.53234],
    [5.99742, -8.00161],
    [5.02854, -9.68512],
    [1.49202, -12.85276],
]

# The model's steady in-plane velocity [v_x, v_y] at the points, for the
# switched-on loads held (tau_c = A, tau_s = A/2) at V = 0.06, from its steady
# solution (hold_steady_solution, in_plane_inflow_at_impl).
MODEL_STEADY_IN_PLANE = [
    [-4.753260, -5.961667],
    [-5.344457, -8.749286],
    [-6.247226, -7.736556],
    [9.960776, -7.023705],
    [8.888117, 5.606309],
]

STEP = math.pi/90.0  # h in the tests
SPEED = 0.06         # V of the turning and switched-on tests


def model_pbar(m, k, nu):
    """Pbar from the model's coefficients (legendre_polynomial_factor)."""
    def falling(x, n):
        p = 1.0
        for i in range(n):
            p *= x - i
        return p
    rho = math.sqrt(math.factorial(k + m)/((2*k + 1)*math.factorial(k - m)))
    poly = sum((math.factorial(j)/math.factorial(j - m))*(falling(k, j)/math.factorial(j))
               *(falling(0.5*(k + j - 1), k)/math.factorial(k))*nu**(j - m) for j in range(m, k + 1))
    return 2.0**k/rho*(1.0 - nu*nu)**(0.5*m)*poly


def show(name, rows, table, layout):
    print(f"\n{name} ({layout}): this script, then the table in system.d less this script")
    for row, ref in zip(rows, table):
        print("  [" + ", ".join(f"{c:9.5f}" for c in row) + "]   diff [" + ", ".join(f"{t - c:8.5f}" for c, t in zip(row, ref)) + "]")


def main():
    print(f"Qbar series against mpmath: largest error {check_qbar():.1e}")
    worst = max(abs(model_pbar(m, n, nu) - pbar(m, n, nu))
                for m, n, _ in MODES for nu in (-0.9, -0.3, 0.0, 0.2, 0.7, 0.99))
    print(f"Pbar against the model's coefficients: largest difference {worst:.1e}")

    on = [(m, n, a, 0.0 if m == 0 else 0.5*a) for m, n, a in MODES]
    worst = 0.0
    for p, ref in zip(POINTS, MODEL_STEADY_IN_PLANE):
        steady = [-streamline_integral(lambda s, k=k: pressure_gradient_xy(on, p[0], p[1], p[2] - SPEED*s)[k], p, SPEED, 0.0).real
                  for k in range(2)]
        worst = max(worst, max(abs(a - b) for a, b in zip(steady, ref)))
    print(f"Steady in-plane velocity against the model's: largest difference {worst:.1e}")

    # cos(m psi - t): tau_c = A cos t, tau_s = A sin t = Re(-i A exp(i t)).
    turning = [(m, n, a, 0.0 if m == 0 else -1j*a) for m, n, a in MODES]
    rows = [[c for vk in harmonic_response(turning, p, SPEED, 1.0) for c in (vk.real, vk.imag)] for p in POINTS]
    show("turning", rows, TABLE_TURNING, "Re v_x, Im v_x, Re v_y, Im v_y, Re v_z, Im v_z")

    # Switched on lround(5/h) steps ago: tau_c = A, tau_s = A/2.
    T = round(5.0/STEP)*STEP
    rows = [step_response(on, p, SPEED, T) for p in POINTS]
    show(f"switched_on, T = {T:.4f}", rows, TABLE_SWITCHED_ON, "v_x, v_y, v_z")

    # Hover: the thrust's variation, per unit of tau_1^0, convected at V = 0.1.
    thrust = [(0, 1, 1.0, 0.0)]
    rows = []
    for p in POINTS:
        vz = harmonic_response(thrust, p, 0.1, 0.25)[2]
        rows.append([vz.real, vz.imag])
    show("expected (hover)", rows, TABLE_HOVER, "Re v_z, Im v_z")


if __name__ == "__main__":
    main()
