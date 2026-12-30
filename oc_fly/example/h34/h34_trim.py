#!/usr/bin/env python3
"""H-34 rotor at high advance ratio, trimmed to zero flapping as in the test.

The H-34 points (NASA TN D-4632, as reduced in NASA/CR-2008-215370 App. 11.6)
were trimmed with cyclic to zero once-per-revolution flapping at a set
collective and shaft angle. This script does the same with oc_fly: it holds
the measured collective and shaft angle, prescribes the flapping (coning
only), and drives the once-per-revolution aerodynamic flap-hinge moment to
zero with the cyclic (Newton steps on a finite-difference Jacobian, Broyden
updates). The coning follows the mean hinge-moment balance after each run.
The hub loads come from oc_fly's blade-load history. The blades are rigid, but
CAMRAD II's elastic twist of the H-34 blade (Harris, Fig. 7-8), which comes
mostly from a trailing-edge tab bent up over 0.8-0.9 R, is prescribed as an
input.

    h34_trim.py list
    h34_trim.py run OUT CASE [CASE ...] [--jobs N] [--geom h34.json5] [--revs 8] [--inflow huang_peters] [--no-elastic-twist]
    h34_trim.py compare OUT [--csv FILE]

Run from anywhere with the OpenCOPTER python module importable (PYTHONPATH
at the repository root, as for oc_fly). CASE is a name from `list`, or `subset`
(one point per advance-ratio block and shaft angle, collective nearest 4 deg)
or `all`. Each run writes OUT/CASE/trim.json.
"""
import argparse, collections, concurrent.futures, csv, glob, json, math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
OC_FLY = os.path.join(REPO, 'oc_fly', 'oc_fly')

# Rotor (TN D-4632; CR-2008-215370 App. 11.6).
R = 8.5344                       # 28 ft
E = 0.3048                       # flap hinge offset, 1 ft
SIGMA = 0.062160
SIGMA_A = 153.1*0.3048**2        # total blade area, m^2
I_BETA = 1264*14.5939*0.3048**2  # flap inertia, kg m^2
W_MOM = 2265*4.44822*0.3048      # blade weight moment about the hinge, N m
S_BETA = W_MOM/9.80665           # first mass moment about the hinge, kg m
RHO, SOS = 1.225, 340.3          # the report gives coefficients only

# Advancing-tip Mach number of each advance-ratio block (TN D-4632 Table III).
# Blocks run at more than one Mach number (mu 0.30 and 0.40) are not used.
MACH_BLOCKS = [((0.45, 0.47), 0.82), ((0.60, 0.64), 0.73), ((0.69, 0.725), 0.68),
               ((0.80, 0.845), 0.62), ((1.035, 1.065), 0.54)]


# CAMRAD II's elastic twist of the H-34 blade (NASA/CR-2008-215370, Fig. 7-8,
# read from the plot; the mu 0.506 values are from the text, p. 118), in deg:
# theta_e(x, psi) = x (theta_e0 + theta_e1s sin psi + theta_e1c cos psi), psi
# from downstream, positive nose up. It comes mostly from a trim tab bent up
# over 0.8-0.9 R (c_m +0.03 in CAMRAD II's deck) and is computed at theta_75 =
# 0 and alpha_s = 0; the tab moment depends on the dynamic pressure, not on
# the collective, so it is used at every collective and shaft angle.
#                  mu      e0     e1s     e1c
ELASTIC_TWIST = [(0.305, 0.880, 0.585, 0.000),
                 (0.400, 0.960, 0.755, 0.010),
                 (0.460, 0.915, 0.805, 0.000),
                 (0.506, 0.900, 0.844, 0.005),
                 (0.620, 0.690, 0.750, -0.015),
                 (0.710, 0.575, 0.655, -0.025),
                 (0.820, 0.530, 0.655, 0.000),
                 (1.050, 0.400, 0.500, -0.010)]


def elastic_twist(mu):
    """CAMRAD II's elastic tip twist at an advance ratio: (theta_e0, theta_e1s, theta_e1c), deg."""
    t = np.array(ELASTIC_TWIST)
    return tuple(float(np.interp(mu, t[:, 0], t[:, k])) for k in (1, 2, 3))


def block_mach(mu):
    for (lo, hi), m in MACH_BLOCKS:
        if lo <= mu <= hi:
            return m
    return None


def read_csv(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))


def case_name(r):
    return f"mu{float(r['mu']):.3f}_th{float(r['theta75_deg']):+.1f}_as{float(r['alpha_s_deg']):+.1f}".replace('+', 'p').replace('-', 'm')


def usable_rows():
    """Points with a known tip Mach number, below retreating-blade stall."""
    return [r for r in read_csv('h34_zero_flapping_data.csv')
            if block_mach(float(r['mu'])) is not None and float(r['theta75_deg']) < 11.0]


def subset():
    by = collections.defaultdict(list)
    for r in usable_rows():
        by[(block_mach(float(r['mu'])), float(r['alpha_s_deg']))].append(r)
    return [case_name(min(v, key=lambda r: abs(float(r['theta75_deg']) - 4.0))) for _, v in sorted(by.items())]


def omega_of(r):
    mu = float(r['mu'])
    return block_mach(mu)*SOS/(1.0 + mu)/R


def params(r, tag, theta_1c, theta_1s, beta0, revs, inflow, twist=False):
    mu = float(r['mu'])
    omega = omega_of(r)
    motion = [
        {"frame": "Main Rotor", "blade_element_func": "rotation", "omega": omega},
        # A positive angle about the hinge axis flaps the blade down.
        {"frame": "flap hinge", "blade_element_func": "flapping", "cos": [-beta0, 0.0], "sin": [0.0]},
    ]
    e0, e1s, e1c = (math.radians(v) for v in elastic_twist(mu))
    return {
        "computational_parameters": {
            "d_psi": 1.0, "spanwise_elements": 48, "shed_history_angle": [45],
            "wake_trail_distance": [4], "shed_release_angle": 1.0,
            "convergence_criteria": 5e-05, "convergence_type": "run_for",
            "r_0": [0.2], "a1": 1e-05, "post_conv_revolutions": 2, "trackBWIevents": False,
        },
        "flight_conditions": [{
            "name": tag,
            "aoa": float(r['alpha_s_deg']),
            "density": RHO, "sos": SOS,
            "V_inf": mu*omega*R,
            "collective": [float(r['theta75_deg'])],
            # TN D-4632: theta = theta_0 - A1s cos(psi) - B1s sin(psi), psi
            # from downstream. oc_fly's blade azimuth is 180 deg from that, so
            # theta_1c = A1s and theta_1s = B1s.
            "theta_1c": [theta_1c], "theta_1s": [theta_1s],
            "motion": motion,
            "elastic_twist": [{"rotor": "Main Rotor", "cos": [e0, e1c], "sin": [e1s]}] if twist else [],
            # Convects the free wake. At these advance ratios the result
            # hardly depends on it: freestream-only convection (null_inflow)
            # moves the trimmed C_T/sigma by at most 0.003.
            "inflow_model": inflow,
            "run_for": revs,
            # Relative to the geometry file. oc_fly requires them; --aero
            # does not compute the noise.
            "observer_file": "../observer_points.json",
            "acoustics_file": "../acoustics_total_noise.json",
        }],
        "results": {"blade_load_history": True},
    }


def hub_loads(mat, beta0=0.0):
    """Rotor coefficients (on rho pi R^2 (Omega R)^2) and flap-hinge moments from a run.

    The blade loads are resolved in the coned blade's frame; beta0 (radians,
    up positive) turns them into the shaft frame: the blade's normal force
    leans inward by beta0 and its spanwise force upward.
    """
    import scipy.io
    a = scipy.io.loadmat(mat)
    dT, dD = a['blade_load_dC_T'][0], a['blade_load_dC_Db'][0]
    psi, r = a['blade_load_azimuth'][0], a['blade_load_r'][0]
    n = dT.shape[1] - 1          # the last sample repeats the first azimuth
    dT, dD, psi = dT[:, :n], dD[:, :n], psi[:, :n]
    # oc_fly's blade azimuth is 180 deg from the usual one (0 downstream,
    # 90 deg advancing).
    p = psi + math.pi
    e = E/R
    if 'blade_load_totals' in a:
        # Each blade's totals, root end included: C_T, in-plane against the
        # rotation, spanwise outward, and moments about the hub.
        T, Fd, Fr, My, Q = np.moveaxis(a['blade_load_totals'][0][:, :n], -1, 0)
        Mh = My - e*T                                # hinge moment, per blade
    else:                                            # results from before the totals were recorded
        T = np.trapezoid(dT, r, axis=-1)
        Mh = np.trapezoid(dT*(r - e), r, axis=-1)
        Fd = np.trapezoid(dD, r, axis=-1)
        Q = np.trapezoid(dD*r, r, axis=-1)
        Fr = np.trapezoid(a['blade_load_dC_R'][0][:, :n], r, axis=-1) if 'blade_load_dC_R' in a else 0.0*Fd
    cb, sb = math.cos(beta0), math.sin(beta0)
    radial = Fr*cb - T*sb                            # outward, in the shaft plane
    return dict(C_T=(T*cb + Fr*sb).sum(0).mean(), C_Q=(Q*cb).sum(0).mean(),
                C_H=(Fd*np.sin(p) + radial*np.cos(p)).sum(0).mean(), C_Y=(-Fd*np.cos(p) + radial*np.sin(p)).sum(0).mean(),
                Mh0=Mh.mean(), Mh1c=2*(Mh*np.cos(p)).mean(), Mh1s=2*(Mh*np.sin(p)).mean())


def run_oc_fly(out, tag, r, x, beta0, geom, revs, inflow, twist=False):
    d = os.path.join(out, tag)
    os.makedirs(d, exist_ok=True)
    pf = os.path.join(d, 'params.json')
    with open(pf, 'w') as f:
        json.dump(params(r, tag, x[0], x[1], beta0, revs, inflow, twist), f, indent=1)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [REPO, os.environ.get('PYTHONPATH')])))
    with open(os.path.join(d, 'stdout.log'), 'w') as log:
        subprocess.run([sys.executable, OC_FLY, '--aero', '-input_geom', os.path.join(HERE, geom), '-input_param', pf],
                       cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env)
    text = open(os.path.join(d, 'stdout.log'), errors='replace').read()
    mat = os.path.join(d, 'h34', tag, 'results.mat')
    if 'Simulation failed' in text or not os.path.exists(mat):
        raise RuntimeError(f'{tag}: ' + ' | '.join(l for l in text.splitlines() if 'failed' in l)[-300:])
    return hub_loads(mat, beta0)


def moment_scale(r):
    """Hinge moment, in N m, per unit of hub_loads' Mh."""
    om = omega_of(r)
    return RHO*math.pi*R**2*(om*R)**2*R


def tolerance(r):
    """The once-per-revolution hinge moment of 0.3 deg of flapping.

    The free wake leaves a revolution-to-revolution scatter of about this
    size in the hinge moments; it moves the cyclic by about 0.1 deg.
    """
    om = omega_of(r)
    return math.radians(0.3)*om**2*I_BETA/moment_scale(r)


def residual(h):
    """The largest hinge moment out of balance, of the mean and the two
    once-per-revolution ones: the coning is the mean one's unknown."""
    return max(abs(h['Mh1c']), abs(h['Mh1s']), abs(h['Mh0_excess']))


def trim(out_root, name, geom, revs, max_iter, inflow, twist=False):
    r = {case_name(r): r for r in usable_rows()}[name]
    out = os.path.join(out_root, name)
    os.makedirs(out, exist_ok=True)
    om = omega_of(r)
    m_scale = moment_scale(r)
    stiff = om**2*(I_BETA + E*S_BETA)
    tol = tolerance(r)
    # Coning first estimate: the measured thrust per blade at 0.75R.
    thrust = float(r['CT_sigma'])*RHO*SIGMA_A*(om*R)**2
    beta0 = (thrust/4*(0.75*R - E) - W_MOM)/stiff
    x = np.array([float(r['A1s_lat_cyc_deg']), float(r['B1s_long_cyc_deg'])])
    history = []

    def evaluate(x, beta0, tag):
        h = run_oc_fly(out, tag, r, x, beta0, geom, revs, inflow, twist)
        balance = (h['Mh0']*m_scale - W_MOM)/stiff
        h['Mh0_excess'] = (balance - beta0)*stiff/m_scale
        history.append(dict(tag=tag, theta_1c=x[0], theta_1s=x[1], beta0_deg=math.degrees(beta0), **h))
        return np.array([h['Mh1c'], h['Mh1s']]), balance

    status = 'iteration_limit'
    try:
        f, beta_next = evaluate(x, beta0, 'it0')
        J = np.zeros((2, 2))
        for k in range(2):
            dx = np.zeros(2); dx[k] = 1.0
            J[:, k] = evaluate(x + dx, beta0, f'fd{k}')[0] - f
        beta0 = beta_next
        for it in range(1, max_iter + 1):
            if residual(history[-1 if it > 1 else 0]) <= tol:
                break
            step = -np.linalg.solve(J, f)
            step *= min(1.0, 4.0/np.max(np.abs(step)))   # at most 4 deg a step
            f_new, beta_next = evaluate(x + step, beta0, f'it{it}')
            J += np.outer(f_new - f - J @ step, step)/(step @ step)
            x, f, beta0 = x + step, f_new, beta_next
        if min(map(residual, history)) <= tol:
            status = 'converged'
    except RuntimeError as e:
        status = f'failed: {e}'
    with open(os.path.join(out, 'trim.json'), 'w') as fh:
        # The iterate nearest trim; the coning it was run at is beta0_deg.
        json.dump(dict(case=name, status=status, tol=tol, final=min(history, key=residual) if history else None,
                       history=history), fh, indent=1)
    return name, status


def compare(out_root, csv_out=None):
    meas = {case_name(r): r for r in read_csv('h34_zero_flapping_data.csv')}
    codes = read_csv('h34_code_comparison.csv')
    rows, status = [], collections.Counter()
    for f in sorted(glob.glob(os.path.join(out_root, '*', 'trim.json'))):
        t = json.load(open(f))
        r = meas[t['case']]
        fin = min(t['history'], key=residual) if t['history'] else None
        ok = fin is not None and residual(fin) <= tolerance(r)
        status['trimmed' if ok else t['status'].split(':')[0]] += 1
        if not ok:
            continue
        row = dict(case=t['case'], mu=float(r['mu']), block=block_mach(float(r['mu'])),
                   CT=fin['C_T']/SIGMA, CQ=fin['C_Q']/SIGMA, CH=fin['C_H']/SIGMA,
                   B1s=fin['theta_1s'], A1s=fin['theta_1c'],
                   CT_measured=float(r['CT_sigma']), CQ_measured=float(r['CQ_sigma']),
                   CH_measured=float(r['CH_sigma']), B1s_measured=float(r['B1s_long_cyc_deg']),
                   A1s_measured=float(r['A1s_lat_cyc_deg']))
        th, al, mu = float(r['theta75_deg']), float(r['alpha_s_deg']), float(r['mu'])
        for c in codes:
            if float(c['theta75_deg']) == th and float(c['alpha_s_deg']) == al and abs(float(c['mu']) - mu) < 0.03:
                for k, ck in (('CT', 'CT_sigma'), ('CQ', 'CQ_sigma'), ('CH', 'CH_sigma'),
                              ('B1s', 'B1s_long_cyc_deg'), ('A1s', 'A1s_lat_cyc_deg')):
                    row.setdefault(f'{k}_{c["code"]}', float(c[ck]))
        rows.append(row)
    print('trims:', dict(status))
    refs = ['measured', 'camrad2', 'charm', 'rcas']
    names = {'measured': 'measured', 'oc_fly': 'oc_fly', 'camrad2': 'CAMRAD II', 'charm': 'CHARM', 'rcas': 'RCAS'}
    for key, label in (('CT', 'C_T/sigma'), ('CQ', 'C_Q/sigma'), ('CH', 'C_H/sigma'), ('B1s', 'B1s, deg'), ('A1s', 'A1s, deg')):
        # The loads themselves, averaged over each advance-ratio block, then
        # the error: mean and RMS of (prediction - measured), with the RMS
        # also as a fraction of the RMS measured value.
        nd = 2 if key in ('B1s', 'A1s') else 5
        print(f'\n{label}: mean value per block | prediction - measured: mean / RMS (RMS over RMS measured)')
        print(f'{"":>14}{"n":>4}' + ''.join(f'{names[c]:>10}' for c in ['measured', 'oc_fly'] + refs[1:])
              + ''.join(f'{names[c] + " error":>24}' for c in ['oc_fly'] + refs[1:]))
        for b in sorted({r['block'] for r in rows}, reverse=True) + ['all']:
            sel = rows if b == 'all' else [r for r in rows if r['block'] == b]
            mus = [r['mu'] for r in sel]
            line = f'{("all" if b == "all" else f"mu {min(mus):.2f}-{max(mus):.2f}"):>14}{len(sel):>4}'
            line += f'{np.mean([r[key + "_measured"] for r in sel]):>10.{nd}f}{np.mean([r[key] for r in sel]):>10.{nd}f}'
            for c in refs[1:]:
                v = [r[f'{key}_{c}'] for r in sel if f'{key}_{c}' in r]
                line += f'{np.mean(v):>10.{nd}f}' if v else f'{"-":>10}'
            for pred in [key] + [f'{key}_{c}' for c in refs[1:]]:
                s_ = [(r[pred], r[key + '_measured']) for r in sel if pred in r]
                if not s_:
                    line += f'{"-":>24}'
                    continue
                p, q = np.array(s_).T
                d = p - q
                rel = np.sqrt((d*d).mean())/np.sqrt((q*q).mean())
                line += f'{d.mean():+9.{nd}f} /{np.sqrt((d*d).mean()):8.{nd}f} ({rel:4.0%})'
            print(line)
    if csv_out:
        keys = sorted({k for r in rows for k in r}, key=lambda k: (k != 'case', k))
        with open(csv_out, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('list')
    p = sub.add_parser('run')
    p.add_argument('out'); p.add_argument('cases', nargs='+')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--geom', default='h34.json5')
    p.add_argument('--revs', type=int, default=8)
    p.add_argument('--max-iter', type=int, default=8)
    p.add_argument('--inflow', default='huang_peters', help='inflow model convecting the free wake (huang_peters or null_inflow)')
    p.add_argument('--no-elastic-twist', dest='elastic_twist', action='store_false',
                   help="rigid blades: leave out CAMRAD II's elastic twist (Harris Fig. 7-8), prescribed by default")
    p = sub.add_parser('compare')
    p.add_argument('out'); p.add_argument('--csv')
    a = ap.parse_args()
    if a.cmd == 'list':
        print('\n'.join(case_name(r) for r in usable_rows()))
    elif a.cmd == 'run':
        cases = subset() if a.cases == ['subset'] else [case_name(r) for r in usable_rows()] if a.cases == ['all'] else a.cases
        with concurrent.futures.ProcessPoolExecutor(a.jobs) as ex:
            for name, status in ex.map(trim, *zip(*[(a.out, c, a.geom, a.revs, a.max_iter, a.inflow, a.elastic_twist) for c in cases])):
                print(name, status, flush=True)
    else:
        compare(a.out, a.csv)


if __name__ == '__main__':
    main()
