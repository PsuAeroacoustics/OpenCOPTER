#!/usr/bin/env python3
"""1/7-scale AH-1/OLS model rotor in the DNW, run 3017: a rigid-blade BVI noise case.

Run 3017 (DFVLR IB 129-83/13; Boxwell et al., JAHS 1987) is mu 0.164,
C_T 0.0054, M_H 0.664, tip-path plane 1 deg aft, shaft vertical. Its trim is
the only one published for this test: theta_75 6.14, theta_1c 0.9 (the sign
varies between papers), theta_1s -1.39 deg, flapping 0.5 - 1.0 cos(psi) deg.

`run` prescribes the measured flapping and finds the collective and cyclic
that give the thrust and zero once-per-revolution aerodynamic teeter moment
(Newton steps on a finite-difference Jacobian, Broyden updates). It then
reruns the trimmed point with the acoustics (PSU-WOPWOP, wopwop3 on the
PATH). `compare` puts the trim, the leading-edge pressure at 0.96 R and the
microphone time histories next to the measurements.

    ols_trim.py run OUT [--revs 8] [--inflow huang_peters] [--core 0.2] [--no-acoustics]
    ols_trim.py compare OUT [--plots DIR]

Run with the OpenCOPTER python module importable (PYTHONPATH at the
repository root, as for oc_fly).
"""
import argparse, csv, json, math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
OC_FLY = os.path.join(REPO, 'oc_fly', 'oc_fly')

R, C = 0.958, 0.1039
MU, MH, CT = 0.164, 0.664, 0.0054
RHO, SOS = 1.225, 340.3
OMEGA = MH*SOS/R
BETA0, BETA1C = 0.5, -1.0           # measured flapping, deg, psi from downstream
MEASURED = dict(theta_75=6.14, theta_1c=0.9, theta_1s=-1.39)
MICROPHONES = [2, 3, 4, 6, 7, 8, 9, 10]   # the order of ols_microphones.json5
ADVANCING = {6, 7}                         # the rest are upstream or retreating side


# The tip-vortex core radius r_0, average chords (`--core`).
CORE = 0.2


def params(tag, x, revs, inflow):
    th0, th1c, th1s = x
    return {
        "computational_parameters": {
            "d_psi": 1.0, "spanwise_elements": 48, "shed_history_angle": [45],
            "wake_trail_distance": [4], "shed_release_angle": 1.0,
            "convergence_criteria": 5e-05, "convergence_type": "run_for",
            "r_0": [CORE], "a1": 1e-05, "post_conv_revolutions": 2, "trackBWIevents": False,
        },
        "flight_conditions": [{
            "name": tag, "aoa": 0.0, "density": RHO, "sos": SOS,
            "V_inf": MU*OMEGA*R,
            # oc_fly's blade azimuth is 180 deg from the standard one, so its
            # cos and sin harmonics are the negatives of the standard ones.
            "collective": [th0], "theta_1c": [-th1c], "theta_1s": [-th1s],
            "motion": [
                {"frame": "Main Rotor", "blade_element_func": "rotation", "omega": OMEGA},
                # A positive angle about the hinge axis flaps the blade down; radians.
                {"frame": "flap hinge", "blade_element_func": "flapping",
                 "cos": [-math.radians(BETA0), math.radians(BETA1C)], "sin": [0.0]},
            ],
            "inflow_model": inflow, "run_for": revs,
            # Relative to the geometry file.
            "observer_file": "ols_microphones.json5",
            "acoustics_file": "acoustics_ols.json",
        }],
        "results": {"blade_load_history": True},
    }


def hub_loads(mat):
    """Rotor coefficients (on rho pi R^2 (Omega R)^2) and teeter moments, per blade, from a run."""
    import scipy.io
    a = scipy.io.loadmat(mat)
    psi = a['blade_load_azimuth'][0]
    n = psi.shape[1] - 1             # the last sample repeats the first azimuth
    p = psi[:, :n] + math.pi         # standard azimuth
    T, Fd, Fr, My, Q = np.moveaxis(a['blade_load_totals'][0][:, :n], -1, 0)
    return dict(C_T=T.sum(0).mean(), C_Q=Q.sum(0).mean(),
                C_H=(Fd*np.sin(p) + Fr*np.cos(p)).sum(0).mean(),
                C_Y=(-Fd*np.cos(p) + Fr*np.sin(p)).sum(0).mean(),
                M1c=2*(My*np.cos(p)).mean(), M1s=2*(My*np.sin(p)).mean())


def run_oc_fly(out, tag, x, revs, inflow, acoustics=False):
    d = os.path.join(out, tag)
    os.makedirs(d, exist_ok=True)
    pf = os.path.join(d, 'params.json')
    with open(pf, 'w') as f:
        json.dump(params(tag, x, revs, inflow), f, indent=1)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [REPO, os.environ.get('PYTHONPATH')])))
    with open(os.path.join(d, 'stdout.log'), 'w') as log:
        subprocess.run([sys.executable, OC_FLY, '--aero'] + (['--acoustics'] if acoustics else [])
                       + ['-input_geom', os.path.join(HERE, 'ols.json5'), '-input_param', pf],
                       cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env)
    text = open(os.path.join(d, 'stdout.log'), errors='replace').read()
    mat = os.path.join(d, 'ols', tag, 'results.mat')
    if 'Simulation failed' in text or 'Traceback' in text or not os.path.exists(mat):
        raise RuntimeError(f'{tag}: ' + ' | '.join(l for l in text.splitlines() if 'ailed' in l or 'Error' in l)[-400:])
    return hub_loads(mat)


def trim(out, revs, inflow, max_iter):
    os.makedirs(out, exist_ok=True)
    history = []

    def f(x, tag):
        h = run_oc_fly(out, tag, x, revs, inflow)
        history.append(dict(tag=tag, theta_75=x[0], theta_1c=x[1], theta_1s=x[2], **h))
        print(f"{tag}: theta_75 {x[0]:+.3f} theta_1c {x[1]:+.3f} theta_1s {x[2]:+.3f}  C_T {h['C_T']:.5f} "
              f"M1c {h['M1c']:+.2e} M1s {h['M1s']:+.2e}", flush=True)
        # The thrust error as a moment of the same size: per blade, at 0.75 R.
        return np.array([(h['C_T'] - CT)*0.75/2, h['M1c'], h['M1s']])

    x = np.array([MEASURED['theta_75'], MEASURED['theta_1c'], MEASURED['theta_1s']])
    r = f(x, 'it0')
    J = np.zeros((3, 3))
    for k in range(3):
        dx = np.zeros(3); dx[k] = 0.5
        J[:, k] = (f(x + dx, f'fd{k}') - r)/0.5
    for it in range(1, max_iter + 1):
        step = -np.linalg.solve(J, r)
        if np.max(np.abs(step)) < 0.01:
            break
        r_new = f(x + step, f'it{it}')
        J += np.outer(r_new - r - J @ step, step)/(step @ step)
        x, r = x + step, r_new
    final = [h for h in history if h['tag'].startswith('it')][-1]
    with open(os.path.join(out, 'trim.json'), 'w') as fh:
        json.dump(dict(measured=MEASURED, final=final, history=history), fh, indent=1)
    return np.array([final['theta_75'], final['theta_1c'], final['theta_1s']])


def read_csv(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))


def le_pressure(mat):
    """Predicted pressure difference at 3% chord, 0.96 R (lower minus upper, kPa), on psi 0..359 deg.

    The section lift is spread over the chord as a flat plate's,
    dp = (2/pi) (L'/c) sqrt((1 - x)/x).
    """
    import scipy.io
    a = scipy.io.loadmat(mat)
    r, dct, psi = a['blade_load_r'][0], a['blade_load_dC_T'][0][0], a['blade_load_azimuth'][0][0]
    lift = dct*RHO*math.pi*R**2*(OMEGA*R)**2/R          # N/m; dC_T is per unit r/R
    n = len(psi) - 1
    ps = (np.degrees(psi[:n]) + 180) % 360
    dp = 2/math.pi*math.sqrt(0.97/0.03)*np.array([np.interp(0.96, r, lift[i]) for i in range(n)])/C/1000
    o = np.argsort(ps)
    ps, i = np.unique(np.round(ps[o], 6), return_index=True)
    return np.interp(np.arange(360.0), ps, dp[o][i], period=360)


def microphone_pressures(run_dir, tag):
    """Predicted total acoustic pressure at each microphone over one revolution: (time in rev, [Pa per mic])."""
    sys.path.insert(0, os.path.join(REPO, 'oc_fly', 'dependencies', 'wopwopd'))
    from libwopwopd import parse_wopwop_results
    res = parse_wopwop_results(os.path.join(run_dir, 'ols', tag, 'acoustics', 'full_system'), 'case.nam')
    period = 2*math.pi/OMEGA
    t0 = res.observer_pressures[0].independent_axis[0]
    out = []
    for o in res.observer_pressures:
        t = np.array(o.independent_axis)
        # thickness + loading; one revolution from the start of the record
        p = np.array(o.functions[0].data) + np.array(o.functions[1].data)
        sel = t <= t[0] + period
        out.append(((t[sel] - t0)/period, p[sel]))
    return out


def band(x, lo, hi):
    """x band-passed between harmonics lo and hi of the revolution (inclusive)."""
    X = np.fft.rfft(x)
    X[:lo] = 0
    X[hi + 1:] = 0
    return np.fft.irfft(X, len(x))


def spl(x):
    return 20*np.log10(np.sqrt(np.mean(x**2))/2e-5)


def compare(out, plots):
    t = json.load(open(os.path.join(out, 'trim.json')))
    fin = t['final']
    print('Trim (run 3017; the prediction is trimmed to the measured C_T and flapping)')
    print(f'{"":>12}{"measured":>10}{"oc_fly":>10}')
    for k in ('theta_75', 'theta_1c', 'theta_1s'):
        print(f'{k:>12}{MEASURED[k]:>10.2f}{fin[k]:>10.2f}')
    print(f'{"C_T":>12}{CT:>10.5f}{fin["C_T"]:>10.5f}')
    print(f'{"C_Q":>12}{"-":>10}{fin["C_Q"]:>10.6f}')
    print(f'{"C_H":>12}{"-":>10}{fin["C_H"]:>10.6f}')

    have_acoustics = os.path.exists(os.path.join(out, 'final', 'ols', 'final', 'results.mat'))
    tag = 'final' if have_acoustics else fin['tag']
    mat = os.path.join(out, tag, 'ols', tag, 'results.mat')
    meas = read_csv('ols_3017_le_pressure.csv')
    psi_m = np.array([float(r['psi_deg']) for r in meas])
    dp_m = np.array([float(r['p_lower_kPa']) - float(r['p_upper_kPa']) for r in meas])
    dp_m = np.interp(np.arange(360.0), psi_m, dp_m, period=360)
    dp_p = le_pressure(mat)
    H = lambda x: 2*abs(np.fft.rfft(x))/len(x)
    print('\nLeading-edge pressure difference at 0.96 R, 3% chord (kPa)')
    print(f'{"":>16}{"measured":>10}{"oc_fly":>10}')
    print(f'{"mean":>16}{dp_m.mean():>10.2f}{dp_p.mean():>10.2f}')
    for h in (1, 2, 3):
        print(f'{f"{h}/rev amplitude":>16}{H(dp_m)[h]:>10.2f}{H(dp_p)[h]:>10.2f}')
    b_m, b_p = band(dp_m, 10, 60), band(dp_p, 10, 60)
    print(f'{"10-60/rev rms":>16}{b_m.std():>10.2f}{b_p.std():>10.2f}')
    print(f'{"correlation":>16}{np.corrcoef(dp_m, dp_p)[0, 1]:>20.2f}  (10-60/rev: {np.corrcoef(b_m, b_p)[0, 1]:.2f})')

    if not have_acoustics:
        return
    mics = read_csv('ols_3017_microphones.csv')
    N = 1500
    phase = np.arange(N)/N
    data = []
    pred = microphone_pressures(os.path.join(out, 'final'), 'final')
    for k, m in enumerate(MICROPHONES):
        rows = np.array([(float(r['rev']), float(r['pressure_Pa'])) for r in mics if int(r['mic']) == m])
        pm = np.interp(phase, rows[:, 0], rows[:, 1], period=1.0)
        tt, pp = pred[k]
        pp = np.interp(phase, tt, pp, period=1.0)
        data.append((pm - pm.mean(), pp - pp.mean()))
    # The records' time origin is unknown: one shift for all microphones,
    # within a blade passage (half a revolution).
    score = [np.mean([np.corrcoef(np.roll(p, s), m)[0, 1] for m, p in data]) for s in range(N//2)]
    shift = int(np.argmax(score))
    print(f'\nMicrophones (one revolution, mean removed; prediction shifted {shift/N*360:.1f} deg, common to all)')
    print(f'{"mic":>4}{"side":>11}{"p-p meas":>10}{"p-p pred":>10}{"OASPL meas":>12}{"pred":>7}'
          f'{"BVISPL meas":>13}{"pred":>7}{"corr":>7}')
    for m, (pm, pp) in zip(MICROPHONES, data):
        pp = np.roll(pp, shift)
        side = 'advancing' if m in ADVANCING else 'upstream' if m in (2, 3, 4) else 'retreating'
        # BVISPL: 6-40 blade-passage harmonics; two blades
        print(f'{m:>4}{side:>11}{np.ptp(pm):>10.1f}{np.ptp(pp):>10.1f}{spl(pm):>12.1f}{spl(pp):>7.1f}'
              f'{spl(band(pm, 12, 80)):>13.1f}{spl(band(pp, 12, 80)):>7.1f}{np.corrcoef(pm, pp)[0, 1]:>7.2f}')

    if plots:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        os.makedirs(plots, exist_ok=True)
        fig, ax = plt.subplots(figsize=(9, 4.5))
        ax.plot(np.arange(360), dp_m, 'k', lw=1, label='measured, run 3017')
        ax.plot(np.arange(360), dp_p, 'r', lw=1.2, label='oc_fly (flat-plate chord loading)')
        ax.set_xlabel('azimuth, deg'); ax.set_ylabel(r'$p_{lower} - p_{upper}$, kPa'); ax.set_xlim(0, 360)
        ax.set_title('0.96 R, 3% chord'); ax.grid(alpha=.3); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(os.path.join(plots, 'ols_le_pressure.png'), dpi=120)
        fig, axs = plt.subplots(4, 2, figsize=(11, 12))
        for ax, m, (pm, pp) in zip(axs.flat, MICROPHONES, data):
            ax.plot(phase, pm, 'k', lw=1, label='measured, run 3017')
            ax.plot(phase, np.roll(pp, shift), 'r', lw=1, label='oc_fly')
            ax.set_title(f'mic {m}'); ax.set_xlabel('time, rev'); ax.set_ylabel('Pa'); ax.grid(alpha=.3)
        axs.flat[0].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(plots, 'ols_microphones.png'), dpi=110)


def main():
    global CORE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('run')
    p.add_argument('out')
    p.add_argument('--revs', type=int, default=8)
    p.add_argument('--max-iter', type=int, default=8)
    p.add_argument('--inflow', default='huang_peters')
    p.add_argument('--core', type=float, default=CORE, help='tip-vortex core radius r_0, average chords')
    p.add_argument('--no-acoustics', action='store_true')
    p = sub.add_parser('compare')
    p.add_argument('out'); p.add_argument('--plots')
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if a.cmd == 'run':
        CORE = a.core
        x = trim(out, a.revs, a.inflow, a.max_iter)
        if not a.no_acoustics:
            run_oc_fly(out, 'final', x, a.revs, a.inflow, acoustics=True)
    else:
        compare(out, a.plots)


if __name__ == '__main__':
    main()
