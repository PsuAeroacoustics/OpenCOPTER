#!/usr/bin/env python3
"""Caradonna-Tung two-bladed model rotor in hover (NASA TM-81232, 1981).

Each case holds the measured collective, rotor speed and tip Mach number;
nothing is trimmed. The wake is convected with the axial and the in-plane
Huang-Peters induced velocity (inflow_in_plane), so it contracts;
--no-contraction leaves the in-plane part out, and --release-point convects
the vortices by where they left the blades (inflow_release_point) with the
in-plane part on, and --streamtube maps the field below the disk into the
streamtube of the tip vortices (inflow_streamtube) with the field at the
strength the thrust calls for (inflow_thrust_scaled_loads) and the in-plane
part on. `compare` puts the thrust,
the section lift at the five pressure stations and the tip-vortex geometry
next to the measurements. The test did not measure torque.

    caradonna_tung.py list
    caradonna_tung.py run OUT [CASE ...] [--no-contraction | --release-point | --streamtube] [--revs 40] [--jobs 1] [--dry-run]
    caradonna_tung.py compare OUT [--plots DIR]

Cases are named by collective and rpm, as in `list`; `subset` (the default)
is 5, 8 and 12 deg at M_tip 0.44 and 0.79, `all` every case. The three kinds
of run go to separate directories under OUT, and `compare` shows those it
finds. Each case's directory also holds run_settings.json, the --order and
--revs it was run with, which `compare` prints.

Run with the OpenCOPTER python module importable (PYTHONPATH at the
repository root, as for oc_fly).
"""
import argparse, csv, json, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
OC_FLY = os.path.join(REPO, 'oc_fly', 'oc_fly')

R, C, BLADES = 1.143, 0.1905, 2
SIGMA = BLADES*C/(math.pi*R)
R_CUTOUT = 0.2
PRECONE = 0.5                       # deg
RHO = 1.225                         # not in the report; no coefficient here depends on it
ORDER = (6, 4)                      # Huang-Peters inflow; oc_fly's (2, 1) for two blades does not resolve the early descent
D_PSI = 1.0                         # deg; also the spacing of the wake ages
STATIONS = (0.50, 0.68, 0.80, 0.89, 0.96)
SUBSET = ('c05_1250', 'c08_1250', 'c12_1250', 'c05_2268', 'c08_2250', 'c12_2280')
VARIANTS = ('contraction', 'no_contraction', 'release_point', 'streamtube')
SETTINGS_FILE = 'run_settings.json'


def read_csv(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))


def load_cases():
    cases = {}
    for row in read_csv('section_lift.csv'):
        th, rpm = float(row['collective_deg']), float(row['rpm'])
        omega = rpm*math.pi/30
        cases[f'c{th:02.0f}_{rpm:.0f}'] = dict(
            table=int(row['table']), collective=th, rpm=rpm, M_tip=float(row['M_tip']), omega=omega,
            sos=omega*R/float(row['M_tip']),
            cl=np.array([float(row[f'cl_{100*s:.0f}']) for s in STATIONS]),
            C_T=float(row['C_T']) if row['C_T'] else None, note=row['note'])
    return cases


def params(tag, case, variant, revs, order):
    return {
        "computational_parameters": {
            "d_psi": D_PSI, "spanwise_elements": 48, "shed_history_angle": [45],
            # With no freestream, 4 gives 8 revolutions of wake.
            "wake_trail_distance": [4], "shed_release_angle": 1.0,
            "convergence_criteria": 5e-05, "convergence_type": "run_for",
            # Tip-vortex core in chords. The first returning vortex passes
            # about 0.4 chord below the next blade, so a core much larger
            # than that (HART-II's 0.85, an effective core for BVI on a
            # lifting line) spreads its downwash and adds 9% to C_T at 8 deg;
            # below 0.3 it changes C_T by under 2%. Model-rotor cores are
            # measured at 0.05-0.12 chord.
            "r_0": [0.3], "a1": 1e-05, "post_conv_revolutions": 2, "trackBWIevents": False,
        },
        "flight_conditions": [{
            "name": tag, "aoa": 0.0, "density": RHO, "sos": case['sos'], "V_inf": 0.0,
            "collective": [case['collective']],
            "motion": [
                {"frame": "Main Rotor", "blade_element_func": "rotation", "omega": case['omega']},
                # A positive angle about the hinge axis flaps the blade down; radians.
                {"frame": "flap hinge", "blade_element_func": "flapping",
                 "cos": [-math.radians(PRECONE), 0.0], "sin": [0.0]},
            ],
            "inflow_model": "huang_peters", "inflow_in_plane": variant != 'no_contraction',
            "inflow_release_point": variant == 'release_point',
            "inflow_streamtube": variant == 'streamtube',
            "inflow_thrust_scaled_loads": variant in ('release_point', 'streamtube'),
            "inflow_order": list(order), "run_for": revs,
            # Relative to the geometry file. oc_fly needs both, though nothing here uses them.
            "observer_file": "../observer_points.json",
            "acoustics_file": "../acoustics_total_noise.json",
        }],
        "results": {"blade_load_history": True},
    }


def results_file(out, variant, tag):
    return os.path.join(out, variant, tag, 'caradonna_tung', tag, 'results.mat')


def run_settings(out, variant, tag):
    """The --order and --revs a case was run with, or None if no run_settings.json is there (a run from before they were recorded)."""
    try:
        with open(os.path.join(out, variant, tag, SETTINGS_FILE)) as f:
            return json.load(f)
    except FileNotFoundError:
        return None


def run_case(out, variant, tag, case, revs, order, dry_run):
    d = os.path.join(out, variant, tag)
    os.makedirs(d, exist_ok=True)
    pf = os.path.join(d, 'params.json')
    with open(pf, 'w') as f:
        json.dump(params(tag, case, variant, revs, order), f, indent=1)
    cmd = [sys.executable, OC_FLY, '--aero', '-input_geom', os.path.join(HERE, 'caradonna_tung.json5'), '-input_param', pf]
    if dry_run:
        return f'{variant}/{tag}: wrote {pf}; would run {" ".join(cmd)}'
    mat = results_file(out, variant, tag)
    if os.path.exists(mat):
        os.remove(mat)              # so that a failed rerun does not leave the old result
    with open(os.path.join(d, SETTINGS_FILE), 'w') as f:
        json.dump({'order': list(order), 'revs': revs}, f)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [REPO, os.environ.get('PYTHONPATH')])))
    with open(os.path.join(d, 'stdout.log'), 'w') as log:
        subprocess.run(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env)
    text = open(os.path.join(d, 'stdout.log'), errors='replace').read()
    if 'Simulation failed' in text or 'Traceback' in text or not os.path.exists(mat):
        why = ' | '.join(l for l in text.splitlines() if 'ailed' in l or 'Error' in l)[-400:]
        return f'{variant}/{tag}: FAILED {why} (see {d}/stdout.log)'
    return f'{variant}/{tag}: C_T {load(mat)["C_T"]:.5f}'


def load(mat):
    """Thrust, torque, section lift and wake geometry from a results.mat.

    Loads are means over the recorded revolutions and the blades. The wake is
    the final time step's, by wake age, with its spread between the blades.
    """
    import scipy.io
    a = scipy.io.loadmat(mat)
    totals = a['blade_load_totals'][0][:, :-1]     # blade, step, (T, Fd, Fr, My, Q); the last step repeats the first azimuth
    thrust = totals[..., 0].sum(0)
    x = a['blade_load_r'][0]
    dct = a['blade_load_dC_T'][0][:, :-1].mean((0, 1))      # per unit r/R
    w = a['wake_0_trajectory']                     # blade, xyz, age; metres
    r = np.hypot(w[:, 0], w[:, 1])/R
    z = (w[:, 2, :1] - w[:, 2])/R                  # descent below the release point
    return dict(C_T=thrust.mean(), C_T_range=np.ptp(thrust), C_Q=totals[..., 4].sum(0).mean(),
                x=x, cl=dct*2*math.pi*(R/C)/x**2,
                age=np.arange(w.shape[2])*D_PSI, r=r.mean(0), r_spread=np.ptp(r, axis=0),
                z=z.mean(0), z_spread=np.ptp(z, axis=0))


def station_thrust(cl):
    """C_T from the section lift at the five stations, constant inboard of 0.5 R and falling to zero at the tip.

    For the measured lift this is within 0.5% of the report's C_T at 1250 rpm.
    """
    x = np.linspace(R_CUTOUT, 1.0, 400)
    y = np.interp(x, STATIONS + (1.0,), np.append(cl, 0.0))*x**2
    return SIGMA/2*float(np.sum((y[1:] + y[:-1])/2*np.diff(x)))


def landgrebe(age_deg, ct):
    """Landgrebe's generalized hover wake (J. AHS 17(4), 1972) for an untwisted blade: r/R, z/R (down)."""
    psi, pb = np.radians(age_deg), 2*math.pi/BLADES
    k1, k2 = 0.25*ct/SIGMA, 1.41*math.sqrt(ct/2)
    z = np.where(psi <= pb, k1*psi, k1*pb + k2*(psi - pb))
    return 0.78 + 0.22*np.exp(-(0.145 + 27*ct)*psi), z


def measured_wake(collective):
    rows = [r for r in read_csv('wake_geometry.csv') if float(r['collective_deg']) == collective]
    return {k: np.array([float(r[c]) for r in rows]) for k, c in (('age', 'age_deg'), ('r', 'r_R'), ('z', 'z_R'))}


def compare(out, plots):
    cases = load_cases()
    done = [(t, {v: load(results_file(out, v, t)) for v in VARIANTS if os.path.exists(results_file(out, v, t))}) for t in cases]
    done = [(t, p) for t, p in done if p]
    if not done:
        sys.exit(f'No results under {out}')
    for tag, pred in done:
        c = cases[tag]
        names = list(pred)
        head = ''.join(f'{v:>16}' for v in names)
        row = lambda label, meas, vals, f: print(f'{label:>18}' + (f'{meas:>10{f}}' if meas is not None else f'{"-":>10}')
                                                 + ''.join(f'{v:>16{f}}' for v in vals))
        print(f'\n{tag}: collective {c["collective"]:g} deg, {c["rpm"]:g} rpm, M_tip {c["M_tip"]:.3f} (Table {c["table"]})')
        if c['note']:
            print(f'  measured data: {c["note"]}')
        for v in names:
            settings = run_settings(out, v, tag)
            if settings:
                print(f'  {v} run with Huang-Peters order ({settings["order"][0]}, {settings["order"][1]}), {settings["revs"]} revolutions')
        print(f'{"":>18}{"measured":>10}{head}')
        row('C_T', c['C_T'], [p['C_T'] for p in pred.values()], '.5f')
        row('C_T, 5 stations', station_thrust(c['cl']), [station_thrust(np.interp(STATIONS, p['x'], p['cl'])) for p in pred.values()], '.5f')
        row('C_T peak-to-peak', None, [p['C_T_range'] for p in pred.values()], '.5f')
        row('C_Q', None, [p['C_Q'] for p in pred.values()], '.6f')
        row('figure of merit', None, [max(p['C_T'], 0)**1.5/math.sqrt(2)/p['C_Q'] for p in pred.values()], '.3f')
        for i, s in enumerate(STATIONS):
            row(f'c_l at {s:.2f} R', c['cl'][i], [np.interp(s, p['x'], p['cl']) for p in pred.values()], '.3f')

        m = measured_wake(c['collective'])
        if not len(m['age']):
            continue
        ct = c['C_T'] or station_thrust(c['cl'])
        print(f'\n{"tip vortex":>18}{"measured":>10}{head}{"Landgrebe":>16}   (at the measured C_T)')
        for k in ('r', 'z'):
            for age in (60, 120, 180, 240, 300, 360):
                lg = landgrebe(age, ct)[0 if k == 'r' else 1]
                row(f'{k}/R at {age:d} deg', np.interp(age, m['age'], m[k]),
                    [np.interp(age, p['age'], p[k]) for p in pred.values()] + [float(lg)], '.3f')
        for v, p in pred.items():
            near = p['age'] <= 360
            print(f'  {v}: the two vortices differ by up to {p["r_spread"][near].max():.3f} R in radius and {p["z_spread"][near].max():.3f} R in descent')

    if plots:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        os.makedirs(plots, exist_ok=True)
        colour = dict(contraction='C3', no_contraction='C0', release_point='C2', streamtube='C1')
        for tag, pred in done:
            c, m = cases[tag], measured_wake(cases[tag]['collective'])
            fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
            axs[0].plot(STATIONS, c['cl'], 'ko', label='measured')
            for v, p in pred.items():
                label = 'oc_fly, ' + v.replace('_', ' ')
                axs[0].plot(p['x'], p['cl'], colour[v], label=label)
                near = p['age'] <= 450
                axs[1].plot(p['age'][near], p['r'][near], colour[v])
                axs[2].plot(p['age'][near], p['z'][near], colour[v])
            if len(m['age']):
                axs[1].plot(m['age'], m['r'], 'k.')
                axs[2].plot(m['age'], m['z'], 'k.')
            age = np.arange(451.0)
            for ax, y in zip(axs[1:], landgrebe(age, c['C_T'] or station_thrust(c['cl']))):
                ax.plot(age, y, 'k:', lw=1, label='Landgrebe')
                ax.set_xlabel('wake age, deg')
            axs[0].set(xlabel='r/R', ylabel='section lift coefficient', xlim=(R_CUTOUT, 1), ylim=(0, None))
            axs[1].set(ylabel='tip-vortex r/R')
            axs[2].set(ylabel='tip-vortex descent z/R')
            axs[2].invert_yaxis()
            axs[0].legend(fontsize=8); axs[1].legend(fontsize=8)
            for ax in axs:
                ax.grid(alpha=.3)
            fig.suptitle(f'Caradonna-Tung, {c["collective"]:g} deg, M_tip {c["M_tip"]:.3f}')
            fig.tight_layout(); fig.savefig(os.path.join(plots, f'{tag}.png'), dpi=120)
            plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('list')
    p = sub.add_parser('run')
    p.add_argument('out')
    p.add_argument('cases', nargs='*', default=['subset'])
    kind = p.add_mutually_exclusive_group()
    kind.add_argument('--no-contraction', dest='variant', action='store_const', const='no_contraction', default='contraction',
                      help='convect the wake with the axial induced velocity only')
    kind.add_argument('--release-point', dest='variant', action='store_const', const='release_point',
                      help='convect the vortices by where they left the blades')
    kind.add_argument('--streamtube', dest='variant', action='store_const', const='streamtube',
                      help='map the field below the disk into the streamtube of the tip vortices')
    p.add_argument('--revs', type=int, default=40)
    p.add_argument('--order', type=int, nargs=2, default=ORDER, metavar=('MO', 'ME'), help='Huang-Peters inflow order (default 6 4)')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--dry-run', action='store_true', help='write the parameters files and print the commands, without running oc_fly')
    p = sub.add_parser('compare')
    p.add_argument('out'); p.add_argument('--plots')
    a = ap.parse_args()
    cases = load_cases()
    if a.cmd == 'list':
        print(f'{"case":>10}{"table":>7}{"collective":>12}{"rpm":>7}{"M_tip":>8}{"C_T":>10}')
        for t, c in cases.items():
            ct = f'{c["C_T"]:.5f}' if c['C_T'] else '-'
            print(f'{t:>10}{c["table"]:>7}{c["collective"]:>12g}{c["rpm"]:>7g}{c["M_tip"]:>8.3f}{ct:>10}{"  subset" if t in SUBSET else ""}')
    elif a.cmd == 'run':
        tags = []
        for name in a.cases:
            tags += SUBSET if name == 'subset' else cases if name == 'all' else [name]
        tags = list(dict.fromkeys(tags))
        unknown = [t for t in tags if t not in cases]
        if unknown:
            ap.error(f'unknown cases {unknown}; see `list`')
        out, variant = os.path.abspath(a.out), a.variant
        failed = False
        with ThreadPoolExecutor(a.jobs) as ex:
            for line in ex.map(lambda t: run_case(out, variant, t, cases[t], a.revs, a.order, a.dry_run), tags):
                print(line, flush=True)
                failed |= 'FAILED' in line
        sys.exit(int(failed))
    else:
        compare(os.path.abspath(a.out), a.plots)


if __name__ == '__main__':
    main()
