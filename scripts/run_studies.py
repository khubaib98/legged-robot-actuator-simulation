"""Offline studies: Stage 1 baselines and sweeps, Stage 2 screening, comparisons A/B and
sensitivity. Results are written to results/ and displayed by the Streamlit app.

Run from the repository root:
    python scripts/run_studies.py            # everything (about 20-30 min on 4 cores)
    python scripts/run_studies.py stage1     # only Stage 1 parts
"""
import sys
import json
import time
from dataclasses import replace, asdict
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from config import Robot, Limits, ACTUATOR_MASS_LIMIT                       # noqa: E402
import inverse_dynamics as s1                                                # noqa: E402
from inverse_dynamics import MotionParams                                    # noqa: E402

RES = ROOT / 'results'


def downsample(df, dt=0.002, keep=('knee_torque', 'normal_force', 'knee_w')):
    """Uniform resampling that keeps local extrema so impact peaks survive."""
    t = df.time.to_numpy()
    idx = set(np.searchsorted(t, np.arange(t[0], t[-1], dt)).clip(0, len(t) - 1))
    win = max(int(len(t) / max((t[-1] - t[0]) / 0.02, 1)), 1)
    for c in keep:
        if c not in df:
            continue
        v = df[c].to_numpy()
        for k in range(0, len(v), win):
            seg = v[k:k + win]
            if len(seg) and np.isfinite(seg).any():
                idx.add(k + int(np.nanargmax(seg)))
                idx.add(k + int(np.nanargmin(seg)))
    idx.add(len(t) - 1)
    return df.iloc[sorted(idx)].reset_index(drop=True)


def jdump(obj, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))


# ----------------------------------------------------------------------------- Stage 1

def stage1_case(args):
    case, mode = args
    r = Robot(hip_mode=mode)
    df, log = s1.run_case(case, r)
    s = s1.summarize(df, case, r)
    return case, mode, df, s


def stage1_baselines():
    out = RES / 'stage1'
    jobs = [(c, m) for m in ['foot_under_hip', 'fixed'] for c in ['drop', 'hop', 'crouch']]
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(stage1_case, jobs))
    summary = {}
    for case, mode, df, s in res:
        tag = case if mode == 'foot_under_hip' else f'{case}_fixed_hip'
        downsample(df).to_csv(out / f'{tag}.csv', index=False) if out.mkdir(parents=True, exist_ok=True) is None else None
        summary[tag] = s
    # legacy method for comparison (fixed hip as in the original repository)
    for case in ['drop', 'hop']:
        r = Robot(hip_mode='fixed')
        df = s1.legacy_prescribed(r, case)
        s = s1.summarize(df, case, r)
        downsample(df).to_csv(out / f'{case}_legacy.csv', index=False)
        summary[f'{case}_legacy'] = s
    jdump(summary, out / 'summary.json')
    # combined accepted envelope (foot-under-hip baseline, all three tests valid)
    env = []
    for c in ['drop', 'hop', 'crouch']:
        d = pd.read_csv(out / f'{c}.csv')
        env.append(pd.DataFrame(dict(case=c, time=d.time, knee_w=d.knee_w, knee_torque=d.knee_torque,
                                     power=d.knee_torque * d.knee_w)))
    pd.concat(env).to_csv(out / 'envelope.csv', index=False)
    print('stage1 baselines done')


class JobTimeout(Exception):
    pass


def _alarm(signum, frame):
    raise JobTimeout('wall-clock limit (180 s) exceeded: integration stalled')


def sweep_job(args):
    import signal
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(180)
    kind, params = args
    try:
        if kind == 'drop':
            r = Robot(**params.get('robot', {}))
            mp = MotionParams(**params.get('motion', {}))
            df, _ = s1.run_case('drop', r, mp)
            s = s1.summarize(df, 'drop', r, mp=mp)
        elif kind == 'hop':
            r = Robot(**params.get('robot', {}))
            mp = MotionParams(**params.get('motion', {}))
            df, _ = s1.run_case('hop', r, mp)
            s = s1.summarize(df, 'hop', r, mp=mp)
            s.pop('flights', None)
        else:
            r = Robot(**params.get('robot', {}))
            mp = MotionParams(**params.get('motion', {}), crouch_duration=2.0)
            df, _ = s1.run_case('crouch', r, mp)
            s = s1.summarize(df, 'crouch', r, mp=mp)
        s['valid'] = True
    except Exception as e:  # unreachable posture, stalled integration etc. are recorded, not hidden
        s = dict(valid=False, error=f'{type(e).__name__}: {e}')
    finally:
        signal.alarm(0)
    flat = {'test': kind}
    for k, v in params.get('robot', {}).items():
        flat[k] = v
    for k, v in params.get('motion', {}).items():
        flat[k] = v
    for k, v in s.items():
        if isinstance(v, (int, float, bool, str)) or v is None:
            flat[k] = v
        elif isinstance(v, dict):
            flat[k] = json.dumps(v)
    return flat


def stage1_sweeps():
    jobs = []
    for td in [0.30, 0.32, 0.34, 0.36]:
        for st in [0.06, 0.08, 0.10, 0.12, 0.14]:
            jobs.append(('drop', dict(motion=dict(touchdown_height=td, drop_stroke=st), tag='drop_stroke')))
    for k in [3e4, 7e4, 1.5e5, 5e5, 1.5e6, 5e6]:
        for d in [0.2, 0.6, 1.2]:
            jobs.append(('drop', dict(robot=dict(ground_stiffness=k, ground_damping=d), tag='contact')))
    for mu in [0.3, 0.5, 0.7, 1.0]:
        for mode in ['fixed', 'foot_under_hip']:
            jobs.append(('drop', dict(robot=dict(friction=mu, hip_mode=mode), tag='friction')))
    for a in [0.45, 0.55, 0.65, 0.75, 0.85, 1.0]:
        for c in ['drop', 'hop', 'crouch']:
            jobs.append((c, dict(robot=dict(hip_mode='fixed', fixed_hip_angle=a), tag='hip')))
    for c in ['drop', 'hop', 'crouch']:
        jobs.append((c, dict(robot=dict(hip_mode='foot_under_hip'), tag='hip')))
    for st in [0.05, 0.065, 0.08, 0.095, 0.11]:
        for td in [0.30, 0.32, 0.34]:
            jobs.append(('hop', dict(motion=dict(hop_stroke=st, touchdown_height=td), tag='hop_cadence')))
    for k in [5e4, 1.5e5, 1.5e6]:
        jobs.append(('hop', dict(robot=dict(ground_stiffness=k), tag='hop_contact')))
    tags = [j[1].pop('tag') for j in jobs]
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(sweep_job, jobs))
    df = pd.DataFrame(rows)
    df.insert(0, 'study', tags)
    df.to_csv(RES / 'sweeps' / 'stage1_sweeps.csv', index=False) if (RES / 'sweeps').mkdir(parents=True, exist_ok=True) is None else None
    print('stage1 sweeps done', len(df))


def restitution_study():
    """Effective coefficient of restitution of the Hunt-Crossley law for a free point
    mass (3.5 kg) dropped on the foot sphere at 2.426 m/s, vs the damping factor."""
    from scipy.integrate import solve_ivp
    rows = []
    for k in [5e4, 1.5e5, 1.5e6]:
        for d in [0.0, 0.1, 0.2, 0.4, 0.6, 1.0, 1.5]:
            for v0 in [1.4, 2.426]:
                m = 3.5

                def f(t, y):
                    pen = -y[0]
                    F = k * pen ** 1.5 * max(0.0, 1 + d * (-y[1])) if pen > 0 else 0.0
                    return [y[1], F / m - 9.81 * 0.0]

                def ev(t, y):
                    return y[0] - 1e-12
                ev.terminal = True; ev.direction = 1
                sol = solve_ivp(f, (0, 1.0), [0.0, -v0], events=ev, rtol=1e-10, atol=1e-13, max_step=1e-5)
                v1 = sol.y[1, -1]
                peak_pen = -sol.y[0].min()
                rows.append(dict(stiffness=k, damping=d, impact_velocity=v0, restitution=v1 / v0,
                                 peak_penetration_mm=peak_pen * 1000,
                                 hunt_crossley_estimate=1 - 2 * d * v0 / 3))
    pd.DataFrame(rows).to_csv(RES / 'sweeps' / 'contact_restitution.csv', index=False)
    print('restitution done')


# ----------------------------------------------------------------------------- Stage 2

def s2_job(args):
    from comparison import design, simulate, metrics
    kind, cid, k, label, overrides = args
    t0 = time.time()
    p, spring = design(kind, cid, k, max_torque=None)
    if kind == 'SEA':
        from actuators import spring_design
        spring = spring_design(k, 1.5 * p['peak_torque'])  # 50 % headroom for dynamic overshoot
    for key, val in overrides.get('p', {}).items():
        p[key] = val
        if key == 'rotor_inertia':
            p['reflected_inertia'] = p['ratio'] ** 2 * val + p['output_inertia']
    r = Robot(**overrides.get('robot', {}))
    res = {}
    series = {}
    for case in overrides.get('cases', ['drop', 'hop', 'crouch']):
        try:
            df, log, plant = simulate(case, kind, p, r=r, stiffness=k,
                                      max_deflection=spring['max_deflection'] if spring else None,
                                      bandwidth_hz=overrides.get('bandwidth', 30.0))
            m = metrics(df, case, kind, p, plant, r=r, spring=spring)
            res[case] = m
            if overrides.get('save_series'):
                series[case] = downsample(df, keep=('knee_torque', 'normal_force', 'phase_current', 'spring_torque'))
        except Exception as e:
            res[case] = dict(error=str(e))
    return dict(label=label, kind=kind, candidate=cid, stiffness=k, overrides={k_: v for k_, v in overrides.items() if k_ != 'save_series'},
                metrics=res, mass=(None if 'error' in res.get('drop', {}) else res.get('drop', res.get('hop', {})).get('actuator_mass_kg')),
                runtime_s=time.time() - t0, series=series, spring=spring)


def save_s2(results, name):
    out = RES / 'stage2'
    out.mkdir(parents=True, exist_ok=True)
    for r_ in results:
        for case, df in r_.pop('series', {}).items():
            df.to_csv(out / f"{r_['label']}_{case}.csv", index=False)
    jdump(results, out / f'{name}.json')


def screening():
    """Static screening of every catalogue entry against the Stage 1 envelope."""
    from actuators import load_catalog, convert_candidate, mass_budget
    summ = json.loads((RES / 'stage1' / 'summary.json').read_text())
    env = pd.read_csv(RES / 'stage1' / 'envelope.csv')
    need_peak = max(summ[c]['peak_torque_Nm'] for c in ['drop', 'hop', 'crouch'])
    need_speed = max(summ[c]['peak_speed_rad_s'] for c in ['drop', 'hop'])
    need_rms_hop = summ['hop']['rms_torque_Nm']
    need_hold = summ['crouch']['peak_torque_Nm']
    rows = []
    for c in load_catalog()['candidates']:
        p = convert_candidate(c)
        raw = c['raw']
        mass = raw.get('mass', [np.nan])[0] / 1000
        row = dict(id=c['id'], maker=c['maker'], type=c['type'], url=c['url'], mass_module_kg=mass,
                   peak_torque_Nm=raw.get('peak_torque', [np.nan])[0],
                   rated_torque_Nm=raw.get('rated_torque', raw.get('continuous_torque', [np.nan]))[0])
        reasons = []
        if mass + 0.03 > ACTUATOR_MASS_LIMIT:
            reasons.append('module mass exceeds budget')
        if row['peak_torque_Nm'] < need_peak:
            reasons.append(f'peak torque {row["peak_torque_Nm"]} < {need_peak:.1f} Nm required')
        if p.get('usable'):
            # torque available at the required operating points (voltage + current limits)
            ok_pts = []
            for w, tau in zip(env.knee_w, env.knee_torque):
                wm = p['ratio'] * w
                vmax = p['voltage'] / np.sqrt(3)
                imax = min(p['current_limit'], max((vmax - np.sign(tau) * p['ke'] * wm) / p['resistance'], 0))
                ok_pts.append(abs(tau) <= p['ratio'] * p['kt'] * p['gear_efficiency'] * imax - p['backdrive'] + 1e-9)
            row['envelope_points_feasible_pct'] = 100 * np.mean(ok_pts)
            row['no_load_speed_model_rad_s'] = p['no_load_speed_model']
            row['no_load_speed_published_rad_s'] = p['no_load_speed_published']
            row['reflected_inertia_kgm2'] = p['reflected_inertia']
            row['hop_rms_over_rated'] = need_rms_hop / p['rated_torque']
            row['crouch_over_rated'] = need_hold / p['rated_torque']
            if row['hop_rms_over_rated'] > 1.0:
                reasons.append('hop RMS torque above rated torque')
            if p['no_load_speed_model'] < need_speed * 1.2:
                reasons.append(f'speed margin: model no-load {p["no_load_speed_model"]:.1f} rad/s vs {need_speed:.1f} required')
        else:
            spd = raw.get('max_speed', raw.get('no_load_speed', [np.nan, '']))
            row['note'] = c['notes']
            if 'max_speed' in raw and 'rpm' in str(raw['max_speed'][1]):
                w = raw['max_speed'][0] * 2 * np.pi / 60
                if w < need_speed:
                    reasons.append(f'max speed {w:.1f} rad/s < {need_speed:.1f} rad/s required')
            if 'voltage_range' in raw:
                reasons.append('not rated for 48 V bus')
            reasons.append('incomplete electrical data')
        row['screening_result'] = 'PASS' if not reasons else 'MARGINAL' if all('speed margin' in x or 'RMS' in x for x in reasons) else 'REJECT'
        row['reasons'] = '; '.join(reasons)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(RES / 'stage2' / 'screening.csv', index=False)
    jdump(dict(peak_torque=need_peak, peak_speed=need_speed, hop_rms=need_rms_hop, crouch=need_hold), RES / 'stage2' / 'requirements.json')
    print(df[['id', 'screening_result', 'reasons']].to_string())


def comparison_a():
    """Architecture isolation: same motor (AK80-9 V3), same ratio, QDD vs SEA stiffness."""
    jobs = [('QDD', 'AK80-9_V3_KV100', None, 'A_QDD', dict(save_series=True))]
    for k in [75., 150., 300., 600., 1200.]:
        jobs.append(('SEA', 'AK80-9_V3_KV100', k, f'A_SEA_k{int(k)}', dict(save_series=(k == 300.))))
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(s2_job, jobs))
    save_s2(res, 'comparison_A')
    print('comparison A done')


def comparison_b():
    """Optimised comparison: each architecture may use any screened motor and its own spring."""
    jobs = []
    for cid in ['AK80-9_V3_KV100', 'AK70-9_V3_KV60', 'AK80-8_KV60', 'AK70-10_KV100']:
        jobs.append(('QDD', cid, None, f'B_QDD_{cid}', dict(save_series=(cid == 'AK70-9_V3_KV60'))))
    for cid in ['AK80-9_V3_KV100', 'AK70-9_V3_KV60', 'AK80-8_KV60', 'AK60-39_V3_KV80']:
        for k in [150., 300., 600.]:
            jobs.append(('SEA', cid, k, f'B_SEA_{cid}_k{int(k)}', dict(save_series=False)))
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(s2_job, jobs))
    save_s2(res, 'comparison_B')
    print('comparison B done')


def sensitivity():
    base = 'AK70-9_V3_KV60'
    jobs = []
    for f in [0.5, 1.5]:
        jobs.append(('QDD', base, None, f'S_QDD_rotorJ_x{f}', dict(p=dict(rotor_inertia=866.307e-7 * f), cases=['drop', 'hop'])))
    for eta in [0.80, 0.97]:
        jobs.append(('QDD', base, None, f'S_QDD_eta{eta}', dict(p=dict(gear_efficiency=eta), cases=['drop', 'hop'])))
    for k in [5e4, 1.5e6]:
        jobs.append(('QDD', base, None, f'S_QDD_ground{int(k)}', dict(robot=dict(ground_stiffness=k), cases=['drop', 'hop'])))
        jobs.append(('SEA', base, 300., f'S_SEA300_ground{int(k)}', dict(robot=dict(ground_stiffness=k), cases=['drop', 'hop'])))
    for bw in [15.0, 60.0]:
        jobs.append(('SEA', base, 300., f'S_SEA300_bw{int(bw)}', dict(bandwidth=bw, cases=['drop', 'hop'])))
    jobs.append(('QDD', base, None, 'S_QDD_fixed_hip', dict(robot=dict(hip_mode='fixed'))))
    jobs.append(('SEA', base, 300., 'S_SEA300_fixed_hip', dict(robot=dict(hip_mode='fixed'))))
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(s2_job, jobs))
    save_s2(res, 'sensitivity')
    print('sensitivity done')


if __name__ == '__main__':
    what = sys.argv[1:] or ['stage1', 'stage2']
    t0 = time.time()
    if 'stage1' in what:
        stage1_baselines(); stage1_sweeps(); restitution_study()
    if 'sweeps' in what:
        stage1_sweeps(); restitution_study()
    if 'stage2' in what or 'screening' in what:
        (RES / 'stage2').mkdir(parents=True, exist_ok=True); screening()
    if 'stage2' in what or 'A' in what:
        comparison_a()
    if 'stage2' in what or 'B' in what:
        comparison_b()
    if 'stage2' in what or 'sens' in what:
        sensitivity()
    print(f'total {time.time()-t0:.0f} s')
