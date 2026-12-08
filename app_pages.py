"""Page functions of the Streamlit application (app.py is the entry point).

Ten pages (brief section 26). Heavy studies are precomputed by scripts/run_studies.py into
results/ and loaded here; interactive runs are cached and bounded in duration.
"""
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from config import (Robot, Limits, CLIENT_FIELDS, BUS_VOLTAGE, PROJECT_PHASE_CURRENT, ACTUATOR_MASS_LIMIT,
                    DROP_CLEARANCE, HOP_APEX, CROUCH_HEIGHT, CROUCH_DURATION)
import inverse_dynamics as s1
from inverse_dynamics import MotionParams
from physics import points, knee_for_hip_height, static_crouch, hip_map
import visualization as vz

ROOT = Path(__file__).resolve().parent
RES = ROOT / 'results'


# ----------------------------------------------------------------------------- helpers

def md(name):
    p = ROOT / name
    return p.read_text() if p.exists() else f'*{name} not found*'


def load_json(rel):
    p = RES / rel
    return json.loads(p.read_text()) if p.exists() else None


def load_csv(rel):
    p = RES / rel
    return pd.read_csv(p) if p.exists() else None


@st.cache_data(show_spinner=False, max_entries=24)
def stage1_run(case, robot_kw, motion_kw):
    r = Robot(**robot_kw)
    mp = MotionParams(**motion_kw)
    df, log = s1.run_case(case, r, mp)
    s = s1.summarize(df, case, r, mp=mp)
    return df, s


@st.cache_data(show_spinner=False, max_entries=12)
def stage2_run(case, kind, cid, k, robot_kw, motion_kw, eta, bw, crouch_duration):
    from comparison import design, simulate, metrics
    from actuators import spring_design
    p, spring = design(kind, cid, k, gear_efficiency=eta)
    if kind == 'SEA':
        spring = spring_design(k, 1.5 * p['peak_torque'])
    r = Robot(**robot_kw)
    mp = MotionParams(**motion_kw)
    df, log, plant = simulate(case, kind, p, r=r, mp=mp, stiffness=k,
                              max_deflection=spring['max_deflection'] if spring else None,
                              bandwidth_hz=bw, crouch_duration=crouch_duration)
    m = metrics(df, case, kind, p, plant, r=r, mp=mp, spring=spring)
    return df, m, {k_: v for k_, v in p.items() if k_ not in ('provenance',)}


@st.cache_data(show_spinner=False, max_entries=8)
def gif(frames_key, dfs, labels, title, hip_mode):
    return vz.animate(dfs, Robot(hip_mode=hip_mode), title=title, labels=labels)


def metric_table(d, keys=None):
    rows = [(k, v) for k, v in d.items() if (keys is None or k in keys) and not isinstance(v, (list, dict))]
    return pd.DataFrame(rows, columns=['quantity', 'value']).astype(str)


# ----------------------------------------------------------------------------- pages

def page_overview():
    st.title('Maiden legged robot: knee actuator selection (QDD vs SEA)')
    st.markdown('**Objective.** Decide, with quantitative evidence, whether a quasi-direct-drive (QDD) or a series '
                'elastic actuator (SEA) is the better knee actuator for the rail-constrained single leg, '
                'for a 0.30 m drop landing, continuous hopping at 0.10 m apex and a 60 s crouch at 0.18 m hip height.')
    c1, c2 = st.columns([1, 1.3])
    with c1:
        st.pyplot(vz.robot_schematic(Robot()))
    with c2:
        st.subheader('Fixed client requirements (brief section 4)')
        r = Robot()
        st.dataframe(pd.DataFrame([(k, getattr(r, k)) for k in CLIENT_FIELDS] + [
            ('DC bus voltage [V]', BUS_VOLTAGE), ('phase current limit [A]', PROJECT_PHASE_CURRENT),
            ('max knee actuator mass [kg]', ACTUATOR_MASS_LIMIT), ('ambient [°C]', '25-40'),
            ('drop: initial foot clearance [m]', DROP_CLEARANCE), ('hop apex [m]', HOP_APEX),
            ('crouch: hip height [m] / duration [s]', f'{CROUCH_HEIGHT} / {CROUCH_DURATION}')],
            columns=['parameter', 'value']).astype(str), hide_index=True)
        st.warning('The original Maiden task document was not available to this investigation; requirements were '
                   'taken from the execution brief and must be re-checked against the original.')
    st.subheader('Status')
    ver = load_json('verification.json')
    if ver:
        st.write(f"Verification: **{sum(v['passed'] for v in ver)} of {len(ver)}** independent checks pass (page 7).")
    dec = ROOT / 'documents' / 'decision_memo.md'
    if dec.exists():
        st.subheader('Key conclusion')
        txt = dec.read_text()
        start = txt.find('## 1.')
        st.markdown(txt[start:txt.find('## 2.')] if start >= 0 else txt[:1500])
    st.info('Use the sidebar to move between pages: model → Stage 1 (actuator-free requirements) → studies → '
            'actuator library → Stage 2 comparison → verification → theory → decision → working log.')


def page_model():
    st.title('Robot model')
    col1, col2 = st.columns([1, 1])
    with col1:
        mode = st.radio('Hip posture strategy (ASSUMPTION, not a client value)', ['foot_under_hip', 'fixed'],
                        format_func=lambda m: {'foot_under_hip': 'Foot rolls under the hip (default)', 'fixed': 'Fixed thigh angle (legacy)'}[m])
        a = st.slider('Fixed thigh angle α [rad] (only for "fixed")', 0.3, 1.2, 0.65, 0.05)
        z = st.slider('Hip height z [m]', 0.14, 0.42, 0.30, 0.01)
        r = Robot(hip_mode=mode, fixed_hip_angle=a)
        q = knee_for_hip_height(z, r)
        if q is None:
            st.error('Posture unreachable for this hip height (rejected explicitly, not clipped).')
        else:
            p = points(z, q, r)
            st.pyplot(vz.robot_schematic(r, z))
            al = hip_map(q, r)[0]
            st.write(f'q = {q:.3f} rad, α = {al:.3f} rad, β = {al+q:.3f} rad, knee height = {p["knee"][1]*1000:.1f} mm, '
                     f'foot x = {p["foot"][0]*1000:.1f} mm, CoM z = {p["com"][1]:.4f} m')
            fl = __import__('physics').feasibility(z, q, 0, 0, 0, r, Limits())
            bad = [k for k, v in fl.items() if v]
            (st.error if bad else st.success)('Feasibility: ' + (', '.join(bad) if bad else 'all geometric limits satisfied'))
    with col2:
        st.subheader('Coordinates and conventions')
        st.markdown(r'''
* $u=[z,\alpha,q]$: hip height, thigh angle from downward vertical, relative knee angle; $\beta=\alpha+q$.
* Positive angles rotate a downward link towards $+x$. Knee flexion is $q<0$.
* Ideal hip enforces $\alpha=h(q)$; the rail is **passive** (no vertical actuator).
* Foot centre: $x_f=L_1\sin\alpha+L_2\sin\beta$, $z_f=z-L_1\cos\alpha-L_2\cos\beta$; contact point $=(x_f, z_f-r_f)$.
* Equations: $M(u)\ddot u+c(u,\dot u)+g(u)=[0,\tau_h,\tau_k]^T+J^T F$ (SymPy-verified, page 7).
''')
        st.subheader('Mass and inertia (CLIENT)')
        r0 = Robot()
        st.dataframe(pd.DataFrame(dict(body=['body', 'thigh', 'shank', 'foot'],
                                       mass_kg=[r0.body_mass, r0.thigh_mass, r0.shank_mass, r0.foot_mass],
                                       inertia_kgm2=['- (translates only)', r0.thigh_inertia, r0.shank_inertia, f'{r0.foot_inertia:.1e} (ASSUMED solid sphere)'])).astype(str), hide_index=True)
        st.subheader('Ground contact (ASSUMED, Hunt-Crossley)')
        st.markdown(r'''$F_n = k\,\delta^{3/2}\max(0,1+d\,\dot\delta)$, $F_x=-\mu F_n\tanh(v_{x,P}/v_s)$, with $v_{x,P}$ the slip velocity
of the sphere's contact point (includes $r_f\dot\beta$).

| symbol | value | unit | meaning |
|---|---|---|---|
| $k$ | 1.5e5 | N/m$^{3/2}$ | Hertz sphere-on-plane, $k=\tfrac43E^*\sqrt{r_f}$ → $E^*\approx0.8$ MPa (soft rubber pad) |
| $d$ | 0.6 | s/m | Hunt-Crossley damping factor |
| $\mu$ | 0.7 | – | Coulomb friction (rubber on floor) |
| $v_s$ | 0.03 | m/s | friction regularisation speed |
''')


def stage1_controls(prefix):
    c = st.columns(4)
    case = c[0].selectbox('Test', ['drop', 'hop', 'crouch'], key=prefix + 'case')
    mode = c[1].selectbox('Hip posture', ['foot_under_hip', 'fixed'], key=prefix + 'mode')
    k = c[2].select_slider('Contact stiffness k [N/m^1.5]', [3e4, 7e4, 1.5e5, 5e5, 1.5e6], 1.5e5, key=prefix + 'k')
    d = c[3].select_slider('Contact damping d [s/m]', [0.2, 0.4, 0.6, 1.0, 1.5], 0.6, key=prefix + 'd')
    c = st.columns(4)
    mot = {}
    if case == 'drop':
        mot['touchdown_height'] = c[0].slider('Touchdown hip height [m]', 0.28, 0.36, 0.32, 0.01, key=prefix + 'td')
        mot['drop_stroke'] = c[1].slider('Planned landing stroke [m]', 0.04, 0.14, 0.12, 0.01, key=prefix + 'st')
        mot['force_ramp'] = c[2].slider('Support-force ramp [s]', 0.0, 0.03, 0.01, 0.005, key=prefix + 'ramp')
    elif case == 'hop':
        mot['touchdown_height'] = c[0].slider('Touchdown/takeoff hip height [m]', 0.28, 0.36, 0.32, 0.01, key=prefix + 'td')
        mot['hop_stroke'] = c[1].slider('Stance compression [m]', 0.04, 0.12, 0.08, 0.005, key=prefix + 'hst')
        mot['hop_count'] = c[2].slider('Flights', 5, 10, 8, key=prefix + 'n')
    else:
        mot['crouch_duration'] = c[0].slider('Duration [s]', 5.0, 60.0, 60.0, 5.0, key=prefix + 'dur')
    a = c[3].slider('Fixed thigh angle [rad]', 0.45, 1.0, 0.65, 0.05, key=prefix + 'a') if mode == 'fixed' else 0.65
    return case, dict(hip_mode=mode, ground_stiffness=k, ground_damping=d, fixed_hip_angle=a), mot


def page_stage1():
    st.title('Stage 1: actuator-independent mechanical requirements')
    st.caption('The knee is an ideal, unlimited torque source. No motor, gear, spring, current, voltage or thermal '
               'parameter is used on this page.')
    case, rk, mk = stage1_controls('s1')
    st.markdown('**Acceptance criteria.** Drop: no rebound flight, no geometric/penetration violation, recovers to 0.30 m. '
                'Hop: ≥ 5 consecutive flights with BOTH foot-clearance apex (leg in landing posture) and CoM rise from liftoff ≥ 0.10 m. '
                'Crouch: hip at 0.18 m for 60 s.')
    if st.button('Run Stage 1 simulation', type='primary'):
        with st.spinner('Integrating the passive-rail model with event-located contact phases...'):
            try:
                st.session_state['s1'] = (case, rk, stage1_run(case, rk, mk))
            except Exception as e:
                st.error(f'Simulation failed: {e}')
    if 's1' not in st.session_state:
        st.info('Showing the precomputed baseline (foot under hip, default parameters). Press Run to compute your own case.')
        df = load_csv(f'stage1/{case}.csv')
        summ = (load_json('stage1/summary.json') or {}).get(case, {})
        if df is None:
            return
        rk = dict(hip_mode='foot_under_hip')
    else:
        case, rk, (df, summ) = st.session_state['s1']
    st.subheader(f'Result: {case}')
    cols = st.columns(4)
    cols[0].metric('Peak knee torque', f"{summ.get('peak_torque_Nm', np.nan):.1f} Nm")
    cols[1].metric('RMS knee torque', f"{summ.get('rms_torque_Nm', np.nan):.1f} Nm")
    cols[2].metric('Peak knee speed', f"{summ.get('peak_speed_rad_s', np.nan):.1f} rad/s")
    cols[3].metric('Peak ground force', f"{summ.get('peak_ground_force_N', np.nan):.0f} N")
    if case == 'hop':
        ok = summ.get('hop_requirement_met')
        (st.success if ok else st.error)(f"Hop acceptance: {summ.get('max_consecutive_hops_at_or_above_0p10')} consecutive valid hops "
                                         f"(frequency {summ.get('hop_frequency_Hz', 0):.2f} Hz)")
        if 'flights' in summ:
            st.dataframe(pd.DataFrame(summ['flights']).round(4), hide_index=True)
    if summ.get('constraint_violations'):
        st.warning(f"Constraint flags (samples): {summ['constraint_violations']}")
    with st.expander('All summary values'):
        st.dataframe(metric_table(summ), hide_index=True)
    figs = vz.stage1_figures(df)
    for a, b in [('position', 'knee_angle'), ('knee_velocity', 'knee_accel'), ('knee_torque', 'grf'),
                 ('knee_reaction', 'power'), ('work', 'energy')]:
        c1, c2 = st.columns(2)
        c1.plotly_chart(figs[a], width='stretch'); c2.plotly_chart(figs[b], width='stretch')
    st.plotly_chart(figs['torque_speed'], width='stretch')
    st.download_button('Export Stage 1 time history (CSV)', df.to_csv(index=False), f'stage1_{case}.csv')
    if st.button('Animate this Stage 1 motion'):
        with st.spinner('Rendering animation...'):
            st.image(gif(f's1{case}{rk}', [df], [f'Stage 1 {case}'], f'Stage 1 {case}', rk.get('hip_mode', 'foot_under_hip')))
    st.subheader('Analytical benchmarks')
    r = Robot(**rk)
    m = r.total_mass
    eq = static_crouch(CROUCH_HEIGHT, r)
    st.dataframe(pd.DataFrame([
        ('free-fall time to impact [s]', np.sqrt(2 * DROP_CLEARANCE / r.gravity)),
        ('impact velocity [m/s]', np.sqrt(2 * r.gravity * DROP_CLEARANCE)),
        ('energy released [J]', m * r.gravity * DROP_CLEARANCE),
        ('momentum before impact [kg m/s]', m * np.sqrt(2 * r.gravity * DROP_CLEARANCE)),
        ('static penetration (mg/k)^(2/3) [mm]', 1000 * eq['delta']),
        ('static crouch knee torque [Nm]', eq['tau_knee']),
        ('constant-deceleration landing force over the stroke (ideal) [N]', m * (r.gravity + 2 * r.gravity * DROP_CLEARANCE / 2 / 0.12)),
    ], columns=['benchmark', 'value']).round(4).astype(str), hide_index=True)


def page_studies():
    st.title('Trajectory and sensitivity studies (Stage 1)')
    sw = load_csv('sweeps/stage1_sweeps.csv')
    if sw is None:
        st.error('results/sweeps/stage1_sweeps.csv missing: run scripts/run_studies.py stage1'); return
    import plotly.express as px
    d = sw[(sw.study == 'drop_stroke') & sw.valid]
    st.subheader('Drop: landing stroke and touchdown posture')
    c1, c2 = st.columns(2)
    c1.plotly_chart(px.line(d, x='drop_stroke', y='peak_torque_Nm', color='touchdown_height', markers=True,
                            labels=dict(drop_stroke='planned stroke [m]', peak_torque_Nm='peak knee torque [Nm]', touchdown_height='touchdown z [m]'),
                            title='Peak knee torque vs planned stroke'), width='stretch')
    c2.plotly_chart(px.line(d, x='drop_stroke', y='min_hip_height_m', color='touchdown_height', markers=True,
                            labels=dict(drop_stroke='planned stroke [m]', min_hip_height_m='minimum hip height [m]'),
                            title='Actual minimum hip height (dynamic stopping distance)'), width='stretch')
    st.caption('Planned stroke is not the dynamic stopping distance: the impact transient adds 5-10 mm. Rows with '
               'penetration flags exceed the 10 mm pad-compression limit (Hertz small-strain validity).')
    st.dataframe(d[['touchdown_height', 'drop_stroke', 'peak_torque_Nm', 'peak_speed_rad_s', 'peak_ground_force_N', 'min_hip_height_m',
                    'min_knee_height_m', 'max_penetration_m', 'constraint_violations']].round(4), hide_index=True)
    st.subheader('Contact stiffness and damping (drop)')
    d = sw[(sw.study == 'contact') & sw.valid]
    c1, c2 = st.columns(2)
    c1.plotly_chart(px.line(d, x='ground_stiffness', y='peak_ground_force_N', color='ground_damping', log_x=True, markers=True,
                            title='Peak ground force vs contact stiffness'), width='stretch')
    c2.plotly_chart(px.line(d, x='ground_stiffness', y='peak_torque_Nm', color='ground_damping', log_x=True, markers=True,
                            title='Peak knee torque vs contact stiffness'), width='stretch')
    rs = load_csv('sweeps/contact_restitution.csv')
    if rs is not None:
        st.plotly_chart(px.line(rs, x='damping', y='restitution', color='stiffness', line_dash='impact_velocity', markers=True,
                                title='Effective coefficient of restitution of the contact law (3.5 kg point mass)'), width='stretch')
    st.subheader('Hip posture strategy')
    d = sw[(sw.study == 'hip')].copy()
    d['posture'] = np.where(d.hip_mode == 'fixed', 'fixed α=' + d.fixed_hip_angle.astype(str), 'foot under hip')
    st.dataframe(d[['test', 'posture', 'valid', 'peak_torque_Nm', 'rms_torque_Nm', 'peak_speed_rad_s', 'min_knee_height_m',
                    'max_slip_speed_m_s', 'constraint_violations']].round(4), hide_index=True)
    st.subheader('Friction (drop)')
    d = sw[(sw.study == 'friction') & sw.valid]
    st.plotly_chart(px.line(d, x='friction', y='peak_torque_Nm', color='hip_mode', markers=True, title='Peak knee torque vs friction coefficient'),
                    width='stretch')
    st.subheader('Hopping cadence (stance compression and touchdown height)')
    d = sw[(sw.study == 'hop_cadence')]
    st.dataframe(d[['touchdown_height', 'hop_stroke', 'valid', 'hop_requirement_met', 'hop_frequency_Hz', 'peak_torque_Nm', 'rms_torque_Nm',
                    'peak_speed_rad_s', 'positive_work_J', 'absorbed_work_J', 'constraint_violations']].round(3), hide_index=True)
    c1, c2 = st.columns(2)
    c1.plotly_chart(px.scatter(d, x='hop_frequency_Hz', y='peak_torque_Nm', color='touchdown_height', size='hop_stroke',
                               title='Hop cadence vs peak torque (feasibility map)'), width='stretch')
    c2.plotly_chart(px.scatter(d, x='hop_frequency_Hz', y='rms_torque_Nm', color='touchdown_height', size='hop_stroke',
                               title='Hop cadence vs RMS torque'), width='stretch')
    leg = load_json('stage1/summary.json') or {}
    if 'drop_legacy' in leg:
        st.subheader('Rejected legacy strategy (time-scheduled knee prescription)')
        st.dataframe(pd.DataFrame({k: {kk: vv for kk, vv in leg[k].items() if not isinstance(vv, (list, dict))}
                                   for k in ['drop_legacy', 'drop', 'hop_legacy', 'hop']}).astype(str))


def page_library():
    st.title('Commercial actuator library')
    from actuators import load_catalog, convert_candidate, spring_design
    cat = load_catalog()
    scr = load_csv('stage2/screening.csv')
    if scr is not None:
        st.subheader('Screening against the Stage 1 envelope')
        st.dataframe(scr, hide_index=True)
    ids = [c['id'] for c in cat['candidates']]
    cid = st.selectbox('Candidate', ids, index=ids.index('AK70-9_V3_KV60'))
    c = next(x for x in cat['candidates'] if x['id'] == cid)
    st.markdown(f"**{c['maker']}**, {c['type']}  \nSource: [{c['url']}]({c['url']}) ({c['section']})  \n{c['notes']}")
    c1, c2 = st.columns(2)
    with c1:
        st.subheader('Raw manufacturer values')
        st.dataframe(pd.DataFrame([(k, v[0], v[1]) for k, v in c['raw'].items()], columns=['field', 'value', 'unit/notes']).astype(str), hide_index=True)
    with c2:
        st.subheader('Converted simulation inputs')
        eta = st.slider('Gear efficiency η (ASSUMED)', 0.75, 0.98, 0.90, 0.01)
        p = convert_candidate(c, gear_efficiency=eta)
        if not p.get('usable'):
            st.warning(f"Not convertible (missing {p.get('missing')}); screened from published values only.")
        else:
            st.dataframe(pd.DataFrame([(k, *v) for k, v in p['provenance'].items()], columns=['parameter', 'status', 'value / equation', 'source']), hide_index=True)
            st.json(p['checks'])
    st.subheader('SEA spring sizing (DERIVED from strain energy)')
    s = cat['sea_spring_material']
    st.markdown(rf"$m_s=\rho E\,\tau_{{max}}^2/(\eta_u\sigma^2 k)$ with ρ={s['density'][0]} kg/m³, E={s['youngs_modulus'][0]:.0e} Pa, "
                rf"σ={s['allowable_stress'][0]:.0e} Pa, η_u={s['energy_utilisation'][0]} (ASSUMED). {s['reference']}")
    ks = np.array([50, 75, 100, 150, 200, 300, 450, 600, 900, 1200])
    tm = st.slider('Spring design torque [Nm]', 15.0, 60.0, 43.8, 0.5)
    st.dataframe(pd.DataFrame([dict(k_Nm_per_rad=k, **{kk: round(v, 4) for kk, v in spring_design(k, tm).items()}) for k in ks]), hide_index=True)


def page_stage2():
    st.title('Stage 2: QDD vs SEA with real actuator models')
    st.caption('Both architectures run the same event-synchronised motion laws, robot, contact, initial conditions and '
               'acceptance criteria. Requested torque ≠ achieved torque: saturation and compliance are simulated.')
    tabA, tabB, tabRun = st.tabs(['Comparison A: architecture isolation', 'Comparison B: optimised designs', 'Interactive run'])
    with tabA:
        res = load_json('stage2/comparison_A.json')
        if res:
            st.markdown('Same motor (CubeMars AK80-9 V3, 9:1). SEA adds only a series torsion spring (stiffness swept), '
                        'spring designed for 1.5× motor peak torque.')
            st.dataframe(summary_table(res), hide_index=True)
            show_series('A_QDD', 'A_SEA_k300')
            anim = ROOT / 'results' / 'animations'
            gifs = sorted(anim.glob('qdd_vs_sea_*.gif')) if anim.exists() else []
            if gifs:
                st.subheader('Pre-rendered animations: QDD (left) vs SEA k = 300 (right)')
                pick = st.selectbox('Test', [g.stem.replace('qdd_vs_sea_', '') for g in gifs], key='anim_pick')
                st.image(str(anim / f'qdd_vs_sea_{pick}.gif'))
    with tabB:
        res = load_json('stage2/comparison_B.json')
        if res:
            st.dataframe(summary_table(res), hide_index=True)
            show_series('B_QDD_AK70-9_V3_KV60', None)
        sens = load_json('stage2/sensitivity.json')
        if sens:
            st.subheader('Sensitivity of Stage 2 results')
            st.dataframe(summary_table(sens), hide_index=True)
    with tabRun:
        stage2_interactive()


def summary_table(res):
    rows = []
    for x in res:
        row = dict(design=x['label'], arch=x['kind'], motor=x['candidate'], k_Nm_rad=x['stiffness'], mass_kg=x.get('mass'))
        for case in ['drop', 'hop', 'crouch']:
            m = x['metrics'].get(case)
            if not m:
                continue
            if 'error' in m:
                row[f'{case}_error'] = m['error']; continue
            if case == 'drop':
                row.update(drop_ok=m.get('landing_success'), drop_peak_tau=m['peak_knee_torque_Nm'], drop_peak_GRF=m['peak_ground_force_N'],
                           drop_impact_GRF_20ms=m.get('impact_force_20ms_N'), drop_Isat_s=m['current_saturation_time_s'],
                           drop_min_hip=m['min_hip_height_m'], drop_recovered_10mm=m.get('recovered_within_10mm'))
            if case == 'hop':
                row.update(hop_ok=m.get('hop_requirement_met'), hop_valid=m.get('max_consecutive_valid_hops'), hop_peak_tau=m['peak_knee_torque_Nm'],
                           hop_rms_I=m['rms_current_A'], hop_E_per_hop=m.get('steady_electrical_energy_per_hop_J'),
                           hop_Cu_per_hop=m.get('steady_copper_energy_per_hop_J'), hop_Isat_s=m['current_saturation_time_s'])
            if case == 'crouch':
                row.update(crouch_err_mm=1000 * m['crouch_max_height_error_m'], crouch_I=m['crouch_mean_current_A'],
                           crouch_Cu_60s=m['crouch_copper_energy_60s_J'], crouch_I_ok=m['continuous_current_ok'])
            if 'peak_spring_deflection_rad' in m:
                row[f'{case}_defl'] = m['peak_spring_deflection_rad']
                row[f'{case}_travel_exceeded'] = m['spring_travel_exceeded']
        rows.append(row)
    df = pd.DataFrame(rows)
    return df.round(3).astype(str)


def show_series(qdd_label, sea_label):
    case = st.selectbox('Test case for plots', ['drop', 'hop', 'crouch'], key=f'ser{qdd_label}')
    dfs = {}
    for lab in [qdd_label, sea_label]:
        if lab:
            d = load_csv(f'stage2/{lab}_{case}.csv')
            if d is not None:
                dfs[lab] = d
    if not dfs:
        st.info('No stored time series for this selection; use the Interactive run tab.'); return
    ref = load_csv(f'stage1/{case}.csv')
    figs = vz.compare_figures(dfs, ref)
    keys = list(figs)
    for i in range(0, len(keys), 2):
        c = st.columns(2)
        for j, k in enumerate(keys[i:i + 2]):
            c[j].plotly_chart(figs[k], width='stretch', key=f'{qdd_label}{case}{k}')


def stage2_interactive():
    from actuators import load_catalog
    ids = [c['id'] for c in load_catalog()['candidates'] if 'phase_to_phase_resistance' in c['raw']]
    case = st.selectbox('Test', ['drop', 'hop', 'crouch'], key='s2case')
    c1, c2 = st.columns(2)
    with c1:
        st.subheader('QDD')
        qid = st.selectbox('Motor module', ids, index=ids.index('AK70-9_V3_KV60'), key='qid')
        qeta = st.slider('Gear efficiency', 0.75, 0.98, 0.90, 0.01, key='qeta')
    with c2:
        st.subheader('SEA')
        sid = st.selectbox('Motor module', ids, index=ids.index('AK70-9_V3_KV60'), key='sid')
        k = st.select_slider('Spring stiffness [Nm/rad]', [75., 150., 300., 600., 1200.], 300., key='sk')
        seta = st.slider('Gear efficiency', 0.75, 0.98, 0.90, 0.01, key='seta')
        bw = st.select_slider('Torque-loop bandwidth target [Hz]', [15., 30., 60.], 30., key='sbw')
    mode = st.selectbox('Hip posture', ['foot_under_hip', 'fixed'], key='s2mode')
    dur = 20.0 if case == 'crouch' and not st.checkbox('Full 60 s crouch (slower)', key='full60') else (60.0 if case == 'crouch' else None)
    if st.button('Run comparison', type='primary'):
        with st.spinner('Simulating QDD and SEA (10-60 s)...'):
            try:
                st.session_state['s2'] = (case, mode,
                                          stage2_run(case, 'QDD', qid, None, dict(hip_mode=mode), {}, qeta, 30.0, dur),
                                          stage2_run(case, 'SEA', sid, k, dict(hip_mode=mode), {}, seta, bw, dur))
            except Exception as e:
                st.error(f'Simulation failed: {e}')
    if 's2' in st.session_state:
        case, mode, (dq, mq, pq), (ds, ms, ps) = st.session_state['s2']
        st.dataframe(pd.DataFrame({'QDD': {k_: str(v) for k_, v in mq.items()}, 'SEA': {k_: str(v) for k_, v in ms.items()}}))
        ref = load_csv(f'stage1/{case}.csv') if mode == 'foot_under_hip' else None
        figs = vz.compare_figures({'QDD': dq, 'SEA': ds}, ref)
        for i, kf in enumerate(figs):
            st.plotly_chart(figs[kf], width='stretch', key=f'int{kf}')
        cap = {}
        cap.update(vz.capability_curve(pq, 'QDD capability'))
        st.plotly_chart(vz.torque_speed(dq.rename(columns={'motor_w_out': 'knee_w_'}).assign(knee_w=dq.knee_w), 'QDD operating points vs capability', cap),
                        width='stretch')
        cap = vz.capability_curve(ps, 'SEA motor capability')
        st.plotly_chart(vz.torque_speed(ds.assign(knee_w=ds.motor_w_out, knee_torque=ds.spring_torque), 'SEA gearbox-output operating points vs capability', cap),
                        width='stretch')
        c1, c2 = st.columns(2)
        c1.download_button('Export QDD CSV', dq.to_csv(index=False), f'qdd_{case}.csv')
        c2.download_button('Export SEA CSV', ds.to_csv(index=False), f'sea_{case}.csv')
        if st.button('Animate QDD and SEA side by side'):
            with st.spinner('Rendering...'):
                st.image(gif(f's2{case}{mode}{len(dq)}{len(ds)}', [dq, ds], ['QDD', 'SEA'], f'{case}: QDD vs SEA', mode))


def page_verification():
    st.title('Verification and validation')
    ver = load_json('verification.json')
    if ver:
        df = pd.DataFrame(ver)
        st.metric('Checks passed', f"{int(df.passed.sum())} / {len(df)}")
        st.dataframe(df.astype(str), hide_index=True)
    else:
        st.error('results/verification.json missing: run python verification/checks.py')
    st.markdown(md('verification/README.md'))
    st.subheader('Isaac Sim')
    st.markdown(md('isaac_sim/README.md'))


def page_theory():
    st.title('Theory and references')
    st.markdown(md('THEORY.md'))


def page_decision():
    st.title('Engineering decision')
    st.markdown(md('documents/decision_memo.md'))


def page_log():
    st.title('Engineering working log')
    st.markdown(md('working_log.md'))


