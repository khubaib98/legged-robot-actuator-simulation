"""Stage 1: actuator-independent mechanical requirement analysis.

The knee is an ideal, unlimited torque source. No motor, gear, spring, current,
voltage or thermal parameter appears in this module.

Motion strategy (see STAGED_METHOD.md for the reasoning and the rejected legacy method)
------------------------------------------------------------------------------------
The motion is designed in task space (hip height) and synchronised with contact
events. In each phase a desired body acceleration zdd_d is chosen by a simple,
physically interpretable law, and the knee torque that realises it is obtained by
model-based inverse dynamics:

  flight  : the knee follows a posture reference q_ref(t) (quintic). The knee torque is
            the partially prescribed inverse dynamics (passive rail row solved for zdd).
  stance  : zdd_d from an energy (constant-deceleration) law; the knee acceleration
            follows from the rigid-foot leg kinematics z = z_foot + l(q), and the torque
            from the rigid-foot constrained inverse dynamics. The plant itself keeps the
            compliant Hunt-Crossley contact, so impact transients are not hidden.

The resulting closed-loop motion is integrated with SciPy (LSODA, event-located phase
switches). The ideal knee torque history is the Stage 1 requirement.
The legacy method (time-scheduled polynomial knee prescription) is kept in
`legacy_prescribed` for comparison only; it produces a stiff, non-credible landing.
"""
from dataclasses import dataclass, asdict
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from config import Robot, Limits, DROP_CLEARANCE, HOP_APEX, CROUCH_HEIGHT, CROUCH_DURATION
from physics import (reduced_matrices, inverse_knee, forward_accel, leg_height,
                     knee_for_hip_height, points, contact_forces, mechanical_energy,
                     knee_reaction, com_state, static_crouch, feasibility, hip_angle, hip_map)


@dataclass
class MotionParams:
    """Motion-design parameters (ASSUMED, swept in trajectory studies)."""
    touchdown_height: float = 0.32   # m hip height at first contact (leg posture in flight)
    drop_stroke: float = 0.12        # m planned hip travel from touchdown to stop (drop); chosen from the stroke sweep
    stand_height: float = 0.30       # m hip height the robot recovers to after landing
    force_ramp: float = 0.010        # s ramp of the commanded support force after touchdown
    recover_frequency: float = 1.5   # Hz natural frequency of the recovery/hold law
    hop_apex_target: float = 0.11    # m controller target for foot-clearance apex (0.01 m margin)
    hop_com_target: float = 0.105    # m controller target for CoM rise after liftoff (0.005 m margin)
    hop_stroke: float = 0.08         # m stance compression below touchdown height (hop)
    hop_count: int = 8               # flights to simulate
    swing_time: float = 0.08         # s posture reset after liftoff
    apex_gain: float = 0.8           # step-to-step energy regulation gain [-]
    crouch_height: float = CROUCH_HEIGHT
    crouch_duration: float = CROUCH_DURATION
    hold_frequency: float = 3.0      # Hz stiffness of the crouch hold law


COLUMNS = ['time', 'phase', 'hip_z', 'hip_v', 'hip_acc', 'knee_q', 'knee_w', 'knee_acc',
           'hip_angle', 'foot_x', 'foot_z', 'foot_clearance', 'com_z', 'com_v',
           'knee_torque', 'hip_torque', 'normal_force', 'tangential_force', 'penetration',
           'slip_velocity', 'knee_reaction_x', 'knee_reaction_z', 'knee_power', 'hip_power',
           'kinetic_energy', 'potential_energy', 'contact', 'knee_height']


# ----------------------------------------------------------------------------- helpers

def quintic(t, T, p0, v0, p1, v1=0.0, a0=0.0, a1=0.0):
    """Quintic polynomial with position/velocity/acceleration boundary conditions.
    Returns (p, v, a) at time t (clamped to [0, T])."""
    s = min(max(t, 0.0), T)
    Mx = np.array([[0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 1, 0], [0, 0, 0, 2, 0, 0],
                   [T**5, T**4, T**3, T**2, T, 1], [5*T**4, 4*T**3, 3*T**2, 2*T, 1, 0],
                   [20*T**3, 12*T**2, 6*T, 2, 0, 0]], dtype=float)
    c = np.linalg.solve(Mx, [p0, v0, a0, p1, v1, a1])
    p = np.polyval(c, s)
    v = np.polyval(np.polyder(c), s)
    a = np.polyval(np.polyder(c, 2), s)
    if t > T:
        p, v, a = p1 + v1 * (t - T), v1, 0.0
    return p, v, a


def stance_torque(z, q, dz, dq, zdd_d, r):
    """Rigid-foot constrained inverse dynamics.

    Given the desired body acceleration zdd_d during stance, the knee acceleration follows
    from z = z_foot + l(q):  qdd = (zdd_d - l'' dq^2) / l'.  The ground force the model
    expects is taken from the passive rail row, and the knee torque from the knee row.
    The real (compliant) contact is NOT used to compute this torque, so an impact
    transient is resisted only by inertia, exactly like a physical ideal actuator.
    """
    zdd_d = max(zdd_d, -r.gravity)  # unilateral contact cannot pull the body down
    _, l1, l2 = leg_height(q, r)
    qdd = (zdd_d - l2 * dq * dq) / l1
    R, rz, rq, _, _, con = reduced_matrices(z, q, dz, dq, r)
    acc = np.array([zdd_d, qdd])
    cg_z = con['Q'][0] - rz            # c_z + g_z
    cg_q = con['Q'][2] - rq            # c_q + g_q
    Fn_model = max(R[0] @ acc + cg_z, 0.0)
    Fx_model = -r.friction * Fn_model * np.tanh(con['slip'] / r.slip_speed)
    Qq_model = con['Jz'][2] * Fn_model + con['Jx'][2] * Fx_model
    return R[1] @ acc + cg_q - Qq_model, qdd


def flight_torque(z, q, dz, dq, q_ref, w_ref, a_ref, r, wn=60.0):
    """Posture tracking in flight via exact inverse dynamics (ideal source)."""
    qdd = a_ref + wn * wn * (q_ref - q) + 2 * wn * (w_ref - dq)
    return inverse_knee(z, q, dz, dq, qdd, r)[1], qdd


MAX_PLANNED_ACCEL = 60.0  # m/s^2 cap on the planned body acceleration (about 6 g); ASSUMED


def energy_decel(z, dz, z_stop):
    """Constant deceleration that stops velocity dz (<0) exactly at z_stop.
    Capped so that a plant which lags the plan (Stage 2) is not asked for unbounded
    torque near the stop point; the cap is never reached by the ideal Stage 1 plant."""
    gap = max(z - z_stop, 2e-3)
    return min(dz * dz / (2.0 * gap), MAX_PLANNED_ACCEL)


# ----------------------------------------------------------------------------- phase laws

def control(t, s, phase, P, r):
    """Desired knee torque for the current phase and the knee acceleration the law
    expects (used only as an inertia feed-forward hint by Stage 2 actuators).
    P holds per-segment parameters."""
    z, q, dz, dq = s[:4]
    g0 = r.gravity
    if phase in ('flight', 'lift', 'fall'):
        if 'swing' in P:
            T, q0, w0, q1 = P['swing']
            qr, wr, ar = quintic(t - P['t0'], T, q0, w0, q1)
        else:
            qr, wr, ar = P['q_hold'], 0.0, 0.0
        return flight_torque(z, q, dz, dq, qr, wr, ar, r)
    ramp = min(1.0, (t - P['t0']) / P['ramp']) if P.get('ramp', 0) > 0 else 1.0
    if phase == 'compress':
        a = energy_decel(z, dz, P['z_stop'])
        zdd = -g0 + ramp * (a + g0)
        return stance_torque(z, q, dz, dq, zdd, r)
    if phase == 'thrust':
        gap = max(P['z_to'] - z, 2e-3)
        a = min(max(P['v_to'] ** 2 - dz * abs(dz), 0.0) / (2.0 * gap), MAX_PLANNED_ACCEL)
        zdd = -g0 + ramp * (a + g0)
        return stance_torque(z, q, dz, dq, zdd, r)
    if phase in ('recover', 'hold'):
        wn = 2 * np.pi * P['freq']
        zdd = wn * wn * (P['z_hold'] - z) - 2 * wn * dz
        zdd = -g0 + ramp * (zdd + g0)
        return stance_torque(z, q, dz, dq, zdd, r)
    raise ValueError(phase)


def ideal_plant_derivs(t, s, tau_d, qdd_hint, r):
    """Stage 1 plant: the knee receives exactly the desired torque (ideal source)."""
    ddz, ddq, _, _ = forward_accel(s[0], s[1], s[2], s[3], tau_d, r)
    return [s[2], s[3], ddz, ddq]


IDEAL_PLANT = dict(name='ideal', n_extra=0, init=lambda s4, r: [], derivs=ideal_plant_derivs)


def rhs(t, s, phase, P, r, plant=IDEAL_PLANT):
    tau, qdd = control(t, s, phase, P, r)
    return plant['derivs'](t, s, tau, qdd, r)


def _run_segment(t0, t1, s0, phase, P, r, events, max_step, rtol, atol, plant=IDEAL_PLANT):
    sol = solve_ivp(rhs, (t0, t1), s0, args=(phase, P, r, plant), method=plant.get('method', 'LSODA'), events=events,
                    dense_output=True, rtol=rtol, atol=atol, max_step=max_step)
    if not sol.success:
        raise RuntimeError(f'{phase}: {sol.message}')
    hit = None
    for k, te in enumerate(sol.t_events):
        if len(te):
            hit = (k, te[0])
            break
    return sol, hit


def _clearance_event(t, s, phase, P, r, plant=None):
    return points(s[0], s[1], r)['foot'][1] - r.foot_radius


def _clearance_down(t, s, phase, P, r, plant=None):
    return _clearance_event(t, s, phase, P, r)
_clearance_down.terminal = True
_clearance_down.direction = -1


def _vel_up(t, s, phase, P, r, plant=None):
    # compression ends when the descent has (almost) stopped; the energy law approaches
    # zero velocity asymptotically, so a small threshold is used
    return s[2] + 0.02
_vel_up.terminal = True
_vel_up.direction = 1


def _vel_down(t, s, phase, P, r, plant=None):
    return s[2]
_vel_down.terminal = True
_vel_down.direction = -1


def _height_up(t, s, phase, P, r, plant=None):
    return s[0] - P['z_to']
_height_up.terminal = True
_height_up.direction = 1


# ----------------------------------------------------------------------------- scenarios

def standing_state(z_hip, r):
    """Static equilibrium (with contact penetration) at a given hip height."""
    eq = static_crouch(z_hip, r)
    if eq is None:
        raise ValueError(f'hip height {z_hip} m is not reachable')
    return np.array([z_hip, eq['q'], 0.0, 0.0])


def simulate_drop(r=None, mp=None, duration=1.5, max_step=5e-4, rtol=1e-8, atol=1e-10, plant=IDEAL_PLANT):
    r = r or Robot(); mp = mp or MotionParams()
    q_td = knee_for_hip_height(mp.touchdown_height, r)
    if q_td is None:
        raise ValueError('touchdown posture unreachable')
    z0 = mp.touchdown_height + DROP_CLEARANCE     # foot clearance exactly 0.30 m
    s = np.array([z0, q_td, 0.0, 0.0])
    s = np.r_[s, plant['init'](s, r)]
    segs = []
    P = dict(t0=0.0, q_hold=q_td)
    sol, hit = _run_segment(0.0, duration, s, 'flight', P, r, [_clearance_down], max_step, rtol, atol, plant)
    segs.append(('flight', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
    if hit is not None:
        P = dict(t0=t, z_stop=mp.touchdown_height - mp.drop_stroke, ramp=mp.force_ramp)
        sol, hit = _run_segment(t, duration, s, 'compress', P, r, [_vel_up], max_step, rtol, atol, plant)
        segs.append(('compress', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
        if t < duration:
            P = dict(t0=t, z_hold=mp.stand_height, freq=mp.recover_frequency, ramp=0.0)
            sol, _ = _run_segment(t, duration, s, 'recover', P, r, [], max_step, rtol, atol, plant)
            segs.append(('recover', P, sol))
    return segs


def simulate_hop(r=None, mp=None, max_step=5e-4, rtol=1e-8, atol=1e-10, max_time=6.0, plant=IDEAL_PLANT):
    r = r or Robot(); mp = mp or MotionParams()
    z_td = mp.touchdown_height
    q_td = knee_for_hip_height(z_td, r)
    z_bottom = z_td - mp.hop_stroke
    s = standing_state(z_bottom, r)
    s = np.r_[s, plant['init'](s, r)]
    v_to = np.sqrt(2 * r.gravity * mp.hop_apex_target) * 1.05
    segs, t, flights = [], 0.0, 0
    log = []
    n_seg = 0
    while flights < mp.hop_count and t < max_time and n_seg < 6 * mp.hop_count + 10:
        n_seg += 1
        P = dict(t0=t, z_to=z_td, v_to=v_to, ramp=mp.force_ramp if t == 0 else 0.0)
        sol, hit = _run_segment(t, max_time, s, 'thrust', P, r, [_height_up], max_step, rtol, atol, plant)
        segs.append(('thrust', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
        if hit is None:
            break
        P = dict(t0=t, swing=(mp.swing_time, s[1], s[3], q_td))
        sol, hit = _run_segment(t, max_time, s, 'lift', P, r, [_vel_down], max_step, rtol, atol, plant)
        segs.append(('lift', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
        if hit is None:
            break
        clearance_apex = points(s[0], s[1], r)['foot'][1] - r.foot_radius
        com_apex = com_state(s[0], s[1], s[2], s[3], r)[0]
        # CoM at the actual liftoff (first instant the foot clears the ground)
        lift_sol = segs[-1][2]
        tt = np.linspace(lift_sol.t[0], lift_sol.t[-1], 400)
        com_lo = None
        for ti in tt:
            yi = lift_sol.sol(ti)
            if points(yi[0], yi[1], r)['foot'][1] - r.foot_radius > 0:
                com_lo = com_state(yi[0], yi[1], yi[2], yi[3], r)[0]
                break
        com_rise = com_apex - com_lo if com_lo is not None else 0.0
        flights += 1
        log.append(dict(flight=flights, v_to=v_to, apex_clearance=clearance_apex, com_rise=com_rise))
        # step-to-step energy regulation (event-based) on the binding acceptance metric:
        # both foot-clearance apex and CoM rise must exceed 0.10 m (+ margin)
        err = min(clearance_apex - mp.hop_apex_target, com_rise - mp.hop_com_target)
        v_to = float(np.clip(v_to - mp.apex_gain * err * r.gravity / max(v_to, 0.3), 0.3, 4.0))
        P = dict(t0=t, swing=(0.05, s[1], s[3], q_td))
        sol, hit = _run_segment(t, max_time, s, 'fall', P, r, [_clearance_down], max_step, rtol, atol, plant)
        segs.append(('fall', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
        if hit is None:
            break
        P = dict(t0=t, z_stop=z_bottom, ramp=mp.force_ramp)
        sol, hit = _run_segment(t, max_time, s, 'compress', P, r, [_vel_up], max_step, rtol, atol, plant)
        segs.append(('compress', P, sol)); t = sol.t[-1]; s = sol.y[:, -1]
        if hit is None:
            break
    return segs, log


def simulate_crouch(r=None, mp=None, duration=None, max_step=0.02, rtol=1e-9, atol=1e-11, plant=IDEAL_PLANT):
    r = r or Robot(); mp = mp or MotionParams()
    duration = duration or mp.crouch_duration
    s = standing_state(mp.crouch_height, r)
    s = np.r_[s, plant['init'](s, r)]
    P = dict(t0=0.0, z_hold=mp.crouch_height, freq=mp.hold_frequency, ramp=0.0)
    sol, _ = _run_segment(0.0, duration, s, 'hold', P, r, [], max_step, rtol, atol, plant)
    return [('hold', P, sol)]


# ----------------------------------------------------------------------------- outputs

def sample(segs, r, dt=5e-4, include_event_points=True):
    """Evaluate every output quantity on a uniform grid (plus solver points near
    impacts so that peaks are not lost)."""
    rows = []
    for phase, P, sol in segs:
        t0, t1 = sol.t[0], sol.t[-1]
        grid = np.arange(t0, t1, dt)
        if include_event_points:
            grid = np.union1d(grid, sol.t)
        for t in grid:
            s = sol.sol(t)
            rows.append(_row(t, s, phase, P, r))
    df = pd.DataFrame(rows, columns=COLUMNS)
    df = df.drop_duplicates('time', keep='last').sort_values('time').reset_index(drop=True)
    return df


def _row(t, s, phase, P, r):
    z, q, dz, dq = s[:4]
    tau, _ = control(t, s, phase, P, r)
    ddz, ddq, tau_hip, con = forward_accel(z, q, dz, dq, tau, r)
    p = points(z, q, r)
    ke, pe = mechanical_energy(z, q, dz, dq, r)
    F = knee_reaction(z, q, dz, dq, ddz, ddq, con, r)
    com_z, com_v = com_state(z, q, dz, dq, r)
    a_dot = hip_map(q, r)[1] * dq
    return [t, phase, z, dz, ddz, q, dq, ddq, hip_angle(q, r), p['foot'][0], p['foot'][1],
            p['foot'][1] - r.foot_radius, com_z, com_v, tau, tau_hip, con['Fn'], con['Fx'],
            con['penetration'], con['slip'], F[0], F[1], tau * dq, tau_hip * a_dot, ke, pe,
            int(con['Fn'] > 0), p['knee'][1]]


def run_case(case, r=None, mp=None, dt=5e-4):
    r = r or Robot(); mp = mp or MotionParams()
    log = None
    if case == 'drop':
        segs = simulate_drop(r, mp)
    elif case == 'hop':
        segs, log = simulate_hop(r, mp)
    elif case == 'crouch':
        segs = simulate_crouch(r, mp)
        dt = max(dt, 0.01)
    else:
        raise ValueError(case)
    df = sample(segs, r, dt=dt, include_event_points=(case != 'crouch'))
    return df, log


# ----------------------------------------------------------------------------- metrics

def work_metrics(t, power):
    pos = np.trapezoid(np.maximum(power, 0), t)
    neg = np.trapezoid(np.maximum(-power, 0), t)
    return float(pos), float(neg)


def flights(df, r, min_clearance=0.002):
    """Identify complete flights (foot leaves the ground and lands again)."""
    c = df.foot_clearance.to_numpy()
    t = df.time.to_numpy()
    air = c > 0
    edges = np.flatnonzero(np.diff(air.astype(int)))
    out = []
    for k in range(len(edges) - 1):
        a, b = edges[k] + 1, edges[k + 1] + 1
        if not air[a] or b >= len(t):
            continue
        seg = slice(a, b)
        if c[seg].max() < min_clearance:
            continue
        i = a + int(np.argmax(c[seg]))
        out.append(dict(takeoff=t[a], landing=t[b], apex_time=t[i],
                        foot_clearance_apex=float(c[i]), hip_apex=float(df.hip_z.iloc[i]),
                        com_apex=float(df.com_z.iloc[i]), com_takeoff=float(df.com_z.iloc[a]),
                        com_rise=float(df.com_z.iloc[i] - df.com_z.iloc[a]),
                        takeoff_velocity=float(df.hip_v.iloc[a])))
    return out


def summarize(df, case, r=None, lim=None, mp=None):
    r = r or Robot(); lim = lim or Limits(); mp = mp or MotionParams()
    t = df.time.to_numpy(); tau = df.knee_torque.to_numpy(); w = df.knee_w.to_numpy()
    P = tau * w
    pos, neg = work_metrics(t, P)
    T = t[-1] - t[0]
    s = dict(case=case, hip_mode=r.hip_mode,
             peak_torque_Nm=float(np.abs(tau).max()),
             rms_torque_Nm=float(np.sqrt(np.trapezoid(tau ** 2, t) / T)),
             peak_speed_rad_s=float(np.abs(w).max()),
             peak_accel_rad_s2=float(np.abs(df.knee_acc).max()),
             peak_power_W=float(np.abs(P).max()), peak_motoring_power_W=float(P.max()),
             peak_braking_power_W=float(-P.min()),
             positive_work_J=pos, absorbed_work_J=neg,
             peak_ground_force_N=float(df.normal_force.max()),
             peak_tangential_force_N=float(np.abs(df.tangential_force).max()),
             peak_knee_reaction_N=float(np.hypot(df.knee_reaction_x, df.knee_reaction_z).max()),
             peak_hip_torque_Nm=float(np.abs(df.hip_torque).max()),
             max_penetration_m=float(df.penetration.max()),
             min_hip_height_m=float(df.hip_z.min()), min_knee_height_m=float(df.knee_height.min()),
             knee_range_rad=[float(df.knee_q.min()), float(df.knee_q.max())],
             max_slip_speed_m_s=float(np.abs(df.slip_velocity[df.contact == 1]).max()) if df.contact.any() else 0.0)
    # feasibility (section 10) evaluated at every sample
    viol = {}
    for row in df.itertuples():
        f = feasibility(row.hip_z, row.knee_q, row.penetration, row.normal_force, row.tangential_force, r, lim)
        for k, v in f.items():
            if v:
                viol[k] = viol.get(k, 0) + 1
    s['constraint_violations'] = viol
    if case == 'drop':
        td = df.index[df.contact == 1]
        i0 = td[0] if len(td) else None
        s['touchdown_time_s'] = float(df.time[i0]) if i0 is not None else None
        s['touchdown_hip_velocity_m_s'] = float(df.hip_v[i0]) if i0 is not None else None
        s['landing_compression_m'] = float(mp.touchdown_height - df.hip_z.min())
        after = df[df.time > (s['touchdown_time_s'] or 0)]
        fl = flights(after, r)
        s['rebound_flights'] = len(fl)
        s['max_rebound_clearance_m'] = max([f['foot_clearance_apex'] for f in fl], default=0.0)
        err = np.abs(df.hip_z - mp.stand_height)
        unsettled = df.time[err > 0.005]
        s['settling_time_2pct_s'] = float(unsettled.max() - s['touchdown_time_s']) if len(unsettled) and s['touchdown_time_s'] else None
        ke0, pe0 = df.kinetic_energy.iloc[0], df.potential_energy.iloc[0]
        s['energy_released_to_touchdown_J'] = float(pe0 - df.potential_energy[i0]) if i0 is not None else None
    if case == 'hop':
        fl = flights(df, r)
        s['flights'] = fl
        s['completed_flights'] = len(fl)
        # acceptance metric (STAGED_METHOD.md): a hop counts only if BOTH the foot
        # clearance apex (lowest point of the robot, leg in its landing posture) and the
        # system CoM rise measured from the actual liftoff reach 0.10 m.
        ok = [f['foot_clearance_apex'] >= HOP_APEX and f['com_rise'] >= HOP_APEX for f in fl]
        run = best = 0
        for a in ok:
            run = run + 1 if a else 0
            best = max(best, run)
        s['max_consecutive_hops_at_or_above_0p10'] = best
        s['hop_requirement_met'] = bool(best >= 5)
        if len(fl) >= 2:
            s['hop_frequency_Hz'] = float(1.0 / np.mean(np.diff([f['takeoff'] for f in fl])))
        steady = fl[2:] if len(fl) > 3 else fl
        s['steady_state_apex_mean_m'] = float(np.mean([f['foot_clearance_apex'] for f in steady])) if steady else 0.0
        s['steady_state_com_rise_mean_m'] = float(np.mean([f['com_rise'] for f in steady])) if steady else 0.0
    if case == 'crouch':
        s['crouch_max_height_error_m'] = float(np.abs(df.hip_z - mp.crouch_height).max())
        s['crouch_mean_torque_Nm'] = float(df.knee_torque.mean())
        eq = static_crouch(mp.crouch_height, r)
        s['analytical_static_torque_Nm'] = float(eq['tau_knee'])
        s['analytical_penetration_m'] = float(eq['delta'])
    return s


# ----------------------------------------------------------------------------- legacy method

def legacy_prescribed(r=None, case='drop', stroke=0.06, period=0.55, compression_time=0.30, dt=0.002):
    """The repository's original Stage 1 approach (kept for comparison, section 9.1).

    The knee follows a time-scheduled quintic (drop) or a sinusoid (hop) independent of
    contact events; the passive rail is integrated; the torque is recovered by the
    partially prescribed inverse dynamics.
    """
    r = r or Robot()
    q0 = knee_for_hip_height(0.32, r)
    qlow = knee_for_hip_height(0.32 - stroke, r)
    if case == 'drop':
        t_imp = np.sqrt(2 * DROP_CLEARANCE / r.gravity)
        z0, duration = 0.32 + DROP_CLEARANCE, 1.5

        def motion(t):
            s = np.clip((t - t_imp) / compression_time, 0, 1)
            h = 10 * s**3 - 15 * s**4 + 6 * s**5
            dh = (30 * s**2 - 60 * s**3 + 30 * s**4) / compression_time if 0 < s < 1 else 0.0
            ddh = (60 * s - 180 * s**2 + 120 * s**3) / compression_time**2 if 0 < s < 1 else 0.0
            return q0 + (qlow - q0) * h, (qlow - q0) * dh, (qlow - q0) * ddh
    else:
        w = 2 * np.pi / period
        z0, duration = 0.32 - stroke, 5.0

        def motion(t):
            return (qlow + (q0 - qlow) * (1 - np.cos(w * t)) / 2,
                    (q0 - qlow) * w * np.sin(w * t) / 2, (q0 - qlow) * w * w * np.cos(w * t) / 2)

    def f(t, y):
        q, dq, ddq = motion(t)
        ddz = inverse_knee(y[0], q, y[1], dq, ddq, r)[0]
        return [y[1], ddz]
    tt = np.arange(0, duration, dt)
    sol = solve_ivp(f, (0, duration), [z0, 0.0], t_eval=tt, method='LSODA', rtol=1e-8, atol=1e-10, max_step=5e-4)
    rows = []
    for t, (z, dz) in zip(sol.t, sol.y.T):
        q, dq, ddq = motion(t)
        ddz, tau, tau_hip, con = inverse_knee(z, q, dz, dq, ddq, r)
        p = points(z, q, r)
        ke, pe = mechanical_energy(z, q, dz, dq, r)
        F = knee_reaction(z, q, dz, dq, ddz, ddq, con, r)
        cz, cv = com_state(z, q, dz, dq, r)
        rows.append([t, 'legacy', z, dz, ddz, q, dq, ddq, hip_angle(q, r), p['foot'][0], p['foot'][1],
                     p['foot'][1] - r.foot_radius, cz, cv, tau, tau_hip, con['Fn'], con['Fx'],
                     con['penetration'], con['slip'], F[0], F[1], tau * dq, tau_hip * hip_map(q, r)[1] * dq,
                     ke, pe, int(con['Fn'] > 0), p['knee'][1]])
    return pd.DataFrame(rows, columns=COLUMNS)


def envelope(frames):
    """Combine accepted duty cycles into one operating envelope table."""
    rows = []
    for name, df in frames.items():
        rows.append(pd.DataFrame(dict(case=name, knee_w=df.knee_w, knee_torque=df.knee_torque,
                                      power=df.knee_torque * df.knee_w)))
    return pd.concat(rows, ignore_index=True)
