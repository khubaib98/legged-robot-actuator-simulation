"""Stage 2: run QDD and SEA plants through the same event-synchronised motion laws.

Both architectures see identical robot, contact, initial conditions, motion laws and
acceptance criteria. Only the actuator plant (and its inner torque loop) differs.
"""
import numpy as np
import pandas as pd

from config import Robot, Limits, HOP_APEX, ACTUATOR_MASS_LIMIT
from physics import points, mechanical_energy, com_state, contact_forces, forward_accel, knee_reaction, hip_map
import inverse_dynamics as s1
from inverse_dynamics import MotionParams, control, flights
from actuators import convert_candidate, candidate, qdd_plant, sea_plant, spring_design, mass_budget

S2_COLUMNS = ['time', 'phase', 'hip_z', 'hip_v', 'knee_q', 'knee_w', 'foot_clearance', 'com_z',
              'knee_torque_desired', 'knee_torque', 'normal_force', 'penetration', 'motor_x', 'motor_w_out',
              'motor_speed', 'phase_current', 'current_command', 'phase_voltage', 'current_saturated',
              'voltage_saturated', 'motor_torque', 'friction_torque', 'copper_loss', 'electrical_power',
              'spring_torque', 'spring_deflection', 'spring_energy', 'temperature', 'knee_power', 'contact',
              'kinetic_energy', 'potential_energy']


def build_plant(kind, p, stiffness=None, max_deflection=None, bandwidth_hz=30.0, spring_damping=0.02):
    if kind == 'QDD':
        return qdd_plant(p)
    return sea_plant(p, stiffness, spring_damping=spring_damping, max_deflection=max_deflection,
                     bandwidth_hz=bandwidth_hz)


def simulate(case, kind, p, r=None, mp=None, stiffness=None, max_deflection=None, bandwidth_hz=30.0,
             crouch_duration=None, dt=5e-4):
    r = r or Robot(); mp = mp or MotionParams()
    plant = build_plant(kind, p, stiffness, max_deflection, bandwidth_hz)
    log = None
    if case == 'drop':
        segs = s1.simulate_drop(r, mp, plant=plant, rtol=1e-7, atol=1e-9)
    elif case == 'hop':
        segs, log = s1.simulate_hop(r, mp, plant=plant, rtol=1e-7, atol=1e-9)
    elif case == 'crouch':
        segs = s1.simulate_crouch(r, mp, duration=crouch_duration, plant=plant, max_step=0.01, rtol=1e-8, atol=1e-10)
        dt = max(dt, 0.01)
    else:
        raise ValueError(case)
    rows = []
    for phase, P, sol in segs:
        grid = np.arange(sol.t[0], sol.t[-1], dt)
        if case != 'crouch':
            grid = np.union1d(grid, sol.t)
        for t in grid:
            s = sol.sol(t)
            tau_d, qdd = control(t, s, phase, P, r)
            d = plant['info'](t, s, tau_d, qdd, r)
            z, q, dz, dq = s[:4]
            con = contact_forces(z, q, dz, dq, r)
            ke, pe = mechanical_energy(z, q, dz, dq, r)
            if kind == 'SEA':
                ke += 0.5 * p['reflected_inertia'] * d['dx'] ** 2
            else:
                ke += 0.5 * p['reflected_inertia'] * dq ** 2
            sd = d['deflection']
            rows.append([t, phase, z, dz, q, dq, points(z, q, r)['foot'][1] - r.foot_radius,
                         com_state(z, q, dz, dq, r)[0], tau_d, d['tau_knee'], con['Fn'], con['penetration'],
                         d['x'], d['dx'], d['w_m'], d['i'], d['i_cmd'], d['v'], int(d['satI']), int(d['satV']),
                         d['tau_motor'], d['friction'], d['P_cu'], d['P_elec'], d['spring_torque'], sd,
                         0.5 * stiffness * sd * sd if kind == 'SEA' else np.nan, d['T'],
                         d['tau_knee'] * dq, int(con['Fn'] > 0), ke, pe])
    df = pd.DataFrame(rows, columns=S2_COLUMNS).drop_duplicates('time', keep='last').reset_index(drop=True)
    return df, log, plant


def metrics(df, case, kind, p, plant, r=None, mp=None, spring=None, ref_summary=None):
    r = r or Robot(); mp = mp or MotionParams()
    t = df.time.to_numpy()
    T = t[-1] - t[0]
    tau = df.knee_torque.to_numpy()
    i = df.phase_current.to_numpy()
    m = dict(case=case, architecture=kind, candidate=p['id'], ratio=p['ratio'])
    m['peak_knee_torque_Nm'] = float(np.abs(tau).max())
    m['rms_knee_torque_Nm'] = float(np.sqrt(np.trapezoid(tau ** 2, t) / T))
    m['torque_tracking_rms_Nm'] = float(np.sqrt(np.trapezoid((df.knee_torque - df.knee_torque_desired) ** 2, t) / T))
    m['peak_current_A'] = float(np.abs(i).max())
    m['rms_current_A'] = float(np.sqrt(np.trapezoid(i ** 2, t) / T))
    m['peak_voltage_V'] = float(np.abs(df.phase_voltage).max())
    m['peak_motor_speed_rad_s'] = float(np.abs(df.motor_speed).max())
    m['peak_output_speed_rad_s'] = float(np.abs(df.motor_w_out).max())
    m['current_saturation_time_s'] = float(np.trapezoid(df.current_saturated, t))
    m['voltage_saturation_time_s'] = float(np.trapezoid(df.voltage_saturated, t))
    m['copper_energy_J'] = float(np.trapezoid(df.copper_loss, t))
    Pe = df.electrical_power.to_numpy()
    m['electrical_energy_drawn_J'] = float(np.trapezoid(np.maximum(Pe, 0), t))
    m['electrical_energy_regenerated_J'] = float(np.trapezoid(np.maximum(-Pe, 0), t))
    m['peak_ground_force_N'] = float(df.normal_force.max())
    m['max_penetration_m'] = float(df.penetration.max())
    m['min_hip_height_m'] = float(df.hip_z.min())
    m['rms_current_over_rated'] = m['rms_current_A'] / p['rated_current'] if p['rated_current'] == p['rated_current'] else None
    m['rms_torque_over_rated'] = m['rms_knee_torque_Nm'] / p['rated_torque'] if p['rated_torque'] == p['rated_torque'] else None
    if kind == 'SEA':
        m['peak_spring_deflection_rad'] = float(np.abs(df.spring_deflection).max())
        m['peak_spring_energy_J'] = float(np.nanmax(df.spring_energy))
        m['spring_stiffness_Nm_rad'] = plant['stiffness']
        m['spring_travel_exceeded'] = bool(m['peak_spring_deflection_rad'] > plant['max_deflection'])
        m['torque_loop_closed_loop_Hz'] = plant['gains']['closed_loop_hz']
        m['spring_open_loop_Hz'] = plant['gains']['open_loop_hz']
        m['spring_peak_torque_Nm'] = float(np.abs(df.spring_torque).max())
    mb = mass_budget(p, kind, spring)
    m['actuator_mass_kg'] = mb['total']
    m['mass_ok'] = mb['ok']
    if case == 'drop':
        td = df.index[df.contact == 1]
        if len(td):
            t_td = df.time[td[0]]
            after = df[df.time > t_td]
            fl = flights(after, r)
            m['rebound_flights'] = len(fl)
            m['max_rebound_m'] = max([f['foot_clearance_apex'] for f in fl], default=0.0)
            m['landing_compression_m'] = float(mp.touchdown_height - df.hip_z.min())
            m['final_height_error_m'] = float(abs(df.hip_z.iloc[-1] - mp.stand_height))
            # impact transmission: peak knee torque in first 20 ms after touchdown
            w = df[(df.time >= t_td) & (df.time <= t_td + 0.02)]
            m['impact_knee_torque_20ms_Nm'] = float(np.abs(w.knee_torque).max())
            m['impact_force_20ms_N'] = float(w.normal_force.max())
            m['final_hip_velocity_m_s'] = float(df.hip_v.iloc[-1])
            # Landing = caught without rebound and without the hip dropping below its limit.
            # Height recovery at the end of the window is reported separately: the shared
            # torque-law controller has no position feedback, so recovery speed depends on
            # gearbox friction and is not an architecture property (see working_log 08:30).
            m['landing_success'] = bool(m['rebound_flights'] == 0 and df.hip_z.min() > Limits().min_hip_height)
            m['recovered_within_10mm'] = bool(m['final_height_error_m'] < 0.01)
    if case == 'hop':
        fl = flights(df, r)
        ok = [f['foot_clearance_apex'] >= HOP_APEX and f['com_rise'] >= HOP_APEX for f in fl]
        run = best = 0
        for a in ok:
            run = run + 1 if a else 0
            best = max(best, run)
        m['completed_flights'] = len(fl)
        m['apexes_m'] = [round(f['foot_clearance_apex'], 4) for f in fl]
        m['com_rises_m'] = [round(f['com_rise'], 4) for f in fl]
        m['max_consecutive_valid_hops'] = best
        m['hop_requirement_met'] = bool(best >= 5)
        if len(fl) >= 2:
            m['hop_frequency_Hz'] = float(1 / np.mean(np.diff([f['takeoff'] for f in fl])))
        # mechanical work per hop and energy per hop in steady state
        Pk = df.knee_power.to_numpy()
        m['knee_positive_work_J'] = float(np.trapezoid(np.maximum(Pk, 0), t))
        m['knee_negative_work_J'] = float(np.trapezoid(np.maximum(-Pk, 0), t))
        if len(fl) >= 4:
            a, b = fl[2]['takeoff'], fl[-1]['takeoff']
            sel = (df.time >= a) & (df.time <= b)
            n = len(fl) - 3
            m['steady_electrical_energy_per_hop_J'] = float(np.trapezoid(np.maximum(Pe[sel], 0), t[sel]) / n)
            m['steady_net_electrical_energy_per_hop_J'] = float(np.trapezoid(Pe[sel], t[sel]) / n)
            m['steady_copper_energy_per_hop_J'] = float(np.trapezoid(df.copper_loss[sel], t[sel]) / n)
    if case == 'crouch':
        m['crouch_max_height_error_m'] = float(np.abs(df.hip_z[df.time > 1.0] - mp.crouch_height).max())
        m['crouch_mean_current_A'] = float(np.abs(i[t > 1.0]).mean())
        m['crouch_copper_energy_60s_J'] = m['copper_energy_J']
        m['crouch_mean_copper_loss_W'] = float(df.copper_loss[df.time > 1.0].mean())
        m['continuous_current_ok'] = bool(m['crouch_mean_current_A'] <= p['rated_current'])
    viol = []
    if m['current_saturation_time_s'] > 0:
        viol.append('current limit reached')
    if m['voltage_saturation_time_s'] > 0:
        viol.append('voltage limit reached')
    if not m['mass_ok']:
        viol.append('mass > 0.80 kg')
    if kind == 'SEA' and m['spring_travel_exceeded']:
        viol.append('spring travel exceeded')
    m['violations'] = viol
    return m


def design(kind, cid, stiffness=None, max_torque=None, gear_efficiency=0.90):
    """Convert a catalogue entry and (for SEA) size the spring. Returns (p, spring)."""
    p = convert_candidate(candidate(cid), gear_efficiency=gear_efficiency)
    spring = None
    if kind == 'SEA':
        max_torque = max_torque or p['peak_torque']
        spring = spring_design(stiffness, max_torque)
    return p, spring


def run_all(kind, cid, stiffness=None, r=None, mp=None, crouch_duration=None, bandwidth_hz=30.0):
    p, spring = design(kind, cid, stiffness)
    out = {}
    for case in ['drop', 'hop', 'crouch']:
        df, log, plant = simulate(case, kind, p, r=r, mp=mp, stiffness=stiffness,
                                  max_deflection=spring['max_deflection'] if spring else None,
                                  bandwidth_hz=bandwidth_hz, crouch_duration=crouch_duration)
        out[case] = (df, metrics(df, case, kind, p, plant, r=r, mp=mp, spring=spring))
    return out, p, spring
