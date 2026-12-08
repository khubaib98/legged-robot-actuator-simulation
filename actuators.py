"""Stage 2 actuator models: commercial data conversion, QDD and SEA plants.

Electrical convention adopted (THEORY.md section 6)
--------------------------------------------------
* Field-oriented control, steady-state dq model, d-axis current = 0, winding
  inductance neglected (electrical time constants 0.4-1.7 ms << the 20-100 ms motions).
* Current i is the peak q-axis (phase amplitude) current.
* Equivalent-star phase resistance R = R_phase_to_phase / 2 (valid for star AND delta).
* Copper loss  P_cu = 1.5 R i^2.
* Electromagnetic torque  tau_em = Kt i,  back-EMF (phase peak) e = Ke w_m with
  Ke = Kt / 1.5, so that 1.5 e i = tau_em w_m exactly (power consistency).
* Kt is calibrated so that the model reproduces the PUBLISHED peak output torque at the
  PUBLISHED peak current (the manufacturer's own Kt figure and 'ADC' current unit are
  ambiguous; the discrepancy is recorded per candidate).
* Voltage limit for linear space-vector PWM: |v_q| = |R i + Ke w_m| <= Vdc / sqrt(3).
* Current limit = min(project 40 A, published motor peak current).
Transmission losses are modelled as output friction that always opposes motion:
    tau_f = (tau_backdrive + (1 - eta) |N Kt i|) * tanh(w / w_s)
so motoring loses torque and braking gains it; energy is never created.
"""
import json
from pathlib import Path
import numpy as np

from config import BUS_VOLTAGE, PROJECT_PHASE_CURRENT, ACTUATOR_MASS_LIMIT
from physics import forward_accel, inverse_knee

HERE = Path(__file__).resolve().parent
CATALOG_PATH = HERE / 'commercial_data' / 'actuators.json'
COPPER_ALPHA = 0.00393   # 1/K temperature coefficient of copper resistance (handbook)


def load_catalog():
    return json.loads(CATALOG_PATH.read_text())


def candidate(cid):
    for c in load_catalog()['candidates']:
        if c['id'] == cid:
            return c
    raise KeyError(cid)


def convert_candidate(c, gear_efficiency=0.90, output_inertia=2e-5):
    """Convert raw manufacturer values into simulation inputs, with provenance.

    Returns a flat dict of simulation parameters plus 'provenance' (one entry per value)
    and 'checks' (consistency between published and model-predicted values).
    """
    raw = c['raw']
    needed = ['peak_torque', 'peak_current', 'ratio', 'phase_to_phase_resistance', 'rotor_inertia', 'mass']
    missing = [k for k in needed if k not in raw]
    if missing:
        return dict(id=c['id'], usable=False, missing=missing)
    N = float(raw['ratio'][0])
    tau_pk = float(raw['peak_torque'][0])
    i_pk = float(raw['peak_current'][0])
    tau_bd = float(raw.get('back_drive', [0.0])[0])
    i_max = min(PROJECT_PHASE_CURRENT, i_pk)
    Kt = (tau_pk + tau_bd) / (gear_efficiency * N * i_pk)
    Ke = Kt / 1.5
    R = float(raw['phase_to_phase_resistance'][0]) * 1e-3 / 2.0
    Jm = float(raw['rotor_inertia'][0]) * 1e-7          # g cm^2 -> kg m^2
    mass = float(raw['mass'][0]) / 1000.0
    if c['id'] == 'AK80-8_KV60':
        mass = 0.575
    vmax = BUS_VOLTAGE / np.sqrt(3)
    w_nl_model = vmax / Ke / N                          # rad/s at the output, no load
    w_nl_pub = float(raw['no_load_speed'][0]) * 2 * np.pi / 60 if 'no_load_speed' in raw else np.nan
    p = dict(id=c['id'], usable=True, ratio=N, kt=Kt, ke=Ke, resistance=R, rotor_inertia=Jm,
             output_inertia=output_inertia, reflected_inertia=N * N * Jm + output_inertia,
             current_limit=i_max, voltage=BUS_VOLTAGE, backdrive=tau_bd, gear_efficiency=gear_efficiency,
             friction_speed=0.05, module_mass=mass,
             rated_torque=float(raw.get('rated_torque', [np.nan])[0]),
             rated_current=float(raw.get('rated_current', [np.nan])[0]),
             peak_torque=tau_pk, no_load_speed_published=w_nl_pub, no_load_speed_model=w_nl_model,
             thermal_known=False, thermal_R=np.nan, thermal_C=np.nan)
    p['provenance'] = {
        'ratio': ('PUBLISHED', f"{raw['ratio'][0]}", c['url']),
        'peak_torque': ('PUBLISHED', f"{tau_pk} Nm", c['url']),
        'peak_current': ('PUBLISHED', f"{i_pk} {raw['peak_current'][1]} (convention not stated)", c['url']),
        'current_limit': ('DERIVED', f"min(40 A project, {i_pk} A motor) = {i_max} A", ''),
        'kt': ('DERIVED', f"(tau_peak + tau_backdrive)/(eta N i_peak) = {Kt:.4f} Nm/A; published {raw.get('kt', ['n/a'])[0]} Nm/A", ''),
        'ke': ('DERIVED', f"Kt/1.5 = {Ke:.4f} V s/rad (phase peak)", ''),
        'resistance': ('DERIVED', f"R_LL/2 = {R:.4f} ohm (equivalent star)", c['url']),
        'rotor_inertia': ('PUBLISHED', f"{raw['rotor_inertia'][0]} g cm^2 = {Jm:.3e} kg m^2 (assumed motor side)", c['url']),
        'reflected_inertia': ('DERIVED', f"N^2 Jm + Jo = {p['reflected_inertia']:.4e} kg m^2", ''),
        'output_inertia': ('ASSUMED', f"{output_inertia} kg m^2 carrier/output flange", ''),
        'gear_efficiency': ('ASSUMED', f"{gear_efficiency} single-stage planetary incl. bearings", ''),
        'backdrive': ('PUBLISHED', f"{tau_bd} Nm", c['url']),
        'mass': ('PUBLISHED', f"{mass} kg module incl. driver", c['url']),
        'thermal': ('UNKNOWN', 'no thermal resistance/capacitance published', c['url']),
    }
    p['checks'] = dict(no_load_speed_model_rad_s=w_nl_model, no_load_speed_published_rad_s=w_nl_pub,
                       no_load_speed_error_pct=100 * (w_nl_model - w_nl_pub) / w_nl_pub if w_nl_pub == w_nl_pub else None,
                       kt_published=raw.get('kt', [None])[0], kt_model=Kt)
    return p


# ----------------------------------------------------------------------------- SEA spring

def spring_design(stiffness, max_torque, cat=None):
    """Mass and deflection of a planar torsion spring sized from strain energy.

    U = tau_max^2 / (2 k) must be stored in a material volume V = U / (eta sigma^2 / 2E),
    so m_spring = rho * E * tau_max^2 / (eta * sigma^2 * k).
    """
    cat = cat or load_catalog()
    s = cat['sea_spring_material']
    rho, E, sig, eta = s['density'][0], s['youngs_modulus'][0], s['allowable_stress'][0], s['energy_utilisation'][0]
    m = rho * E * max_torque ** 2 / (eta * sig ** 2 * stiffness)
    return dict(spring_mass=m, overhead_mass=s['fixed_overhead_mass'][0],
                max_deflection=max_torque / stiffness, stored_energy_at_max=max_torque ** 2 / (2 * stiffness))


def mass_budget(p, kind, spring=None):
    cat = load_catalog()
    items = {'integrated module (motor, gearbox, driver, encoder)': p['module_mass'],
             'mounting bracket and linkage interface (ASSUMED)': cat['mounting_overhead_mass'][0]}
    if kind == 'SEA':
        items['torsion spring (DERIVED from strain energy)'] = spring['spring_mass']
        items['output encoder, spring carrier, bearing (ASSUMED)'] = spring['overhead_mass']
    total = sum(items.values())
    return dict(items=items, total=total, limit=ACTUATOR_MASS_LIMIT, ok=total <= ACTUATOR_MASS_LIMIT)


# ----------------------------------------------------------------------------- electrical

def current_bounds(w_motor, p):
    """Feasible q-axis current interval from the current and voltage limits."""
    vmax = p['voltage'] / np.sqrt(3)
    emf = p['ke'] * w_motor
    lo = max(-p['current_limit'], (-vmax - emf) / p['resistance'])
    hi = min(p['current_limit'], (vmax - emf) / p['resistance'])
    return lo, hi


def drive(i_cmd, w_motor, p):
    """Saturate the current command; return current, voltage, flags."""
    lo, hi = current_bounds(w_motor, p)
    if lo > hi:   # back-EMF exceeds the bus: no feasible current (over-speed)
        i = float(np.clip(-p['ke'] * w_motor / p['resistance'], -p['current_limit'], p['current_limit']))
        return i, p['resistance'] * i + p['ke'] * w_motor, True, True
    i = float(np.clip(i_cmd, lo, hi))
    sat_current = abs(i_cmd) > p['current_limit'] and abs(i) >= p['current_limit'] - 1e-9
    sat_voltage = (i != i_cmd) and not sat_current
    return i, p['resistance'] * i + p['ke'] * w_motor, sat_current, sat_voltage


def gear_output_torque(i, w_out, p):
    tau_em_out = p['ratio'] * p['kt'] * i
    friction = (p['backdrive'] + (1 - p['gear_efficiency']) * abs(tau_em_out)) * np.tanh(w_out / p['friction_speed'])
    return tau_em_out - friction, friction


def resistance_at(T, p):
    return p['resistance'] * (1 + COPPER_ALPHA * (T - 25.0)) if p.get('thermal_known') else p['resistance']


# ----------------------------------------------------------------------------- plants

def qdd_plant(p, ambient=25.0):
    """Rigid transmission: theta_m = N q, reflected inertia added to the knee."""
    J = p['reflected_inertia']
    k_eff = p['ratio'] * p['kt'] * p['gear_efficiency']   # nominal output torque per amp

    def info(t, s, tau_d, qdd_hint, r):
        z, q, dz, dq = s[:4]
        T = s[4]
        tau_cmd = tau_d + J * qdd_hint                       # reflected-inertia feed-forward
        i_cmd = tau_cmd / k_eff
        w_m = p['ratio'] * dq
        pr = dict(p, resistance=resistance_at(T, p))
        i, v, satI, satV = drive(i_cmd, w_m, pr)
        tau_out, fric = gear_output_torque(i, dq, p)
        return dict(tau_knee=tau_out, tau_cmd=tau_cmd, i=i, i_cmd=i_cmd, v=v, satI=satI, satV=satV,
                    w_m=w_m, friction=fric, P_cu=1.5 * pr['resistance'] * i * i,
                    P_elec=1.5 * v * i, tau_motor=p['kt'] * i, spring_torque=np.nan,
                    deflection=np.nan, x=q, dx=dq, T=T)

    def derivs(t, s, tau_d, qdd_hint, r):
        d = info(t, s, tau_d, qdd_hint, r)
        ddz, ddq, _, _ = forward_accel(s[0], s[1], s[2], s[3], d['tau_knee'], r, extra_knee_inertia=J)
        dT = 0.0
        if p.get('thermal_known'):
            dT = (d['P_cu'] - (s[4] - ambient) / p['thermal_R']) / p['thermal_C']
        return [s[2], s[3], ddz, ddq, dT]

    return dict(name='QDD', n_extra=1, init=lambda s4, r: [ambient], derivs=derivs, info=info,
                extra_knee_inertia=J)


def sea_gains(p, k, bandwidth_hz=30.0, zeta=0.7):
    """Inner torque-loop gains by pole placement on the locked-output spring mode:
    Ja d2(delta) + Bd d(delta) + (1+Kt_) k delta = (1+Kt_) tau_d."""
    Ja = p['reflected_inertia']
    wc = 2 * np.pi * bandwidth_hz
    wn_open = np.sqrt(k / Ja)
    K = max(Ja * wc * wc / k - 1.0, 0.0)
    wcl = np.sqrt((1 + K) * k / Ja)
    B = 2 * zeta * Ja * wcl
    return dict(K=K, B=B, open_loop_hz=wn_open / 2 / np.pi, closed_loop_hz=wcl / 2 / np.pi)


def sea_plant(p, k, spring_damping=0.02, max_deflection=None, bandwidth_hz=30.0, ambient=25.0,
              stop_stiffness_factor=20.0):
    """Series elastic actuator: independent gearbox-output coordinate x = theta_m / N,
    spring torque tau_s = k (x - q) + b_s (dx - dq), motor side Ja ddx = tau_gear - tau_s."""
    Ja = p['reflected_inertia']
    gains = sea_gains(p, k, bandwidth_hz)
    k_eff = p['ratio'] * p['kt'] * p['gear_efficiency']
    dmax = max_deflection if max_deflection else np.inf

    def spring(x, q, dx, dq):
        d = x - q
        tau = k * d + spring_damping * (dx - dq)
        over = abs(d) - dmax
        if over > 0:   # hard stop beyond the allowable deflection (flagged in metrics)
            tau += np.sign(d) * stop_stiffness_factor * k * over
        return tau, d

    def info(t, s, tau_d, qdd_hint, r):
        z, q, dz, dq, x, dx, T = s
        tau_s, d = spring(x, q, dx, dq)
        # torque loop: pole placement + feed-forward of the motor-side inertia
        tau_cmd = tau_d + gains['K'] * (tau_d - tau_s) - gains['B'] * (dx - dq) + Ja * qdd_hint
        i_cmd = tau_cmd / k_eff
        w_m = p['ratio'] * dx
        pr = dict(p, resistance=resistance_at(T, p))
        i, v, satI, satV = drive(i_cmd, w_m, pr)
        tau_gear, fric = gear_output_torque(i, dx, p)
        return dict(tau_knee=tau_s, tau_cmd=tau_cmd, i=i, i_cmd=i_cmd, v=v, satI=satI, satV=satV,
                    w_m=w_m, friction=fric, P_cu=1.5 * pr['resistance'] * i * i, P_elec=1.5 * v * i,
                    tau_motor=p['kt'] * i, spring_torque=tau_s, deflection=d, tau_gear=tau_gear,
                    x=x, dx=dx, T=T)

    def derivs(t, s, tau_d, qdd_hint, r):
        dd = info(t, s, tau_d, qdd_hint, r)
        ddz, ddq, _, _ = forward_accel(s[0], s[1], s[2], s[3], dd['tau_knee'], r)
        ddx = (dd['tau_gear'] - dd['tau_knee']) / Ja
        dT = 0.0
        if p.get('thermal_known'):
            dT = (dd['P_cu'] - (s[6] - ambient) / p['thermal_R']) / p['thermal_C']
        return [s[2], s[3], ddz, ddq, s[5], ddx, dT]

    def init(s4, r):
        # start with the spring pre-deflected to carry the static knee torque (zero in
        # free fall, the standing torque when the test starts in stance)
        tau0 = inverse_knee(s4[0], s4[1], 0.0, 0.0, 0.0, r)[1]
        return [s4[1] + tau0 / k, 0.0, ambient]

    return dict(name='SEA', n_extra=3, init=init, derivs=derivs, info=info, gains=gains,
                stiffness=k, max_deflection=dmax)
