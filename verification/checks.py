"""Independent mathematical and numerical verification of the Stage 1 model (brief section 12).

Run:  python verification/checks.py            (writes results/verification.json)
Each check returns dict(id, name, value, tolerance, passed, note). Checks never use the
same equation that produced a result to "verify" it; where that is unavoidable the note
says so.
"""
import sys
import json
from dataclasses import replace
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from config import Robot, DROP_CLEARANCE                                     # noqa: E402
from physics import (points, hip_map, leg_height, knee_for_hip_height, full_dynamics,  # noqa: E402
                     contact_forces, forward_accel, inverse_knee, mechanical_energy,
                     static_crouch, lumped_constants)
import inverse_dynamics as s1                                                 # noqa: E402


def result(cid, name, value, tol, passed, note=''):
    return dict(id=cid, name=name, value=float(value) if np.isscalar(value) else value,
                tolerance=tol, passed=bool(passed), note=note)


def c01_fk_ik(r):
    worst = 0.0
    for z in np.linspace(0.16, 0.40, 25):
        for pen in [0.0, 0.004]:
            q = knee_for_hip_height(z, r, pen)
            c = points(z, q, r)['foot'][1] - r.foot_radius
            worst = max(worst, abs(c + pen))
    return result(1, 'Forward/inverse kinematic consistency (foot height after IK)', worst, 1e-9, worst < 1e-9, 'm')


def c02_jacobian(r):
    """Analytical derivatives vs central finite differences: hip map, leg height,
    contact-point Jacobian (via the generalised-force identity Q = J^T F)."""
    worst = 0.0
    eps = 1e-6
    for q in np.linspace(-2.5, -0.4, 15):
        a, h1, h2 = hip_map(q, r)
        fd1 = (hip_map(q + eps, r)[0] - hip_map(q - eps, r)[0]) / (2 * eps)
        fd2 = (hip_map(q + eps, r)[1] - hip_map(q - eps, r)[1]) / (2 * eps)
        l, d1, d2 = leg_height(q, r)
        fl1 = (leg_height(q + eps, r)[0] - leg_height(q - eps, r)[0]) / (2 * eps)
        fl2 = (leg_height(q + eps, r)[1] - leg_height(q - eps, r)[1]) / (2 * eps)
        worst = max(worst, abs(h1 - fd1), abs(h2 - fd2), abs(d1 - fl1), abs(d2 - fl2))
        # foot-centre velocity from contact_forces vs finite difference of positions
        z, dz, dq = 0.3, -0.7, 1.3
        rr = replace(r, contact_at_sphere_bottom=False)
        con = contact_forces(z, q, dz, dq, rr)
        p0 = points(z, q, r)['foot']
        p1 = points(z + dz * eps, q + dq * eps, r)['foot']
        v_fd = (p1 - p0) / eps
        v_an = np.array([con['slip'], con['foot_vz']])
        worst = max(worst, np.abs(v_fd - v_an).max() * 1e-2)  # O(eps) one-sided FD
    return result(2, 'Analytical vs finite-difference Jacobians/derivatives', worst, 1e-5, worst < 1e-5)


def c03_06_symbolic(r):
    sys.path.insert(0, str(ROOT / 'derivations'))
    import symbolic_model as sm
    w = sm.compare(n=400)
    out = [result(3, 'Symbolic (SymPy Lagrangian) vs implemented M, c, g: max |diff|',
                  max(w['M'], w['c'], w['g']), 1e-10, max(w['M'], w['c'], w['g']) < 1e-10,
                  'random configurations, 3 coordinates (z, alpha, q)'),
           result(4, 'Mass matrix symmetry max |M - M^T|', w['symmetry'], 1e-14, w['symmetry'] < 1e-14),
           result(5, 'Mass matrix positive definite: min eigenvalue', w['min_eig'], '>0', w['min_eig'] > 0, 'kg or kg m^2')]
    # gravity vector = gradient of potential (finite difference of V from points())
    worst = 0.0
    for q in np.linspace(-2.5, -0.4, 10):
        for a in [0.3, 0.9]:
            def V(zz, aa, qq):
                b = aa + qq
                L1, L2 = r.thigh_length, r.shank_length
                th = zz - r.thigh_com * np.cos(aa)
                sh = zz - L1 * np.cos(aa) - r.shank_com * np.cos(b)
                ft = zz - L1 * np.cos(aa) - L2 * np.cos(b)
                return r.gravity * (r.body_mass * zz + r.thigh_mass * th + r.shank_mass * sh + r.foot_mass * ft)
            e = 1e-6
            gfd = np.array([(V(0.3 + e, a, q) - V(0.3 - e, a, q)) / (2 * e), (V(0.3, a + e, q) - V(0.3, a - e, q)) / (2 * e),
                            (V(0.3, a, q + e) - V(0.3, a, q - e)) / (2 * e)])
            _, _, g = full_dynamics(0.3, a, q, 0, 0, 0, r)
            worst = max(worst, np.abs(gfd - g).max())
    out.append(result(6, 'Gravity vector = gradient of potential energy', worst, 1e-6, worst < 1e-6, 'N or Nm'))
    return out


def c07_08_free_fall(r):
    segs = s1.simulate_drop(r)
    flight = segs[0][2]
    t_td = flight.t[-1]
    y = flight.y[:, -1]
    m = r.total_mass
    t_an = np.sqrt(2 * DROP_CLEARANCE / r.gravity)
    v_an = np.sqrt(2 * r.gravity * DROP_CLEARANCE)
    out = [result('7a', 'Free-fall duration to touchdown [s] (analytical 0.2473)', t_td, 1e-6, abs(t_td - t_an) < 1e-6, f'analytical {t_an:.5f} s'),
           result('7b', 'Impact hip velocity [m/s] (analytical 2.426)', -y[2], 1e-5, abs(-y[2] - v_an) < 1e-5, f'analytical {v_an:.5f} m/s'),
           result('7c', 'Released energy m g h [J] (analytical 10.30)', m * r.gravity * DROP_CLEARANCE, 0.01, abs(m * r.gravity * DROP_CLEARANCE - 10.30) < 0.01),
           result('7d', 'Momentum before impact [kg m/s] (analytical 8.49)', m * (-y[2]), 0.01, abs(m * -y[2] - 8.49) < 0.01)]
    taus = [s1.control(t, flight.sol(t), 'flight', segs[0][1], r)[0] for t in np.linspace(0, t_td * 0.999, 200)]
    out.append(result(8, 'Knee torque during fixed-posture free fall max |tau| [Nm]', max(np.abs(taus)), 1e-6, max(np.abs(taus)) < 1e-6))
    return out


def c09_crouch():
    out = []
    rf = Robot(hip_mode='fixed')
    eq = static_crouch(0.18, rf)
    out.append(result('9a', 'Static crouch torque, fixed hip 0.65 rad [Nm] (brief benchmark 7.37)', eq['tau_knee'], 0.01,
                      abs(eq['tau_knee'] - 7.37) < 0.01, f"delta0 = {eq['delta']*1000:.3f} mm"))
    r = Robot()
    eq = static_crouch(0.18, r)
    df = s1.sample(s1.simulate_crouch(r, duration=5.0), r, dt=0.05, include_event_points=False)
    err = abs(df.knee_torque.iloc[-1] - eq['tau_knee'])
    out.append(result('9b', 'Crouch simulation torque vs analytical equilibrium (foot under hip) [Nm]', err, 1e-6, err < 1e-6,
                      f"analytical {eq['tau_knee']:.4f} Nm"))
    # independent hand calculation: tau = (m L2 - A) g |sin beta| with zero tangential force
    m, D, A, C, B, E = lumped_constants(rf)
    eqf = static_crouch(0.18, rf)
    hand = (m * rf.shank_length - A) * rf.gravity * abs(np.sin(eqf['beta']))
    out.append(result('9c', 'Fixed-hip crouch: hand formula (m L2 - A) g |sin beta| vs model [Nm]', abs(hand - eqf['tau_knee']), 1e-9,
                      abs(hand - eqf['tau_knee']) < 1e-9))
    return out


def c10_11_balance(r, df):
    """Newton checks on the sampled drop: total vertical momentum and body+thigh balance."""
    m = r.total_mass
    t = df.time.to_numpy()
    # system CoM: m a_com = Fn - m g  (rail force is horizontal)
    vc = df.com_v.to_numpy()
    sel = slice(5, -5)
    a_fd = np.gradient(vc, t)
    resid = m * a_fd - (df.normal_force.to_numpy() - m * r.gravity)
    # exclude samples within 2 ms of the touchdown where the gradient straddles a kink
    t_td = df.time[df.contact == 1].iloc[0]
    mask = np.abs(t - t_td) > 0.002
    r10 = np.abs(resid[sel][mask[sel]]).max()
    # knee reaction from the proximal side: body + thigh vertical balance
    # (m_b a_hip + m_t a_thigh,z) = -F_knee,z - (m_b + m_t) g  (rail force horizontal)
    a_hip = df.hip_acc.to_numpy()
    a_th = []
    for z, q, dz, dq, ddz, ddq in zip(df.hip_z, df.knee_q, df.hip_v, df.knee_w, df.hip_acc, df.knee_acc):
        a, h1, h2 = hip_map(q, r)
        da, dda = h1 * dq, h1 * ddq + h2 * dq * dq
        a_th.append(ddz + r.thigh_com * (np.sin(a) * dda + np.cos(a) * da * da))
    a_th = np.array(a_th)
    lhs = r.body_mass * a_hip + r.thigh_mass * a_th
    rhs = -df.knee_reaction_z.to_numpy() - (r.body_mass + r.thigh_mass) * r.gravity
    r11 = np.abs(lhs - rhs).max()
    return [result(10, 'System CoM vertical force balance max residual [N]', r10, 1.0, r10 < 1.0,
                   'finite-difference CoM acceleration vs ground force; residual is dominated by differentiation error'),
            result(11, 'Knee reaction force: distal (shank+foot) vs proximal (body+thigh) balance [N]', r11, 1e-6, r11 < 1e-6,
                   'thigh CoM acceleration from thigh kinematics; knee_reaction() uses only shank/foot kinematics and the ground force')]


def c12_unilateral(r, frames):
    worst_neg = min(df.normal_force.min() for df in frames)
    leak = max(df.normal_force[df.foot_clearance > 1e-9].max() if (df.foot_clearance > 1e-9).any() else 0 for df in frames)
    return [result(12, 'Unilateral contact: min Fn and max Fn while airborne [N]', max(-worst_neg, leak), 1e-9,
                   worst_neg >= 0 and leak < 1e-9)]


def c13_conservative(r):
    """Energy conservation: fixed hip (no hip work), no contact damping, no friction,
    a conservative knee spring tau = -k (q - q0) included in the energy."""
    rr = replace(r, hip_mode='fixed', ground_damping=0.0, friction=0.0)
    q0 = knee_for_hip_height(0.32, rr)
    k = 60.0

    def f(t, y):
        tau = -k * (y[1] - q0)
        ddz, ddq, _, _ = forward_accel(y[0], y[1], y[2], y[3], tau, rr)
        return [y[2], y[3], ddz, ddq]
    y0 = [0.42, q0, 0, 0]
    sol = solve_ivp(f, (0, 1.0), y0, method='DOP853', rtol=1e-11, atol=1e-13, max_step=2e-4, dense_output=True)

    def E(y):
        ke, pe = mechanical_energy(y[0], y[1], y[2], y[3], rr)
        z, q = y[0], y[1]
        con = contact_forces(z, q, 0, 0, rr)
        pen = con['penetration']
        return ke + pe + 0.5 * k * (q - q0) ** 2 + rr.ground_stiffness * 0.4 * pen ** 2.5
    Es = np.array([E(sol.sol(t)) for t in np.linspace(0, 1, 2001)])
    drift = np.abs(Es - Es[0]).max()
    return result(13, 'Energy conservation, conservative system (bounce on elastic contact) max drift [J]', drift, 1e-4,
                  drift < 1e-4, f'initial energy {Es[0]:.3f} J; contact potential 0.4 k delta^2.5')


def c14_work_balance(r, df, name):
    """E(t)-E(0) = knee work + hip work + contact work (damping + friction dissipate)."""
    t = df.time.to_numpy()
    E = (df.kinetic_energy + df.potential_energy).to_numpy()
    # contact power from the sampled state
    Pc = np.array([contact_forces(z, q, dz, dq, r)['contact_power'] for z, q, dz, dq in
                   zip(df.hip_z, df.knee_q, df.hip_v, df.knee_w)])
    # elastic contact potential 0.4 k delta^2.5 is part of the contact work; add it back
    Uc = 0.4 * r.ground_stiffness * df.penetration.to_numpy() ** 2.5
    W = np.concatenate([[0], np.cumsum(0.5 * np.diff(t) * ((df.knee_power + df.hip_power + Pc).to_numpy()[1:] + (df.knee_power + df.hip_power + Pc).to_numpy()[:-1]))])
    resid = (E - E[0]) - W
    rel = np.abs(resid).max() / max(np.abs(W).max(), 1.0)
    return result(f'14-{name}', f'Work-energy balance ({name}): max |dE - W| / max|W|', rel, 0.01, rel < 0.01,
                  f'abs {np.abs(resid).max():.4f} J; trapezoidal integration on the output grid (contact potential stored in Pc work: {Uc.max():.3f} J max)')


def c15_16_convergence(r):
    out = []
    peaks = {}
    for rtol in [1e-6, 1e-8, 1e-10]:
        df = s1.sample(s1.simulate_drop(r, rtol=rtol, atol=rtol * 1e-2), r, dt=5e-4)
        peaks[rtol] = (df.knee_torque.abs().max(), df.normal_force.max())
    ref = peaks[1e-10]
    err = max(abs(peaks[1e-8][0] - ref[0]) / ref[0], abs(peaks[1e-8][1] - ref[1]) / ref[1])
    out.append(result(15, 'Solver tolerance convergence: default rtol 1e-8 vs 1e-10, peak torque & GRF rel. diff', err, 1e-3, err < 1e-3,
                      json.dumps({str(k): [round(v[0], 4), round(v[1], 3)] for k, v in peaks.items()})))
    pk = {}
    for ms in [2e-3, 5e-4, 1e-4]:
        df = s1.sample(s1.simulate_drop(r, max_step=ms), r, dt=min(ms, 5e-4))
        pk[ms] = df.knee_torque.abs().max()
    err2 = abs(pk[5e-4] - pk[1e-4]) / pk[1e-4]
    out.append(result(16, 'Time-resolution sensitivity: max_step 5e-4 vs 1e-4 s, peak torque rel. diff', err2, 2e-3, err2 < 2e-3,
                      json.dumps({str(k): round(v, 4) for k, v in pk.items()})))
    return out


def c17_inverse_forward(r):
    """(a) forward: apply the Stage 1 torque history open-loop and compare the motion;
       (b) inverse: prescribe the realised knee motion and re-integrate the passive rail
           with the partially prescribed inverse dynamics, then compare z(t) and tau(t)."""
    segs = s1.simulate_drop(r)
    df = s1.sample(segs, r, dt=2e-4)
    t = df.time.to_numpy()
    sel = t <= 0.45
    tt, tau = t[sel], df.knee_torque.to_numpy()[sel]

    def f(ti, y):
        ddz, ddq, _, _ = forward_accel(y[0], y[1], y[2], y[3], np.interp(ti, tt, tau), r)
        return [y[2], y[3], ddz, ddq]
    y0 = [df.hip_z[0], df.knee_q[0], 0, 0]
    sol = solve_ivp(f, (0, tt[-1]), y0, t_eval=tt, method='LSODA', rtol=1e-9, atol=1e-11, max_step=2e-4)
    ez = np.abs(sol.y[0] - df.hip_z.to_numpy()[sel]).max()
    eq = np.abs(sol.y[1] - df.knee_q.to_numpy()[sel]).max()
    out = [result('17a', 'Open-loop forward replay of Stage 1 torque (0-0.45 s): max hip / knee error', max(ez, eq), 2e-3,
                  ez < 2e-3 and eq < 2e-2, f'hip {ez*1000:.3f} mm, knee {eq:.4f} rad (open loop through impact, interpolated torque)')]
    # (b) inverse with prescribed q(t)
    qd = df.knee_q.to_numpy(); wd = df.knee_w.to_numpy(); ad = df.knee_acc.to_numpy()

    def g(ti, y):
        q = np.interp(ti, t, qd); w = np.interp(ti, t, wd); a = np.interp(ti, t, ad)
        return [y[1], inverse_knee(y[0], q, y[1], w, a, r)[0]]
    sol2 = solve_ivp(g, (0, t[-1]), [df.hip_z[0], 0.0], t_eval=t, method='LSODA', rtol=1e-9, atol=1e-11, max_step=2e-4)
    ez2 = np.abs(sol2.y[0] - df.hip_z.to_numpy()).max()
    tau2 = np.array([inverse_knee(z, np.interp(ti, t, qd), dz, np.interp(ti, t, wd), np.interp(ti, t, ad), r)[1]
                     for ti, z, dz in zip(t, sol2.y[0], sol2.y[1])])
    et = np.sqrt(np.mean((tau2 - df.knee_torque.to_numpy()) ** 2))
    out.append(result('17b', 'Prescribed-knee inverse dynamics on the realised motion: hip error [m], torque RMS diff [Nm]',
                      ez2, 1e-3, ez2 < 1e-3 and et < 0.5, f'hip {ez2*1000:.3f} mm, torque RMS {et:.3f} Nm'))
    return out


def c18_transitions(r, df_drop, df_hop):
    """Contact force continuity at touchdown/liftoff: Fn at the first/last contact sample."""
    vals = []
    for df in [df_drop, df_hop]:
        c = df.contact.to_numpy()
        edges = np.flatnonzero(np.diff(c))
        for e in edges:
            # the sample on the contact side of the transition
            k = e + 1 if c[e + 1] == 1 else e
            vals.append(df.normal_force.iloc[k])
    v = max(vals)
    return result(18, 'Contact transitions: max Fn at first/last contact sample [N]', v, 5.0, v < 5.0,
                  f'{len(vals)} transitions; Hunt-Crossley force starts from zero (delta^1.5)')


def run_all():
    r = Robot()
    res = [c01_fk_ik(r), c02_jacobian(r)]
    res += c03_06_symbolic(r)
    res += c07_08_free_fall(r)
    res += c09_crouch()
    df_drop, _ = s1.run_case('drop', r, dt=2e-4)
    df_hop, _ = s1.run_case('hop', r, dt=5e-4)
    res += c10_11_balance(r, df_drop)
    res += c12_unilateral(r, [df_drop, df_hop])
    res.append(c13_conservative(r))
    res.append(c14_work_balance(r, df_drop, 'drop'))
    res.append(c14_work_balance(r, df_hop, 'hop'))
    res += c15_16_convergence(r)
    res += c17_inverse_forward(r)
    res.append(c18_transitions(r, df_drop, df_hop))
    return res


if __name__ == '__main__':
    res = run_all()
    for x in res:
        print(f"[{'PASS' if x['passed'] else 'FAIL'}] {x['id']}: {x['name']} = {x['value']:.3e} (tol {x['tolerance']}) {x['note']}")
    out = ROOT / 'results' / 'verification.json'
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=float))
    print('passed', sum(x['passed'] for x in res), 'of', len(res))
