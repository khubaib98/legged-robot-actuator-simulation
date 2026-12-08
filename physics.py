"""Rigid-body model of the rail-constrained single leg.

Coordinates (see THEORY.md, section 1)
    z      hip height above the ground plane                       [m]
    alpha  absolute thigh angle from the downward vertical          [rad]
    q      relative knee angle (shank relative to thigh)            [rad]
    beta   = alpha + q, absolute shank angle from downward vertical [rad]
A positive angle rotates a link from "pointing down" towards +x (counter-clockwise
when +x is to the right and +z is up). In the default postures the knee is flexed
with q < 0, so the shank points backwards (beta < 0).

The hip is an ideal actuator that enforces alpha = h(q) (config.Robot.hip_mode).
The body slides on a passive vertical rail, so there is no actuator on z.

Full 3-coordinate equations (derived by hand and checked symbolically in
derivations/symbolic_model.py):
    M(u) u_dd + c(u, u_d) + g(u) = [0, tau_hip, tau_knee] + Q_contact
with u = [z, alpha, q].
"""
import numpy as np


# ----------------------------------------------------------------------------- constants

def lumped_constants(r):
    """Inertial constants appearing in the equations of motion.

    m : total translating mass
    D : first moment of thigh + distal masses about the hip        (kg m)
    A : first moment of shank + foot about the knee                (kg m)
    C : thigh inertia about the hip including the distal point mass (kg m^2)
    B : shank + foot inertia about the knee                         (kg m^2)
    E : L1 * A, thigh-shank coupling                                (kg m^2)
    """
    m = r.total_mass
    distal = r.shank_mass + r.foot_mass
    D = r.thigh_mass * r.thigh_com + distal * r.thigh_length
    A = r.shank_mass * r.shank_com + r.foot_mass * r.shank_length
    C = r.thigh_inertia + r.thigh_mass * r.thigh_com ** 2 + distal * r.thigh_length ** 2
    B = (r.shank_inertia + r.shank_mass * r.shank_com ** 2
         + r.foot_mass * r.shank_length ** 2 + r.foot_inertia)
    E = r.thigh_length * A
    return m, D, A, C, B, E


def hip_map(q, r):
    """Ideal hip posture law alpha = h(q). Returns (alpha, h'(q), h''(q)).

    'fixed'          : alpha = fixed_hip_angle (legacy assumption).
    'foot_under_hip' : the hip keeps the foot sphere rolling without slip directly
                       under the hip:  F(alpha, q) = L1 sin(alpha) + L2 sin(beta)
                       + rf * beta = 0. h' and h'' follow from implicit differentiation.
    """
    if r.hip_mode == 'fixed':
        return r.fixed_hip_angle, 0.0, 0.0
    if r.hip_mode != 'foot_under_hip':
        raise ValueError(f'unknown hip_mode {r.hip_mode!r}')
    L1, L2, rf = r.thigh_length, r.shank_length, r.foot_radius
    a = -0.5 * q  # exact for rf = 0; Newton refinement below
    for _ in range(30):
        b = a + q
        F = L1 * np.sin(a) + L2 * np.sin(b) + rf * b
        Fa = L1 * np.cos(a) + L2 * np.cos(b) + rf
        step = F / Fa
        a -= step
        if abs(step) < 1e-15:
            break
    b = a + q
    Fa = L1 * np.cos(a) + L2 * np.cos(b) + rf
    Fq = L2 * np.cos(b) + rf
    h1 = -Fq / Fa
    Faa = -L1 * np.sin(a) - L2 * np.sin(b)
    Faq = -L2 * np.sin(b)
    Fqq = -L2 * np.sin(b)
    h2 = -(Faa * h1 * h1 + 2 * Faq * h1 + Fqq) / Fa
    return a, h1, h2


def hip_angle(q, r):
    return hip_map(q, r)[0]


# ----------------------------------------------------------------------------- kinematics

def points(z, q, r):
    """Positions (x, z) of every relevant point for posture (z, q)."""
    a = hip_angle(q, r)
    b = a + q
    L1, L2 = r.thigh_length, r.shank_length
    hip = np.array([0.0, z])
    thigh_com = hip + r.thigh_com * np.array([np.sin(a), -np.cos(a)])
    knee = hip + L1 * np.array([np.sin(a), -np.cos(a)])
    shank_com = knee + r.shank_com * np.array([np.sin(b), -np.cos(b)])
    foot = knee + L2 * np.array([np.sin(b), -np.cos(b)])
    contact = foot - np.array([0.0, r.foot_radius])
    m = r.total_mass
    com = (r.body_mass * hip + r.thigh_mass * thigh_com + r.shank_mass * shank_com
           + r.foot_mass * foot) / m
    return dict(hip=hip, thigh_com=thigh_com, knee=knee, shank_com=shank_com,
                foot=foot, contact=contact, com=com)


def foot_clearance(z, q, r):
    """Height of the lowest point of the foot sphere above the ground [m]."""
    return points(z, q, r)['foot'][1] - r.foot_radius


def point_kinematics(z, q, dz, dq, ddz, ddq, r, distance_on_shank):
    """Velocity and acceleration of a point on the shank at given distance from knee."""
    a, h1, h2 = hip_map(q, r)
    b = a + q
    da, dda = h1 * dq, h1 * ddq + h2 * dq * dq
    db, ddb = da + dq, dda + ddq
    L1, c = r.thigh_length, distance_on_shank
    v = np.array([L1 * np.cos(a) * da + c * np.cos(b) * db,
                  dz + L1 * np.sin(a) * da + c * np.sin(b) * db])
    acc = np.array([L1 * (np.cos(a) * dda - np.sin(a) * da ** 2) + c * (np.cos(b) * ddb - np.sin(b) * db ** 2),
                    ddz + L1 * (np.sin(a) * dda + np.cos(a) * da ** 2) + c * (np.sin(b) * ddb + np.cos(b) * db ** 2)])
    return v, acc


def leg_height(q, r):
    """Vertical hip-to-foot-centre distance l(q) and its derivatives dl/dq, d2l/dq2."""
    a, h1, h2 = hip_map(q, r)
    b = a + q
    L1, L2 = r.thigh_length, r.shank_length
    ell = L1 * np.cos(a) + L2 * np.cos(b)
    d1 = -L1 * np.sin(a) * h1 - L2 * np.sin(b) * (1 + h1)
    d2 = (-L1 * np.cos(a) * h1 ** 2 - L1 * np.sin(a) * h2
          - L2 * np.cos(b) * (1 + h1) ** 2 - L2 * np.sin(b) * h2)
    return ell, d1, d2


def knee_for_hip_height(z, r, penetration=0.0, tol=1e-12):
    """Inverse kinematics: knee angle (flexed branch, q<0) with the foot centre at
    height foot_radius - penetration. Returns None if the posture is unreachable
    (no silent clipping)."""
    target = z - (r.foot_radius - penetration)
    qs = np.linspace(-3.1, -1e-3, 3101)
    ells = np.array([leg_height(q, r)[0] for q in qs])
    err = ells - target
    idx = np.flatnonzero(np.sign(err[:-1]) != np.sign(err[1:]))
    if len(idx) == 0:
        return None
    # leg extends monotonically towards q -> 0 on the flexed branch; take the root
    # closest to the straight leg (the physically used branch)
    i = idx[-1]
    lo, hi = qs[i], qs[i + 1]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if np.sign(leg_height(mid, r)[0] - target) == np.sign(err[i]):
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


# ----------------------------------------------------------------------------- dynamics

def full_dynamics(z, alpha, q, dz, dalpha, dq, r):
    """Mass matrix M (3x3), velocity vector c and gravity vector g for u=[z, alpha, q]."""
    m, D, A, C, B, E = lumped_constants(r)
    g0 = r.gravity
    b = alpha + q
    db = dalpha + dq
    sa, ca, sb, cb = np.sin(alpha), np.cos(alpha), np.sin(b), np.cos(b)
    M = np.array([
        [m, D * sa + A * sb, A * sb],
        [D * sa + A * sb, C + B + 2 * E * np.cos(q), B + E * np.cos(q)],
        [A * sb, B + E * np.cos(q), B],
    ])
    c = np.array([
        D * ca * dalpha ** 2 + A * cb * db ** 2,
        -E * np.sin(q) * dq * (2 * dalpha + dq),
        E * np.sin(q) * dalpha ** 2,
    ])
    g = np.array([m * g0, g0 * (D * sa + A * sb), g0 * A * sb])
    return M, c, g


def contact_forces(z, q, dz, dq, r):
    """Hunt-Crossley normal force and regularised Coulomb friction.

    Returns dict with Fn, Fx (forces on the foot from the ground), penetration,
    penetration rate, slip velocity of the contact point and the generalised
    contact forces Q for u=[z, alpha, q].
    """
    a, h1, _ = hip_map(q, r)
    b = a + q
    da = h1 * dq
    db = da + dq
    L1, L2, rf = r.thigh_length, r.shank_length, r.foot_radius
    zf = z - L1 * np.cos(a) - L2 * np.cos(b)
    vzf = dz + L1 * np.sin(a) * da + L2 * np.sin(b) * db
    vxf = L1 * np.cos(a) * da + L2 * np.cos(b) * db
    arm = rf if r.contact_at_sphere_bottom else 0.0
    vx_contact = vxf + arm * db   # rigid sphere: v_P = v_centre + omega x (-rf e_z)
    pen = rf - zf
    pen_rate = -vzf
    if pen > 0:
        Fn = r.ground_stiffness * pen ** 1.5 * max(0.0, 1.0 + r.ground_damping * pen_rate)
    else:
        Fn = 0.0
    Fx = -r.friction * Fn * np.tanh(vx_contact / r.slip_speed)
    # Jacobians of the contact point w.r.t. u = [z, alpha, q]
    Jz = np.array([1.0, L1 * np.sin(a) + L2 * np.sin(b), L2 * np.sin(b)])
    Jx = np.array([0.0, L1 * np.cos(a) + L2 * np.cos(b) + arm, L2 * np.cos(b) + arm])
    Q = Jz * Fn + Jx * Fx
    return dict(Fn=Fn, Fx=Fx, penetration=max(pen, 0.0), pen_rate=pen_rate,
                slip=vx_contact, Q=Q, Jz=Jz, Jx=Jx, clearance=zf - rf, foot_vz=vzf,
                contact_power=Fn * vzf + Fx * vx_contact)


def _state3(z, q, dz, dq, r):
    a, h1, _ = hip_map(q, r)
    return z, a, q, dz, h1 * dq, dq


def reduced_matrices(z, q, dz, dq, r, extra_knee_inertia=0.0):
    """Rows of the dynamics after enforcing alpha = h(q).

    Returns (R, rhs_z, rhs_q, row_alpha, bias_alpha, contact) such that
        R[0] @ [ddz, ddq] = rhs_z                (passive rail row)
        R[1] @ [ddz, ddq] = tau_knee + rhs_q     (knee row)
    and the ideal hip torque is tau_hip = row_alpha @ [ddz, ddq] + bias_alpha.
    extra_knee_inertia adds a rotor/transmission inertia rigidly geared to q (QDD).
    """
    al, h1, h2 = hip_map(q, r)
    M, c, g = full_dynamics(z, al, q, dz, h1 * dq, dq, r)
    # u_dd = T [ddz, ddq] + [0, h'' dq^2, 0]
    T = np.array([[1.0, 0.0], [0.0, h1], [0.0, 1.0]])
    MT = M @ T
    c = c + M[:, 1] * h2 * dq * dq
    con = contact_forces(z, q, dz, dq, r)
    Q = con['Q']
    R = np.array([MT[0], MT[2]])
    R[1, 1] += extra_knee_inertia
    rhs_z = Q[0] - c[0] - g[0]
    rhs_q = Q[2] - c[2] - g[2]
    row_alpha = MT[1]
    bias_alpha = c[1] + g[1] - Q[1]
    return R, rhs_z, rhs_q, row_alpha, bias_alpha, con


def forward_accel(z, q, dz, dq, tau_knee, r, extra_knee_inertia=0.0):
    """Forward dynamics: given the knee torque, return ddz, ddq, hip torque, contact."""
    R, rz, rq, ra, ba, con = reduced_matrices(z, q, dz, dq, r, extra_knee_inertia)
    acc = np.linalg.solve(R, np.array([rz, rq + tau_knee]))
    tau_hip = ra @ acc + ba
    return acc[0], acc[1], tau_hip, con


def inverse_knee(z, q, dz, dq, ddq, r):
    """Partially prescribed inverse dynamics: given the knee acceleration, solve the
    passive rail row for ddz, then return the knee torque required."""
    R, rz, rq, ra, ba, con = reduced_matrices(z, q, dz, dq, r)
    ddz = (rz - R[0, 1] * ddq) / R[0, 0]
    tau = R[1, 0] * ddz + R[1, 1] * ddq - rq
    tau_hip = ra @ np.array([ddz, ddq]) + ba
    return ddz, tau, tau_hip, con


def mechanical_energy(z, q, dz, dq, r):
    """Kinetic + gravitational potential energy of the whole robot [J] (ground at z=0)."""
    z3, al, q3, dz3, dal, dq3 = _state3(z, q, dz, dq, r)
    M, _, _ = full_dynamics(z3, al, q3, dz3, dal, dq3, r)
    u_d = np.array([dz3, dal, dq3])
    kinetic = 0.5 * u_d @ M @ u_d
    p = points(z, q, r)
    potential = r.gravity * (r.body_mass * p['hip'][1] + r.thigh_mass * p['thigh_com'][1]
                             + r.shank_mass * p['shank_com'][1] + r.foot_mass * p['foot'][1])
    return kinetic, potential


def knee_reaction(z, q, dz, dq, ddz, ddq, con, r):
    """Force exerted by the thigh on the shank at the knee (x, z) [N], from Newton's law
    on the shank + foot subsystem: F_knee = sum(m a) - F_ground + m g."""
    _, a_s = point_kinematics(z, q, dz, dq, ddz, ddq, r, r.shank_com)
    _, a_f = point_kinematics(z, q, dz, dq, ddz, ddq, r, r.shank_length)
    ms, mf, g0 = r.shank_mass, r.foot_mass, r.gravity
    F = ms * a_s + mf * a_f - np.array([con['Fx'], con['Fn']]) + np.array([0.0, (ms + mf) * g0])
    return F


def com_state(z, q, dz, dq, r):
    """System centre-of-mass height and vertical velocity."""
    p = points(z, q, r)
    eps = 1e-7
    p2 = points(z + dz * eps, q + dq * eps, r)
    return p['com'][1], (p2['com'][1] - p['com'][1]) / eps


def static_crouch(z_hip, r):
    """Analytical static equilibrium at hip height z_hip with the compliant contact.

    The foot penetrates delta0 = (m g / k)^(2/3); with zero velocity the rail row gives
    Fn = m g, and the knee row gives tau = g_q - Q_q (static tangential force assumed 0).
    Returns dict(q, delta, tau_knee, tau_hip, Fn).
    """
    m = r.total_mass
    delta = (m * r.gravity / r.ground_stiffness) ** (2.0 / 3.0)
    q = knee_for_hip_height(z_hip, r, penetration=delta)
    if q is None:
        return None
    a = hip_angle(q, r)
    b = a + q
    _, D, A, _, _, _ = lumped_constants(r)
    Fn = m * r.gravity
    tau_knee = r.gravity * A * np.sin(b) - r.shank_length * np.sin(b) * Fn
    tau_hip = r.gravity * (D * np.sin(a) + A * np.sin(b)) - (r.thigh_length * np.sin(a) + r.shank_length * np.sin(b)) * Fn
    return dict(q=q, alpha=a, beta=b, delta=delta, tau_knee=tau_knee, tau_hip=tau_hip, Fn=Fn)


def feasibility(z, q, pen, Fn, Fx, r, lim):
    """Geometric/contact feasibility flags for one sample (section 10)."""
    p = points(z, q, r)
    a = hip_angle(q, r)
    b = a + q
    flags = {
        'knee_limit': not (lim.knee_min <= q <= lim.knee_max),
        'hip_low': z < lim.min_hip_height,
        'knee_ground': p['knee'][1] < lim.min_knee_height,
        'thigh_ground': min(p['hip'][1], p['knee'][1]) < 0.0,
        'shank_ground': p['knee'][1] < r.foot_radius * 0.5 and abs(np.sin(b)) > 0.95,
        'penetration': pen > lim.max_penetration,
        'friction_cone': Fn > 1.0 and abs(Fx) > lim.max_friction_ratio * Fn * 1.0001,
    }
    return flags
