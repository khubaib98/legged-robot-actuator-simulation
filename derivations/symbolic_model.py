"""Independent SymPy derivation of the leg equations of motion (L = T - V).

Run:  python derivations/symbolic_model.py
It derives M(u), c(u, u_d), g(u) for u = [z, alpha, q] from the positions of every
rigid body, prints them, and compares them numerically against physics.full_dynamics
over many random configurations. It also checks the reduced fixed-hip expressions
quoted in the brief (section 7.3).
"""
import sys
from pathlib import Path
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

t = sp.symbols('t')
mb, mt, ms, mf, L1, L2, c1, c2, It, Is, If, g = sp.symbols('m_b m_t m_s m_f L_1 L_2 c_1 c_2 I_t I_s I_f g', positive=True)
z = sp.Function('z')(t)
al = sp.Function('alpha')(t)
q = sp.Function('q')(t)
be = al + q
u = [z, al, q]
ud = [sp.diff(x, t) for x in u]


def pos(dist_thigh, dist_shank):
    return sp.Matrix([dist_thigh * sp.sin(al) + dist_shank * sp.sin(be),
                      z - dist_thigh * sp.cos(al) - dist_shank * sp.cos(be)])


bodies = [  # (mass, rotational inertia, position, angular velocity)
    (mb, 0, sp.Matrix([0, z]), 0),                 # body: translates only (rail)
    (mt, It, pos(c1, 0), sp.diff(al, t)),           # thigh
    (ms, Is, pos(L1, c2), sp.diff(be, t)),          # shank
    (mf, If, pos(L1, L2), sp.diff(be, t)),          # foot sphere rigidly fixed to shank
]

T = 0
V = 0
for mass, inertia, p, w in bodies:
    v = sp.diff(p, t)
    T += sp.Rational(1, 2) * mass * (v.T * v)[0] + sp.Rational(1, 2) * inertia * w ** 2
    V += mass * g * p[1]
L = sp.simplify(T - V)

# Euler-Lagrange: d/dt(dL/du_d) - dL/du = generalised force
eqs = [sp.expand(sp.diff(sp.diff(L, ud[i]), t) - sp.diff(L, u[i])) for i in range(3)]
udd = [sp.diff(x, t, 2) for x in u]
M = sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.diff(eqs[i], udd[j])))
rest = [sp.simplify(eqs[i] - sum(M[i, j] * udd[j] for j in range(3))) for i in range(3)]
G = sp.Matrix([sp.simplify(sp.diff(V, x)) for x in u])
Cvec = sp.Matrix([sp.simplify(rest[i] - G[i]) for i in range(3)])

# replace functions by plain symbols for lambdify
zs, als, qs, dzs, dals, dqs = sp.symbols('z alpha q dz dalpha dq')
sub = {sp.diff(z, t): dzs, sp.diff(al, t): dals, sp.diff(q, t): dqs, z: zs, al: als, q: qs}
params = [mb, mt, ms, mf, L1, L2, c1, c2, It, Is, If, g]
args = [zs, als, qs, dzs, dals, dqs] + params
M_f = sp.lambdify(args, M.subs(sub), 'numpy')
C_f = sp.lambdify(args, Cvec.subs(sub), 'numpy')
G_f = sp.lambdify(args, G.subs(sub), 'numpy')

# foot-centre Jacobian (for the J^T F verification)
pf = pos(L1, L2).subs(sub)
J_f = sp.lambdify(args, pf.jacobian(sp.Matrix([zs, als, qs])), 'numpy')
T_f = sp.lambdify(args, T.subs(sub), 'numpy')


def param_values(r):
    return [r.body_mass, r.thigh_mass, r.shank_mass, r.foot_mass, r.thigh_length, r.shank_length,
            r.thigh_com, r.shank_com, r.thigh_inertia, r.shank_inertia, r.foot_inertia, r.gravity]


def compare(n=2000, seed=1):
    """Max absolute differences between symbolic and hand-coded M, c, g."""
    from config import Robot
    from physics import full_dynamics
    r = Robot()
    rng = np.random.default_rng(seed)
    pv = param_values(r)
    worst = dict(M=0.0, c=0.0, g=0.0, symmetry=0.0, min_eig=np.inf)
    for _ in range(n):
        zz, a, qq = rng.uniform(0, 1), rng.uniform(-np.pi, np.pi), rng.uniform(-np.pi, np.pi)
        dz, da, dq = rng.normal(0, 5, 3)
        Ms = np.array(M_f(zz, a, qq, dz, da, dq, *pv), dtype=float)
        Cs = np.array(C_f(zz, a, qq, dz, da, dq, *pv), dtype=float).ravel()
        Gs = np.array(G_f(zz, a, qq, dz, da, dq, *pv), dtype=float).ravel()
        Mn, cn, gn = full_dynamics(zz, a, qq, dz, da, dq, r)
        worst['M'] = max(worst['M'], np.abs(Ms - Mn).max())
        worst['c'] = max(worst['c'], np.abs(Cs - cn).max())
        worst['g'] = max(worst['g'], np.abs(Gs - gn).max())
        worst['symmetry'] = max(worst['symmetry'], np.abs(Mn - Mn.T).max())
        worst['min_eig'] = min(worst['min_eig'], np.linalg.eigvalsh(Mn).min())
    return worst


def fixed_hip_reduced():
    """Reduced (z, q) model with alpha constant: returns simplified M, c, g."""
    Mr = M.subs(sub).extract([0, 2], [0, 2]).subs(dals, 0)
    Cr = Cvec.subs(sub).subs(dals, 0).extract([0, 2], [0])
    Gr = G.subs(sub).extract([0, 2], [0])
    return sp.simplify(Mr), sp.simplify(Cr), sp.simplify(Gr)


if __name__ == '__main__':
    sp.init_printing(use_unicode=True)
    print('Mass matrix M(u):')
    sp.pprint(M.subs(sub))
    print('\nVelocity vector c(u, u_d):')
    sp.pprint(Cvec.subs(sub))
    print('\nGravity vector g(u):')
    sp.pprint(G.subs(sub))
    Mr, Cr, Gr = fixed_hip_reduced()
    print('\nFixed-hip reduced model (z, q):')
    sp.pprint(Mr); sp.pprint(Cr); sp.pprint(Gr)
    print('\nNumerical comparison against physics.full_dynamics:', compare())
