"""Fast automated checks (run in CI). The full verification suite is verification/checks.py."""
import sys
from pathlib import Path
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'derivations'))

from config import Robot, DROP_CLEARANCE
from physics import full_dynamics, static_crouch, knee_for_hip_height, points, hip_map, forward_accel, inverse_knee
import inverse_dynamics as s1
from actuators import convert_candidate, candidate, drive, gear_output_torque, spring_design


def test_symbolic_matches_implementation():
    import symbolic_model as sm
    w = sm.compare(n=200)
    assert max(w['M'], w['c'], w['g']) < 1e-10
    assert w['min_eig'] > 0


def test_crouch_benchmark_fixed_hip():
    eq = static_crouch(0.18, Robot(hip_mode='fixed'))
    assert abs(eq['tau_knee'] - 7.37) < 0.01
    assert abs(eq['delta'] - (3.5 * 9.81 / 1.5e5) ** (2 / 3)) < 1e-12


def test_ik_roundtrip_and_rolling_constraint():
    r = Robot()
    for z in [0.18, 0.25, 0.32, 0.38]:
        q = knee_for_hip_height(z, r)
        assert abs(points(z, q, r)['foot'][1] - r.foot_radius) < 1e-9
        a, h1, _ = hip_map(q, r)
        assert abs(r.thigh_length * np.sin(a) + r.shank_length * np.sin(a + q) + r.foot_radius * (a + q)) < 1e-12


def test_unreachable_posture_rejected():
    assert knee_for_hip_height(0.60, Robot()) is None


def test_inverse_forward_pointwise():
    r = Robot()
    z, q, dz, dq, ddq = 0.30, -1.8, -0.5, 2.0, 30.0
    ddz, tau, _, _ = inverse_knee(z, q, dz, dq, ddq, r)
    ddz2, ddq2, _, _ = forward_accel(z, q, dz, dq, tau, r)
    assert abs(ddz - ddz2) < 1e-9 and abs(ddq - ddq2) < 1e-9


def test_free_fall_and_zero_torque():
    r = Robot()
    segs = s1.simulate_drop(r)
    sol = segs[0][2]
    assert abs(sol.t[-1] - np.sqrt(2 * DROP_CLEARANCE / r.gravity)) < 1e-6
    assert abs(-sol.y[2, -1] - np.sqrt(2 * r.gravity * DROP_CLEARANCE)) < 1e-5
    tau, _ = s1.control(0.1, sol.sol(0.1), 'flight', segs[0][1], r)
    assert abs(tau) < 1e-9


def test_electrical_power_consistency():
    p = convert_candidate(candidate('AK70-9_V3_KV60'))
    for w in [-300.0, 0.0, 250.0]:
        i, v, _, _ = drive(10.0, w, p)
        # 1.5 v i = tau_em w + 1.5 R i^2
        assert abs(1.5 * v * i - (p['kt'] * i * w + 1.5 * p['resistance'] * i * i)) < 1e-9
        assert abs(v) <= p['voltage'] / np.sqrt(3) + 1e-9


def test_transmission_friction_is_dissipative():
    p = convert_candidate(candidate('AK80-9_V3_KV100'))
    for i in [-20, -3, 0, 5, 25]:
        for w in [-10, -0.01, 0.01, 10]:
            tau, fr = gear_output_torque(i, w, p)
            assert fr * w >= 0  # friction power always dissipated


def test_spring_mass_scaling():
    a = spring_design(150, 30)['spring_mass']
    b = spring_design(300, 30)['spring_mass']
    assert abs(a / b - 2) < 1e-12
