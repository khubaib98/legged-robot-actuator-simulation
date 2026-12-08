### What the verification suite checks

`python verification/checks.py` runs 25 independent checks (brief section 12) and writes `results/verification.json`.
`python -m pytest tests` runs the fast subset in CI.

* Symbolic Lagrangian derivation (SymPy, `derivations/symbolic_model.py`) against the hand-coded 3-coordinate model.
* Finite-difference checks of every analytical derivative (hip posture law, leg height, contact-point velocity).
* Analytical free fall (0.2473 s, 2.426 m/s, 10.30 J, 8.49 kg m/s) and zero knee torque in fixed-posture free fall.
* Static crouch: 7.37 Nm benchmark (fixed hip 0.65 rad) and the foot-under-hip equilibrium.
* Newton balances: system CoM vs ground force; knee reaction computed from the distal side vs the proximal side.
* Energy conservation of a conservative configuration, and the full work-energy balance with actuation, contact damping and friction.
* Solver tolerance and step-size convergence; inverse-to-forward consistency both ways (open-loop torque replay, and
  prescribed-knee re-integration of the passive rail).

A first version of check 11 used a second finite difference of the thigh CoM and failed (17 N residual) because the
differentiation breaks down across the impact. It was replaced by the exact thigh acceleration (residual 6e-14 N); the
failure is recorded in the working log.
