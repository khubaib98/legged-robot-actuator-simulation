# Two-stage method

## Stage 1: actuator-independent requirements (`inverse_dynamics.py`)
No actuator parameter is imported or used. The knee is an ideal torque source.

1. **Legacy method rejected.** The original repository prescribed the knee angle as a function of time (quintic starting at the
   nominal impact time for the drop, a free-running sinusoid for the hop) and recovered the torque by inverse dynamics. Re-running it
   (fixed hip 0.65 rad) gives for the drop: peak ground force 806 N, peak knee torque 132 Nm, the knee absorbs only 0.15 J of the
   10.3 J released (the soft contact absorbs the rest), and the robot rebounds 86 mm. The leg is effectively locked at impact, so the
   envelope it produces is an artefact of the trajectory, not a requirement. The sinusoidal hop never leaves the ground (0 flights).
2. **Adopted method.** Event-synchronised task-space motion laws (THEORY.md section 6): fixed-posture free fall, touchdown detected
   by the integrator, constant-deceleration landing over a chosen stroke, critically damped recovery; hops use energy-law thrust to a
   takeoff speed regulated from apex to apex. The knee torque is obtained by model-based inverse dynamics (rigid-foot constrained in
   stance, partially prescribed in flight) while the plant keeps the compliant contact.
3. **Feasibility** (joint range, knee/hip clearance, penetration, friction cone, reachability: unreachable postures raise errors,
   nothing is silently clipped) is evaluated at every sample.
4. **Acceptance:** drop with no rebound flight and recovery to 0.30 m; hop with ≥ 5 consecutive valid hops (both metrics ≥ 0.10 m);
   crouch at 0.18 m for 60 s. Failed cases are never merged into the sizing envelope.
5. **Envelope:** time histories, peak/RMS torque, speed, power, positive/negative work and four-quadrant torque-speed points of the
   three accepted duty cycles (`results/stage1/envelope.csv`). This is a *credible* envelope for the stated motion choices, not a proven
   minimum: the stroke and cadence sweeps show how it moves.

## Stage 2: real actuators (`actuators.py`, `comparison.py`)
1. Commercial data (raw, with URLs) → converted inputs with provenance (`commercial_data/actuators.json`, Library page).
2. Static screening of every candidate against the Stage 1 envelope (`results/stage2/screening.csv`).
3. QDD (rigid gear, reflected inertia, current/voltage limits, dissipative friction) and SEA (independent motor coordinate, spring,
   hard stop, 30 Hz torque loop) plants run through the **same** motion laws, initial conditions and acceptance criteria.
4. Comparison A isolates compliance (same AK80-9 motor and 9:1 gear, SEA stiffness swept). Comparison B lets each architecture pick
   its best motor/spring. Sensitivity runs vary rotor inertia, gear efficiency, contact stiffness, SEA bandwidth and hip posture.
5. Controllers: the outer law is identical for both; QDD gets reflected-inertia feed-forward, SEA gets a pole-placed torque loop
   with motor-inertia feed-forward. Both were tuned by the same rule (no per-test hand tuning). Time-based tracking of the Stage 1
   reference (the brief's starting controller) was not used because touchdown timing shifts between plants; the phase-based law is
   the fair choice (working log).
