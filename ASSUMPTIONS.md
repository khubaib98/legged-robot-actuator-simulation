# Assumptions register

Status labels: CLIENT (fixed specification from the brief), PUBLISHED, DERIVED, ASSUMED, UNKNOWN.
Nothing labelled CLIENT may be changed to make a design pass.

| # | Item | Value | Status | Justification | Sensitivity studied |
|---|---|---|---|---|---|
| 1 | Original Maiden task document | not available | UNKNOWN | Not in the repository, project files or the user's Drive. All requirements taken from the execution brief. | n/a: must be re-checked |
| 2 | Masses, lengths, CoMs, inertias, foot radius | brief section 4 | CLIENT | | none (fixed) |
| 3 | Foot inertia | 0.4 m_f r_f^2 = 4.8e-6 kg m^2 | ASSUMED | solid sphere; negligible vs shank (6e-4) | no |
| 4 | Hip posture law | foot rolls under the hip | ASSUMED | Hip is an ideal actuator; fixed 0.65 rad makes the foot slide in stance and puts the knee 4.9 mm above the ground in the 0.18 m crouch | fixed angles 0.45-1.0 rad and foot-under-hip (studies page, Stage 2 sensitivity) |
| 5 | Knee actuator output angle | = q (relative) | ASSUMED | "ideal 1:1 linkage"; rotor kinetic energy uses N dq/dt (thigh rotation of the stator neglected) | no |
| 6 | Ground contact | Hunt-Crossley, k = 1.5e5 N/m^1.5, d = 0.6 s/m | ASSUMED | k equals a Hertz rubber pad with E* ~ 0.8 MPa | k 3e4-5e6, d 0.2-1.2 |
| 7 | Friction | mu = 0.7, v_s = 0.03 m/s | ASSUMED | rubber on floor | mu 0.3-1.0 |
| 8 | Maximum pad penetration | 10 mm | ASSUMED | validity limit of the small-strain Hertz model for a 20 mm sphere (flag, not a rejection) | via k sweep |
| 9 | Joint/collision limits | knee -2.6..-0.25 rad, hip >= 0.12 m, knee joint >= 0.04 m above ground | ASSUMED | housing sizes not specified | reported per run |
| 10 | Drop motion | touchdown hip 0.32 m, planned stroke 0.12 m, 10 ms force ramp, recover to 0.30 m | ASSUMED (design choice) | stroke chosen from the sweep: lowest torque that keeps the hip above the 0.18 m crouch height | stroke 0.04-0.14, touchdown 0.28-0.36 |
| 11 | Hop acceptance metric | >= 5 consecutive hops with foot clearance apex >= 0.10 m (leg in landing posture) AND CoM rise from liftoff >= 0.10 m | ASSUMED | brief leaves the apex reference open; requiring both prevents leg retraction from counting | both metrics reported |
| 12 | Hop cadence | touchdown/takeoff 0.32 m, stance compression 0.08 m | ASSUMED | sweep shows feasible range | 0.05-0.11 m, 0.30-0.34 m |
| 13 | Current convention | peak q-axis amplitude; Kt calibrated to published peak torque/current | DERIVED | manufacturer "ADC" unit undefined | effect on no-load speed reported per candidate |
| 14 | Equivalent phase resistance | R_LL / 2 | DERIVED | exact for star and delta terminal equivalence | no |
| 15 | Voltage limit | Vdc / sqrt(3) | DERIVED | linear SVPWM, i_d = 0, no field weakening | no |
| 16 | Gear efficiency | 0.90 | ASSUMED | single-stage planetary incl. bearings; not published | 0.80-0.97 |
| 17 | Gearbox output inertia | 2e-5 kg m^2 | ASSUMED | carrier/flange; small vs N^2 Jm (7e-3) | no |
| 18 | Rotor inertia meaning | motor side | ASSUMED | CubeMars "rotor inertia" | x0.5 and x1.5 |
| 19 | Thermal parameters | not published | UNKNOWN | temperature not predicted; copper loss and RMS/rated current reported | n/a |
| 20 | SEA spring | maraging-steel planar torsion spring, sigma = 900 MPa, utilisation 0.15, overhead 70 g | ASSUMED | strain-energy sizing | stiffness 75-1200 Nm/rad |
| 21 | SEA spring design torque | 1.5 x motor peak torque | ASSUMED | series spring torque overshoots motor torque at impact | travel violations reported |
| 22 | SEA torque loop | 30 Hz, zeta 0.7 pole placement | ASSUMED | typical SEA torque bandwidth | 15 and 60 Hz |
| 23 | Mounting overhead | 30 g | ASSUMED | bracket + linkage interface | no |
| 24 | Planned-acceleration cap | 60 m/s^2 | ASSUMED | keeps a lagging Stage 2 plant from requesting unbounded torque; never active in Stage 1 | no |
