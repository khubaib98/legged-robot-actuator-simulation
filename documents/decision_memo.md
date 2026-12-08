# Decision memo: knee actuator for the rail-constrained single leg

Date: 8 December 2026. Basis: simulation only (no hardware, Isaac Sim model written but not executed). All numbers come from `results/` in this repository and can be regenerated with `python scripts/run_studies.py`.

## 1. Recommendation

**Use a quasi-direct-drive (QDD) knee, built around the CubeMars AK70-9 V3 KV60 (9:1).** It is the only screened commercial module whose published peak torque (29.2 Nm) covers the 25.2 Nm the drop requires with margin (+16 %). In the full electromechanical simulation it completes the drop, eight valid hops and the 60 s crouch at 0.57 kg (module plus 30 g mounting), never reaching its current or voltage limit.

A series elastic actuator (SEA) also passes every test, but it does not earn its extra mass and complexity here. Its one clear advantage is a 30 % lower landing impact force, and that force is not what sizes the knee. It needs 80 to 250 g more mass, a 19 % higher peak knee torque (the spring overshoots), more parts and a second control loop. It gives no energy benefit in hopping or in the crouch.

Confidence is moderate. The choice is robust to every sensitivity tested, but it rests on an assumed gearbox efficiency, an assumed foot/ground contact model and the shared torque-law controller. Section 5 lists what would change the answer.

## 2. What the knee has to do (Stage 1, actuator-independent)

The fixed client geometry, masses and 48 V bus were used unchanged. The hip follows a posture law that keeps the foot under the hip (rolling contact, no scrubbing), as agreed with the client on 8 Dec. A constant hip angle was examined as a sensitivity case: no single constant angle passes all three tests without the knee or shank touching the ground.

| Test | Peak knee torque | Peak knee speed | Other |
|---|---|---|---|
| Drop, 0.30 m foot clearance, 0.12 m landing stroke | 25.2 Nm | 15.2 rad/s | peak ground force 145 N |
| Continuous hops, foot apex and CoM rise both ≥ 0.10 m | 17.9 Nm | ≈ 10 rad/s | 8 valid hops, ≈ 1.9 Hz, RMS 8.4 Nm |
| Crouch, 0.18 m hip height, 60 s | 6.43 Nm (static) | 0 | matches analytical value |

The drop sizes the actuator. Its peak torque depends mainly on the landing stroke the controller allows: 40 Nm at 0.06 m, 25 Nm at 0.12 m and 23 Nm at 0.14 m, where the hip dips below the crouch height. The 0.12 m stroke is a design choice, recorded in ASSUMPTIONS.md. The legacy model's 132 Nm drop torque was an artefact of a time-scheduled trajectory that locked the knee at impact, and it was discarded.

## 3. Comparison A: the same motor as QDD and as SEA

Both architectures use the AK80-9 V3 (9:1), the same controller law, the same 40 A project current cap and the same electrical model. The SEA spring sits between the gearbox output and the knee. Its torque loop is closed at 30 Hz (or at the spring's own natural frequency if that is higher). Each spring is sized for 1.5 × motor peak torque, and its mass is included.

| Design | Mass (kg) | Drop peak ground force (N) | Drop peak knee torque (Nm) | Drop current-limit time (ms) | Hop electrical energy per hop (J) | Crouch copper loss (W) |
|---|---|---|---|---|---|---|
| QDD | 0.52 | 257 | 24.6 | 0 | 12.9 | 6.2 |
| SEA k = 75 Nm/rad | 0.77 | 177 | 31.4 | 55 | 15.2 | 6.2 |
| SEA k = 150 | 0.68 | 171 | 29.7 | 49 | 13.3 | 6.2 |
| SEA k = 300 | 0.64 | 171 | 29.1 | 22 | 13.0 | 6.2 |
| SEA k = 600 | 0.61 | 166 | 27.6 | 11 | 13.1 | 6.2 |
| SEA k = 1200 | 0.60 | 163 | 26.4 | 0 | 13.1 | 6.2 |

What isolating the architecture shows:

- **Impact:** the spring cuts the peak ground force by about a third.
- **Peak torque:** the knee sees more peak torque, because the motor side keeps moving after touchdown and the spring overshoots. Softer springs make this worse and saturate the current for longer.
- **Hopping:** energy per hop is equal or higher. Under this controller the spring stores at most 0.5 to 7 J and returns it at the wrong time, so nothing is recycled.
- **Crouch:** identical for every design. A spring cannot reduce a static holding torque.
- **Voltage:** never limiting. Peak voltage is 11 V of the 27.7 V available on the q axis.

## 4. Comparison B: each architecture with its best motor and spring

Each architecture could use any screened motor, and the SEA any of three springs.

| Design | Mass (kg) | Drop: peak force / knee torque | Hop: valid hops, J per hop, RMS current / rated | Crouch: current, copper loss | Limits hit |
|---|---|---|---|---|---|
| **QDD AK70-9 V3** | **0.57** | 233 N / 25.1 Nm | 8, 14.0 J, 1.04 | 4.6 A, 7.5 W | none |
| QDD AK80-9 V3 | 0.52 | 257 N / 24.6 Nm | 8, 12.9 J, 0.85 | 7.2 A, 6.2 W | none in simulation (published peak 22 Nm, see §5) |
| QDD AK70-10 | 0.65 | 238 N / 24.8 Nm | 8, 12.4 J, 1.04 | 5.3 A, 5.7 W | none in simulation (published peak 24.8 Nm) |
| SEA AK70-9 k = 300 | 0.72 | 164 N / 29.8 Nm | 8, 14.1 J, 1.08 | 4.6 A, 7.5 W | none |
| SEA AK70-9 k = 600 | 0.68 | 168 N / 28.0 Nm | 8, 14.2 J, 1.07 | 4.6 A, 7.5 W | none |
| SEA AK70-9 k = 150 | 0.80 | 175 N / 30.4 Nm | 8, 14.4 J, 1.10 | 4.6 A, 7.5 W | mass at the 0.80 kg limit |
| SEA AK80-9 k = 300 | 0.64 | 171 N / 29.1 Nm | 8, 13.0 J, 0.89 | 7.2 A, 6.2 W | current limit for 22 ms |
| SEA AK60-39 (39:1) | 1.09 to 1.82 | — | — | 1.3 A, 0.8 W | mass, voltage and current |

All motors that are not listed (AK10-9, GO-M8010-6, HEBI X8 series) were rejected at screening: too heavy, not rated for 48 V, or ten times too slow.

The AK60-39 is the only design that would cut crouch losses substantially (0.8 W against 6 to 7.5 W), thanks to its 39:1 reduction. However, it hits the voltage limit at drop speeds, and with a spring sized for its 72 Nm peak it is far over the mass budget. It is not viable here.

Among the viable designs, the best SEA (AK70-9 with k = 600) is 110 g heavier than the best QDD on the same motor. It has a 12 % higher peak knee torque and the same energy per hop and crouch loss. What it buys is a 28 % lower landing impact force.

## 5. Conditions that would change the answer

Sensitivity runs used the AK70-9 V3, with the SEA at k = 300. Each row varies one input.

| Change | Effect on QDD | Effect on SEA | Changes the decision? |
|---|---|---|---|
| Ground 10 × stiffer (1.5e6 N/m^1.5) | Impact force 233 → 491 N; knee torque 25.5 Nm | Impact force about 170 N | Only if the gearbox shock rating is below the transmitted load (rating unknown) |
| Ground 3 × softer | 213 N | 183 N | No |
| Rotor inertia ± 50 % | Impact force 180 to 275 N | — | No |
| Gearbox efficiency 0.80 / 0.97 | Drop peak 29.7 / 22.5 Nm; hop energy 15.9 / 13.0 J | — | No, but see the AK80-9 note below |
| SEA torque loop 15 or 60 Hz | — | 60 Hz: impact force 157 N, peak 26 Nm, brief current limit | No |
| Constant hip angle (0.65 rad) | Hop RMS current 1.39 × rated, 25.6 J per hop; crouch 8.2 Nm | Same thermal problem; impact force 149 vs 323 N | No, but it makes the hop thermally marginal for both |

The SEA would become the better choice if any of these held:

- **Gearbox shock rating.** The planetary gearbox's shock or impact rating turns out to be below the transient loads a rigid QDD transmits on a hard floor. This rating is not published (UNKNOWN), and the rigid-gear model has no backlash or tooth compliance.
- **Energy-recycling controller.** A hopping controller designed to store energy in the spring is adopted. With the shared controller the knee does about 7 J of positive work per hop, and the k = 150 spring could hold up to 6 J, so a tuned spring-resonant hop might lower energy per hop. This was not tested.
- **Repeated landings.** The robot must survive repeated uncontrolled landings where impact force, not knee torque, sets the life of the gearbox or the leg structure.

**AK80-9 as a lighter alternative.** In simulation the AK80-9 passes the drop with 24.6 Nm, above its published 22 Nm peak, at only 24.5 A. The peak happens while the knee is being back-driven, and the model assumes gearbox friction then adds to the output torque. That margin depends on the assumed 0.90 efficiency and on a friction model that has not been measured. It should not be relied on without a bench test. AK80-9 also had the largest Kt inconsistency in its published data: the model's no-load speed is 22 % below the published value.

**Recovery after the drop.** Several designs (AK70-9 and AK80-8, both architectures) still recover their stand height at 9 mm/s when the 1.5 s window ends, and finish 11 mm short. This is because the shared controller has no position feedback and these gearboxes have more Coulomb friction. It is a controller limitation, not an architecture difference, and it is why the landing criterion was changed during the study to "no rebound and hip above its limit" (logged at 08:30).

## 6. Unresolved items

- **Isaac Sim.** The model (`isaac_sim/`) is written against the Isaac Sim 5.0 API but has **not been run**, because no GPU machine was available. Cross-validation against the Python model is therefore outstanding.
- **Thermal behaviour.** Thermal resistances and time constants are not published for the CubeMars modules. During the hop, the AK70-9 RMS current is 1.04 × rated for about 4.5 s, and 1.39 × rated with a fixed hip. Whether that is acceptable depends on data we do not have.
- **Kt/Ke consistency.** Kt was calibrated to the published peak torque at the published peak current. The vendor's own Kt, Kv and torque figures disagree with each other by up to 22 %.
- **Contact model.** Contact parameters (Hunt–Crossley stiffness 1.5e5, damping 0.6, friction 0.7) are ASSUMED. The impact-force comparison scales with them; the torque requirement barely does.
- **Hip actuator.** The hip is treated as ideal. Its required torque and power are reported in Stage 1 but no hip motor was sized.

## 7. Recommended hardware tests (in order)

1. **Bench torque–current map** of the AK70-9 (and AK80-9) in motoring and back-driven quadrants up to peak current. This settles Kt, the efficiency and whether the AK80-9 margin is real.
2. **Drop test on the real foot and floor** with a load cell under the foot and current logging. Measure the contact stiffness and damping, compare the impact force with the 233 N prediction and refit the contact model.
3. **Gearbox shock test, or a vendor statement,** on the planetary stage's allowable transient torque.
4. **Thermal soak:** 60 s crouch at 4.6 A and 30 s of continuous hopping, logging winding temperature (from the driver) to fit a thermal model.
5. **Isaac Sim run** of `isaac_sim/leg_isaac.py` on a GPU workstation, followed by `isaac_sim/compare.py` against these results.
