# Decision memo: knee actuator for the rail-constrained single leg (revision 2)

Date: 16 December 2026. Basis: simulation only (no hardware). Revision 1 (8 Dec) recommended a QDD. This revision adds a literature-grounded testbench (`matlab/qdd_sea_testbench.m`), actuator-alone bench tests, use-case variations and a scored decision, and the recommendation changes. The reason is in section 3. The literature review behind each criterion is a separate document ("QDD vs SEA knee actuator: literature review and test criteria").

## 1. Preliminary recommendation

**Use a stiff series elastic actuator: the CubeMars AK70-9 V3 KV60 (9:1) with a series torsion spring of about 1200 to 2400 Nm/rad.** Start the spring design at 2400 Nm/rad. At that stiffness the actuator:

- weighs 0.65 kg (budget 0.80 kg);
- passes all three client tests and all six use-case variations;
- keeps the torque carried by the gearbox below the motor's 29.2 Nm peak in the nominal drop (25.8 Nm), against 31.2 Nm for the QDD;
- halves the gearbox shock on a hard floor (31 Nm against 62 Nm for the QDD);
- costs about the same energy per hop as the QDD (11.3 J against 11.1 J) and the same crouch heat;
- keeps a 93 Hz torque bandwidth, well above what the motions need.

The result does not hinge on the weights. A stiff SEA (1200 to 4800 Nm/rad) wins 95 % of 5000 random weight sets, and the QDD wins under 5 %. A different normalisation method gives the same winner.

**Fallback:** the QDD (same motor, no spring), if bench tests show the real gearbox is compliant enough, or strong enough, to take the impact loads (section 5). Soft springs (150 to 300 Nm/rad) are not recommended. They are heavier, saturate the motor current in the 0.40 m drop, and give no landing benefit over a stiff spring.

## 2. How the comparison was done

- **Designs.** All use the AK70-9 V3 KV60, the only screened motor rated above the 25.2 Nm the drop requires:
  - a QDD (motor and gearbox drive the knee directly);
  - an SEA (gearbox output drives the knee through a spring) at k = 150, 300, 600, 1200, 2400 and 4800 Nm/rad. Each spring is sized for 1.5 × motor peak torque, and its mass comes from strain energy plus 70 g for the carrier and encoder.

  Both architectures use the same motion laws, the same 23.8 A current limit and the same 48 V bus.
- **Bench tests (actuator alone):**
  - B1, large-force bandwidth (Robinson et al. 1999): how much torque the actuator can produce at each frequency before current or voltage saturates.
  - B2, output impedance (Pratt & Williamson 1995): how hard the knee is to move with zero torque command.
  - B3, impact mitigation factor at touchdown (Wensing et al. 2017): how much the actuator adds to the effective mass the ground meets at impact.
- **Robot runs:**
  - the three client tests (drop 0.30 m, hops ≥ 0.10 m, crouch 60 s);
  - use-case variations: drops from 0.20 and 0.40 m, drops on a soft and a hard floor, and hops ≥ 0.15 m.

  That is 8 runs per design, 56 in total. Every design passed every run.
- **Decision:**
  - Gates: mass ≤ 0.80 kg, all client tests passed, no spring hard-stop contact. SEA k = 150 fails on mass (0.800 kg, zero margin).
  - Scoring: nine weighted criteria, each tied to a source in the review: torque margin, landing force, impact mitigation, gearbox shock, heat, energy per hop, torque tracking, mass and robustness.
  - Sensitivity: the winner is checked across random weights.

## 3. What changed since revision 1, and why

Revision 1 compared the torque the motor and gearbox apply to the knee. For a QDD that leaves out one load: at touchdown the knee is forced to flex suddenly, and the motor's rotor (reflected inertia 0.0070 kg m² through the 9:1 gearbox) has to be accelerated with it. The gear teeth carry that extra inertial torque. The testbench now records the torque at the gearbox output for both designs. This is the effect Wensing et al. (2017) analyse with the impact mitigation factor.

| Test (worst case shown) | QDD | SEA k = 1200 | SEA k = 2400 | SEA k = 4800 |
|---|---|---|---|---|
| Gearbox torque, nominal drop [Nm] | **31.2** | 26.7 | 25.8 | 25.1 |
| Gearbox torque, hard-floor drop [Nm] | **62.1** | 25.7 | 31.2 | 38.3 |
| Gearbox torque, 0.40 m drop [Nm] | 37.0 | 33.8 | 32.4 | 31.4 |
| Peak ground force, nominal / hard floor [N] | 233 / 491 | 164 / 173 | 160 / 216 | 165 / 273 |
| Impact mitigation factor (1 = ideal) | 0.88 | 0.95 | 0.95 | 0.95 |
| RMS current / rated, steady hops | 1.04 | 1.06 | 1.05 | 1.05 |
| Energy per hop [J] | 11.1 | 11.4 | 11.3 | 11.2 |
| Mass [kg] | 0.57 | 0.66 | 0.65 | 0.645 |
| Weighted score (default weights) | 0.58 | 0.77 | **0.83** | **0.83** |

**Reading the table**

- **QDD.** The QDD's weakness is gearbox shock, not torque or energy. Its gearbox output exceeds the motor's rated peak in the nominal drop, and reaches twice that on a hard floor.
- **Stiff SEA.** A stiff spring is enough to decouple the rotor during the first milliseconds of impact. The spring stores little energy, so it adds only 80 to 90 g.
- **Spring stiffness.** There is a clear optimum. Gearbox shock on a hard floor rises again at 4800 Nm/rad, as the actuator starts to behave like a QDD. Below 600 Nm/rad the spring overshoots, peak torque rises and mass grows. This matches Robinson et al. (1999), where stiffness is chosen as the softest that keeps enough large-force bandwidth.

**Consistent with the literature**

- Impact mitigation factor: the QDD reaches 0.88 against 0.95 for the SEA, close to the ~90 % Wensing et al. report for the MIT Cheetah relative to an SEA version.
- Energy: there is no meaningful saving from the spring in hopping, in line with Buerger et al. (2018), who found 0 to 10 % at best.
- Heat: the 60 s crouch costs the same with or without a spring (RMS current 0.73 × rated, about 7.5 W of copper loss). A series spring cannot reduce a static torque.

## 4. What the SEA costs

- **Mass:** +80 to 90 g for k = 1200 to 2400 Nm/rad.
- **Deflection sensing:** at 2400 Nm/rad and 29 Nm the spring deflects only 0.012 rad (0.7°). That needs a high-resolution absolute encoder across the spring. A 19-bit encoder resolves about 0.03 Nm. The AK70-9's own output encoder sits before the spring, so a second encoder is needed.
- **Control:** a torque loop on spring deflection. At these stiffnesses the spring mode (66 to 93 Hz) is above the loop target, so the loop is simple, but it still has to be implemented and tuned.
- **Mechanical design:** the spring, carrier and bearing were not designed in detail. The mass estimate uses an ASSUMED material and energy-utilisation factor.

## 5. Conditions that would change the answer

1. **Gearbox compliance.** The model treats the planetary gearbox as rigid. Real gearboxes have torsional stiffness, typically in the same range as the 1200 to 4800 Nm/rad springs. For the AK70-9 this is not published. If the gearbox is that compliant, the QDD already has a built-in "spring", its shock peak is overestimated here, and the QDD becomes the better choice: lighter and simpler. This is the most important open question.
2. **Gearbox shock rating.** If the gearbox's allowable transient torque is comfortably above about 60 Nm, the QDD's shock peaks do not matter and the QDD wins on mass and simplicity.
3. **Floor.** On soft floors the difference shrinks: QDD gearbox torque is 30.9 Nm against 28.4 Nm for SEA k = 2400. The hard-floor case drives the result.

## 6. Unresolved items

- **Heat.** In steady hopping, every design's RMS current is 4 to 9 % above rated. The vendor publishes no thermal resistance or time constant, so it is unknown whether continuous hopping is sustainable. This affects QDD and SEA equally.
- **Contact model.** Floor stiffness and damping are ASSUMED; the soft and hard floor cases bracket them.
- **Isaac Sim.** Cross-checking with Isaac Sim is in progress on the user's machine, in a separate thread.

## 7. Recommended hardware tests (in order)

1. **Gearbox torsional stiffness and backlash.** Lock the rotor, load the AK70-9 output and measure angle versus torque. This settles condition 5.1.
2. **Gearbox shock rating** from CubeMars, or a drop-weight test on the output.
3. **Drop test** with a load cell under the foot and current logging, on the real floor, to check the 233 N (QDD) prediction and refit the contact model.
4. **Thermal soak:** 30 s of continuous hopping current profile, plus the 60 s crouch at 4.6 A, logging winding temperature.
5. **SEA prototype** at 2400 Nm/rad, if tests 1 and 2 do not clear the QDD: torque-loop step response and the drop test again.

## Reproducing

In MATLAB (or Octave), in `matlab/`, run `qdd_sea_testbench`. It runs everything and prints the tables and the recommendation. For speed, run the groups in parallel sessions with `qdd_sea_testbench('run', group, designs)`, then call `qdd_sea_testbench('report')`. In Octave each design takes 15 to 20 minutes.
