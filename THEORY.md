# Theory

All quantities are SI. Equations marked **[derived here]** were derived for this robot in this repository and
checked symbolically (`derivations/symbolic_model.py`) and numerically (`verification/checks.py`). Equations marked
**[literature]** are standard results with the reference given.

## 1. Coordinates and conventions

* $z$: hip height above the ground [m]. The body slides on a passive vertical rail.
* $\alpha$: absolute thigh angle measured from the downward vertical [rad].
* $q$: relative knee angle (shank relative to thigh) [rad]; knee flexion is $q<0$ in all postures used.
* $\beta=\alpha+q$: absolute shank angle from the downward vertical.
* A positive angle rotates a downward-pointing link towards $+x$ (counter-clockwise with $x$ right, $z$ up).
* The ideal hip actuator enforces a posture law $\alpha=h(q)$ (section 3). The knee actuator sits at the hip and
  drives $q$ through an ideal 1:1 linkage, so the actuator output angle equals $q$.

## 2. Kinematics [derived here]

$$\begin{aligned}
p_\text{hip}&=(0,\;z)\\
p_\text{thigh}&=(c_1\sin\alpha,\;z-c_1\cos\alpha)\\
p_\text{knee}&=(L_1\sin\alpha,\;z-L_1\cos\alpha)\\
p_\text{shank}&=(L_1\sin\alpha+c_2\sin\beta,\;z-L_1\cos\alpha-c_2\cos\beta)\\
p_\text{foot}&=(L_1\sin\alpha+L_2\sin\beta,\;z-L_1\cos\alpha-L_2\cos\beta)\\
p_\text{contact}&=p_\text{foot}-(0,\;r_f)
\end{aligned}$$

Foot clearance (lowest point of the robot) $h_f=z_f-r_f$; penetration $\delta=\max(0,-h_f)$.
System CoM $p_\text{com}=\sum_i m_ip_i/m$ with $m=m_b+m_t+m_s+m_f=3.5$ kg.

The contact-point Jacobian (rigid sphere fixed to the shank): the material point touching the ground moves with
$v_P=v_\text{foot}+\omega\times(-r_f e_z)$, $\omega=\dot\beta$, so

$$J_{z}=[1,\;L_1\sin\alpha+L_2\sin\beta,\;L_2\sin\beta],\qquad
J_{x}=[0,\;L_1\cos\alpha+L_2\cos\beta+r_f,\;L_2\cos\beta+r_f]$$

for $u=[z,\alpha,q]$. The normal force acts through the sphere centre; friction acts at the contact point and
therefore has the moment arm $L_2\cos\beta+r_f$ about the knee (the legacy model used $L_2\cos\beta$).

## 3. Hip posture law [derived here]

* **fixed**: $\alpha=\alpha_0$ (legacy, $\alpha_0=0.65$ rad). With $\alpha$ fixed, every stance knee motion moves the
  foot horizontally ($\dot x_f=L_2\cos\beta\,\dot q$) so the foot must slide; friction then loads the knee and
  dissipates energy, and the 0.18 m crouch puts the knee joint 4.9 mm above the ground.
* **foot_under_hip** (default): the ideal hip keeps the sphere rolling without slip directly below the hip,
  $F(\alpha,q)=L_1\sin\alpha+L_2\sin\beta+r_f\beta=0$. Implicit differentiation gives
  $h'=-F_q/F_\alpha$ and $h''=-(F_{\alpha\alpha}h'^2+2F_{\alpha q}h'+F_{qq})/F_\alpha$ with
  $F_\alpha=L_1\cos\alpha+L_2\cos\beta+r_f$, $F_q=L_2\cos\beta+r_f$, $F_{\alpha\alpha}=-L_1\sin\alpha-L_2\sin\beta$,
  $F_{\alpha q}=F_{qq}=-L_2\sin\beta$.

## 4. Lagrangian dynamics [derived here]

Lumped constants: $D=m_tc_1+(m_s+m_f)L_1$, $A=m_sc_2+m_fL_2$, $C=I_t+m_tc_1^2+(m_s+m_f)L_1^2$,
$B=I_s+m_sc_2^2+m_fL_2^2+I_f$, $E=L_1A$.

$$T=\tfrac12m\dot z^2+D\sin\alpha\,\dot z\dot\alpha+A\sin\beta\,\dot z\dot\beta+\tfrac12C\dot\alpha^2+\tfrac12B\dot\beta^2+E\cos q\,\dot\alpha\dot\beta$$
$$V=mgz-gD\cos\alpha-gA\cos\beta$$

Euler-Lagrange equations $\frac{d}{dt}\frac{\partial L}{\partial\dot u}-\frac{\partial L}{\partial u}=Q$ give
$M(u)\ddot u+c(u,\dot u)+g(u)=[0,\tau_h,\tau_k]^T+J_z^TF_n+J_x^TF_x$ with

$$M=\begin{bmatrix}m&D\sin\alpha+A\sin\beta&A\sin\beta\\ \cdot&C+B+2E\cos q&B+E\cos q\\ \cdot&\cdot&B\end{bmatrix},\quad
c=\begin{bmatrix}D\cos\alpha\,\dot\alpha^2+A\cos\beta\,\dot\beta^2\\-E\sin q\,\dot q(2\dot\alpha+\dot q)\\E\sin q\,\dot\alpha^2\end{bmatrix},\quad
g=\begin{bmatrix}mg\\g(D\sin\alpha+A\sin\beta)\\gA\sin\beta\end{bmatrix}$$

**Fixed-hip reduction.** With $\dot\alpha=\ddot\alpha=0$ the $\alpha$ row only yields the hip reaction torque and the
$(z,q)$ rows reduce exactly to the brief's expressions
$M=\begin{bmatrix}m&A\sin\beta\\A\sin\beta&B\end{bmatrix}$, $c=[A\cos\beta\,\dot q^2,0]^T$, $g=[mg,Ag\sin\beta]^T$.
The thigh rotational inertia $I_t$ (inside $C$) disappears because the thigh never rotates: it only translates with
the body, so its mass enters $m$ but its rotational kinetic energy $\tfrac12I_t\dot\alpha^2$ is identically zero.

**Constrained (posture-law) reduction.** With $\alpha=h(q)$: $\dot u=T\dot u_r$, $\ddot u=T\ddot u_r+[0,h''\dot q^2,0]^T$,
$T=\begin{bmatrix}1&0\\0&h'\\0&1\end{bmatrix}$, $u_r=[z,q]$. The rail row ($z$) and knee row ($q$) are kept separately
(the hip torque appears only in the $\alpha$ row, which is solved afterwards for $\tau_h$):

$$\text{rail: }(MT)_z\ddot u_r=F_n-c_z-g_z-M_{z\alpha}h''\dot q^2,\qquad
\text{knee: }(MT)_q\ddot u_r=\tau_k+Q_q-c_q-g_q-M_{q\alpha}h''\dot q^2 .$$

The rail row has **no actuator**: the body is accelerated only by gravity, the leg's inertial reaction and the ground.

**Passive rail and partially prescribed inverse dynamics.** If $\ddot q$ is prescribed, the rail row gives $\ddot z$,
then the knee row gives the required $\tau_k$; the body position is obtained by integration, never prescribed.

## 5. Ground contact [literature + derived here]

Hunt and Crossley (1975), doi:10.1115/1.3423596: $F_n=k\delta^{n}(1+d\,\dot\delta)$, $n=3/2$ (Hertz sphere-plane),
clamped at zero so the contact cannot pull (unilateral). For a sphere of radius $r$ on a rigid flat ground,
Hertz gives $k=\tfrac43E^*\sqrt r$; $k=1.5\times10^5$ N/m$^{3/2}$ with $r=0.02$ m corresponds to
$E^*\approx0.8$ MPa, i.e. a soft rubber pad. Hunt and Crossley's low-velocity relation is $e\approx1-\tfrac23d\,v_\text{in}$;
for $d=0.6$ s/m and $v_\text{in}=2.43$ m/s it predicts $e\approx0.03$ but the relation is outside its validity
there, so the effective restitution is computed numerically (`results/sweeps/contact_restitution.csv`).
Alternative damping laws (Lankarani-Nikravesh 1990; Flores et al. 2011) relate $d$ to $e$ differently; the
sensitivity study covers $d=0.2\ldots1.2$ s/m and $k=3\times10^4\ldots5\times10^6$ N/m$^{3/2}$.

Static penetration under the full weight: $\delta_0=(mg/k)^{2/3}=3.742$ mm.

Friction: regularised Coulomb $F_x=-\mu F_n\tanh(v_{x,P}/v_s)$, $v_s=0.03$ m/s, using the contact-point slip
velocity $v_{x,P}=\dot x_f+r_f\dot\beta$.

## 6. Stage 1 motion laws (ideal knee torque source) [derived here]

The motion is designed in task space (hip height) and synchronised with contact events located by the integrator:

* **Flight:** the knee follows a posture reference $q_\text{ref}(t)$ (constant, or a quintic reset after liftoff)
  with $\ddot q_\text{cmd}=\ddot q_\text{ref}+\omega^2(q_\text{ref}-q)+2\omega(\dot q_\text{ref}-\dot q)$, $\omega=60$ rad/s,
  and $\tau_k$ from the partially prescribed inverse dynamics. In fixed-posture free fall this gives $\tau_k=0$ exactly.
* **Stance:** desired body acceleration $\ddot z_d$ from an energy law; knee acceleration from the rigid-foot leg kinematics
  $z=z_f+\ell(q)$, $\ddot q_d=(\ddot z_d-\ell''\dot q^2)/\ell'$; knee torque from the rigid-foot constrained inverse dynamics
  (rail row gives the model ground force, knee row gives $\tau_k$). The *plant* keeps the compliant contact, so the impact
  transient is resisted only by link inertia, as with a real ideal actuator.
  * Compression (landing): $\ddot z_d=\dot z^2/(2(z-z_\text{stop}))$ (constant deceleration that stops at $z_\text{stop}$),
    blended from $-g$ over a 10 ms force ramp after touchdown.
  * Thrust (hop): $\ddot z_d=(v_\text{to}^2-\dot z|\dot z|)/(2(z_\text{to}-z))$, reaching the takeoff speed $v_\text{to}$ at $z_\text{to}$.
  * Recovery/hold: critically damped $\ddot z_d=\omega_n^2(z_\text{hold}-z)-2\omega_n\dot z$.
* **Hop energy regulation (event-based):** after each apex
  $v_\text{to}\leftarrow v_\text{to}-k_a\,e\,g/v_\text{to}$, where $e=\min(h_\text{foot}-0.11,\;\Delta z_\text{com}-0.105)$.

Planned stroke is not the dynamic stopping distance: the impact transient adds several millimetres (studies page).

Metrics: $\tau_\text{peak}=\max|\tau|$, $\tau_\text{rms}=\sqrt{\tfrac1T\int\tau^2dt}$, $P=\tau\dot q$,
$W^+=\int\max(0,P)dt$, $W^-=\int\max(0,-P)dt$.

The legacy approach (time-scheduled quintic $H(s)=10s^3-15s^4+6s^5$, $\dot H=(30s^2-60s^3+30s^4)/T$,
$\ddot H=(60s-180s^2+120s^3)/T^2$, started at the nominal impact time) holds the knee rigid at impact; it is kept only
for comparison (Stage 1 page, studies page).

## 7. Motor electrical model [literature + derived here]

Field-oriented control, $i_d=0$, steady-state $dq$ model, winding inductance neglected (electrical time constants
0.4-1.7 ms vs 20-100 ms motions). Current $i$ is the **peak q-axis (phase-amplitude)** current.

* Equivalent-star phase resistance $R=R_\text{LL}/2$ (true for star and for delta windings seen from the terminals).
* Copper loss $P_{cu}=\tfrac32Ri^2$; electromagnetic torque $\tau_m=K_ti$; phase back-EMF amplitude $e=K_e\omega_m$ with
  $K_e=K_t/1.5$ so that $\tfrac32e\,i=\tau_m\omega_m$ (power consistency, verified in tests).
* Voltage limit for linear SVPWM: $|v_q|=|Ri+K_e\omega_m|\le V_{dc}/\sqrt3=27.7$ V. The 48 V bus is **not** the phase voltage.
* Current limit: $\min(40\text{ A project},\;i_\text{peak,published})$; drivers are integrated and not separately limiting.
* $K_t$ calibration: manufacturers publish $K_t$ with an undefined current convention ("ADC"). The model calibrates
  $K_t=(\tau_\text{peak}+\tau_\text{bd})/(\eta N i_\text{peak})$ so that the published peak output torque is reproduced at the
  published peak current. The resulting no-load speed $V_{dc}/(\sqrt3K_eN)$ is compared with the published value per
  candidate (Library page); the model is conservative on speed for most candidates.

## 8. QDD model [literature: Wensing et al. 2017]

Rigid transmission: $\theta_m=Nq$, $\omega_m=N\dot q$, reflected inertia $J_r=N^2J_m+J_o$ added to the knee row.
Output torque $\tau_\text{out}=NK_ti-(\tau_\text{bd}+(1-\eta)|NK_ti|)\tanh(\dot q/\omega_s)$: the friction term always opposes
motion, so motoring loses $(1-\eta)$ of the electromagnetic torque plus the published backdrive torque, braking gains it,
and the transmission can never create energy. Controller: $i=(\tau_d+J_r\ddot q_d)/(\eta NK_t)$ (inertia feed-forward,
friction uncompensated), saturated by the current and voltage limits.

## 9. SEA model [literature: Pratt & Williamson 1995; derived here]

Independent gearbox-output coordinate $x=\theta_m/N$; spring deflection $\Delta=x-q$;
$\tau_s=k\Delta+b_s(\dot x-\dot q)$ acts on the knee; motor side $J_a\ddot x=\tau_\text{gear}-\tau_s$ with $J_a=N^2J_m+J_o$;
elastic energy $E_s=\tfrac12k\Delta^2$. Beyond the design deflection $\Delta_\text{max}=\tau_\text{design}/k$ a hard stop of
stiffness $20k$ acts (and is reported as a violation).

Torque loop (pole placement on the locked-output spring mode):
$\tau_\text{cmd}=\tau_d+K(\tau_d-\tau_s)-B(\dot x-\dot q)+J_a\ddot q_d$, which gives
$J_a\ddot\Delta+B\dot\Delta+(1+K)k\Delta=(1+K)\tau_d$; $K=J_a\omega_c^2/k-1$ (≥0), $B=2\zeta J_a\omega_c$,
$\omega_c=2\pi\cdot30$ Hz, $\zeta=0.7$. The open-loop spring mode is $\sqrt{k/J_a}$.

Spring mass from strain energy (planar torsion spring, Lagoda et al. 2010 concept): energy stored at the design torque
$U=\tau^2/(2k)$ must fit in volume $V=U/(\eta_u\sigma^2/2E)$, so $m_s=\rho E\tau^2/(\eta_u\sigma^2k)$.

## 10. Thermal model

$C_\text{th}\dot T=P_{cu}-(T-T_\text{amb})/R_\text{th}$ with $R(T)=R_{25}(1+0.00393(T-25))$ is implemented but **disabled**:
no candidate publishes $R_\text{th}$ or $C_\text{th}$. Results therefore report copper loss, copper energy and the RMS current
relative to the published rated current; thermal feasibility is unresolved (decision memo).

## References (verified identifiers)

1. K. M. Lynch and F. C. Park, *Modern Robotics: Mechanics, Planning, and Control*, Cambridge Univ. Press, 2017, ch. 8-9. https://modernrobotics.northwestern.edu/chapters/chapter8/
2. P. M. Wensing, A. Wang, S. Seok, D. Otten, J. Lang, S. Kim, "Proprioceptive Actuator Design in the MIT Cheetah: Impact Mitigation and High-Bandwidth Physical Interaction for Dynamic Legged Robots," *IEEE Trans. Robotics* 33(3):509-522, 2017. https://doi.org/10.1109/TRO.2016.2640183 (gear ratio 5.8:1; IMF of the Cheetah ≈ 90 % of a hypothetical SEA Cheetah; a 70 Nm/rad series spring lowers the first natural frequency to ≈ 13.5 Hz).
3. G. A. Pratt and M. M. Williamson, "Series Elastic Actuators," *IROS* 1995. https://doi.org/10.1109/IROS.1995.525827
4. K. H. Hunt and F. R. E. Crossley, "Coefficient of Restitution Interpreted as Damping in Vibroimpact," *J. Applied Mechanics* 42(2):440-445, 1975. https://doi.org/10.1115/1.3423596
5. M. H. Raibert, *Legged Robots That Balance*, MIT Press, 1986.
6. C. Lagoda, A. C. Schouten, A. H. A. Stienen, E. E. G. Hekman, H. van der Kooij, "Design of an electric series elastic actuated joint for robotic gait rehabilitation training," *IEEE BioRob* 2010. https://research.utwente.nl/en/publications/design-of-an-electric-series-elastic-actuated-joint-for-robotic-g/
7. H. M. Lankarani and P. E. Nikravesh, "A contact force model with hysteresis damping for impact analysis of multibody systems," *J. Mechanical Design* 112(3):369-376, 1990.
8. P. Flores, M. Machado, M. T. Silva, J. M. Martins, "On the continuous contact force models for soft materials in multibody dynamics," *Multibody System Dynamics* 25:357-375, 2011.
9. Manufacturer data: CubeMars AK series product pages; Unitree GO-M8010-6 page; HEBI X-Series datasheet (2019). URLs in `commercial_data/actuators.json`.

References 7 and 8 are cited from memory of the contact-mechanics literature and were not re-fetched in this session;
their DOIs are not given for that reason.
