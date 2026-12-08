"""Robot, contact and simulation parameters (SI units).

Every value is labelled with a provenance status:
  CLIENT   fixed client specification (brief section 4; the original Maiden task
           document was not available to this investigation, see working_log.md)
  ASSUMED  engineering assumption made in this repository, documented in ASSUMPTIONS.md
  DERIVED  calculated from other values

Client values must never be changed to make an actuator pass. Assumptions may be
swept in sensitivity studies.
"""
from dataclasses import dataclass, field, asdict, replace
import numpy as np

GRAVITY = 9.81  # m/s^2, ASSUMED standard value used for all analytical benchmarks


@dataclass
class Robot:
    # ---- CLIENT: masses (kg). body mass already contains both actuators.
    body_mass: float = 3.00
    thigh_mass: float = 0.35
    shank_mass: float = 0.12
    foot_mass: float = 0.03
    # ---- CLIENT: geometry (m)
    thigh_length: float = 0.22
    shank_length: float = 0.22
    thigh_com: float = 0.08      # distance hip -> thigh CoM
    shank_com: float = 0.09      # distance knee -> shank CoM
    foot_radius: float = 0.02
    # ---- CLIENT: centroidal inertias about the out-of-plane axis (kg m^2)
    thigh_inertia: float = 0.002
    shank_inertia: float = 0.0006
    # ---- ASSUMED: foot treated as a solid sphere, I = 0.4 m r^2 (not given by client)
    foot_inertia: float = 0.4 * 0.03 * 0.02 ** 2

    # ---- ASSUMED hip posture strategy (the hip is an ideal actuator; its motion is a
    # modelling choice, not a client value). alpha = h(q), see physics.hip_map.
    #   'foot_under_hip' : hip keeps the foot sphere rolling without slip under the hip
    #   'fixed'          : alpha = fixed_hip_angle (legacy model, 0.65 rad)
    hip_mode: str = 'foot_under_hip'
    fixed_hip_angle: float = 0.65

    # ---- ASSUMED ground contact (Hunt-Crossley, sphere on flat ground)
    ground_stiffness: float = 1.5e5   # k  [N/m^1.5]  ~ Hertz sphere r=0.02 m, E* ~ 0.8 MPa (rubber pad)
    ground_damping: float = 0.6       # d  [s/m]      Hunt-Crossley damping factor
    friction: float = 0.7             # mu [-]        rubber on concrete/floor, typical 0.6-0.9
    slip_speed: float = 0.03          # v_s [m/s]     tanh regularisation of Coulomb friction
    contact_at_sphere_bottom: bool = True  # friction applied at the true contact point

    gravity: float = GRAVITY

    # ---------------- derived helpers
    @property
    def total_mass(self):
        return self.body_mass + self.thigh_mass + self.shank_mass + self.foot_mass



# ---- ASSUMED feasibility limits used to accept or reject Stage 1 motions (section 10)
@dataclass
class Limits:
    knee_min: float = -2.6        # rad, deepest knee flexion (shank 30 deg from thigh)
    knee_max: float = -0.25       # rad, avoid the straight-leg singularity
    min_hip_height: float = 0.12  # m, body/hip housing clearance above ground
    min_knee_height: float = 0.04 # m, knee joint housing radius + margin
    max_penetration: float = 0.010  # m, 10 mm maximum pad compression accepted
    max_friction_ratio: float = 0.7  # |Fx|/Fn must stay inside the friction cone


CLIENT_FIELDS = ['body_mass', 'thigh_mass', 'shank_mass', 'foot_mass', 'thigh_length',
                 'shank_length', 'thigh_com', 'shank_com', 'foot_radius',
                 'thigh_inertia', 'shank_inertia']

# CLIENT electrical/mechanical actuator limits (brief section 4)
BUS_VOLTAGE = 48.0           # V DC
PROJECT_PHASE_CURRENT = 40.0  # A, phase current limit (peak q-axis convention, see THEORY.md)
ACTUATOR_MASS_LIMIT = 0.80    # kg, complete knee actuator
AMBIENT_RANGE = (25.0, 40.0)  # degC

# CLIENT test definitions
DROP_CLEARANCE = 0.30   # m initial foot clearance
HOP_APEX = 0.10         # m required apex (metric defined in STAGED_METHOD.md)
CROUCH_HEIGHT = 0.18    # m hip height
CROUCH_DURATION = 60.0  # s


def robot_dict(robot):
    return asdict(robot)


def make_robot(**changes):
    return replace(Robot(), **changes)
