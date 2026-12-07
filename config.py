"""SI units. Motor/contact parameters are provisional."""
from dataclasses import dataclass
@dataclass
class Robot:
    body: float=3.0
    thigh: float=.35
    shank: float=.12
    foot: float=.03
    l1: float=.22
    l2: float=.22
    c1: float=.08
    c2: float=.09
    I1: float=.002
    I2: float=.0006
    radius: float=.02
    hip_angle: float=.65
    gravity: float=9.81
    ground_k: float=150000.
    ground_d: float=.6
    friction: float=.7
    slip_speed: float=.03
@dataclass
class Actuator:
    kind: str='QDD'
    ratio: float=8.
    kt: float=.10
    ke: float=.10
    resistance: float=.10
    rotor_inertia: float=.00008
    output_inertia: float=.0005
    damping: float=.015
    voltage: float=48.
    current_limit: float=40.
    spring: float=180.
    spring_damping: float=.15
    torque_gain: float=5.
    motor_velocity_gain: float=.35
    thermal_R: float=1.8
    thermal_C: float=45.
    ambient: float=40.
    max_temp: float=100.
    mass: float=.65
@dataclass
class Test:
    name: str='drop'
    duration: float=3.
    dt: float=.0005
    kp: float=85.
    kd: float=5.
    hop_height: float=.10
