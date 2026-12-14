"""Isaac Sim model of the rail-constrained single leg (NOT EXECUTED in this repository's
environment: no GPU / Isaac Sim installation was available. See isaac_sim/README.md).

Target: Isaac Sim 6.2 (pip install in a Python 3.12 venv, or python.bat of the zip install),
using the Core Experimental API that replaces the deprecated isaacsim.core.api/World family:
  * isaacsim.SimulationApp                               (standalone launcher)
  * isaacsim.core.experimental.utils.stage / .app        (new stage, play/stop timeline)
  * isaacsim.core.experimental.objects.GroundPlane       (ground)
  * isaacsim.core.simulation_manager.SimulationManager   (physics dt, device, stepping)
  * isaacsim.core.experimental.prims.Articulation        (DOF states / efforts / targets;
                                                          getters return Warp arrays -> .numpy())
  * pxr.UsdGeom / UsdPhysics / UsdShade / PhysxSchema    (model construction, USD physics schema)
Calls were checked against the v6.2.0 source and standalone examples of github.com/isaac-sim/IsaacSim.

Model
  world --(prismatic Z, passive)--> body (3.0 kg)
  body  --(revolute, hip, stiff position drive = ideal hip actuator)--> thigh
  thigh --(revolute, knee, effort controlled)--> shank (+ rigid foot sphere, r = 0.02 m)
Masses, CoMs and inertias follow config.Robot exactly. The knee actuator mass is part of
the 3.0 kg body (no double counting). QDD reflected inertia is applied as knee joint
ARMATURE and is therefore NOT added again in the torque law; for SEA the motor-side
state is integrated in this script (semi-implicit Euler at the physics rate).

Run:
  python isaac_sim/leg_isaac.py --case drop --actuator QDD --out isaac_sim/out
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

parser = argparse.ArgumentParser()
parser.add_argument('--case', choices=['drop', 'hop', 'crouch'], default='drop')
parser.add_argument('--actuator', choices=['ideal', 'QDD', 'SEA'], default='ideal')
parser.add_argument('--candidate', default='AK70-9_V3_KV60')
parser.add_argument('--stiffness', type=float, default=300.0)
parser.add_argument('--dt', type=float, default=1.0 / 2000.0)
parser.add_argument('--duration', type=float, default=None)
parser.add_argument('--out', default=str(ROOT / 'isaac_sim' / 'out'))
parser.add_argument('--device', choices=['cpu', 'cuda'], default='cpu',
                    help='physics device; CPU is the right choice for one small articulation')
parser.add_argument('--gui', action='store_true', help='open the Isaac Sim window (default: headless)')
parser.add_argument('--slow', type=float, default=1.0,
                    help='GUI only: playback slow-down factor (1 = real time, 4 = four times slower)')
args = parser.parse_args()

import os  # noqa: E402
os.environ.setdefault('OMNI_KIT_ACCEPT_EULA', 'YES')  # pip install: accept the EULA non-interactively

from isaacsim import SimulationApp  # noqa: E402  (must be created before other omni imports)
app = SimulationApp({'headless': not args.gui})

# Kit puts its bundled packages on the import path in a way that wins over sys.path order
# (cv2's own config.py in omni.pip.compute was imported as 'config'). So the repo modules are
# loaded explicitly from their files, in dependency order, and registered in sys.modules
# before anything imports them; later 'from config import ...' then finds these entries.
import importlib.util  # noqa: E402

for _name in ('config', 'physics', 'inverse_dynamics', 'actuators', 'comparison'):
    sys.modules.pop(_name, None)
    _spec = importlib.util.spec_from_file_location(_name, ROOT / f'{_name}.py')
    _mod = importlib.util.module_from_spec(_spec)
    sys.modules[_name] = _mod
    _spec.loader.exec_module(_mod)
    assert Path(_mod.__file__).resolve().parent == ROOT, _mod.__file__
print('[leg_isaac] repo modules loaded from', ROOT)

import numpy as np                                  # noqa: E402
import pandas as pd                                 # noqa: E402
from pxr import Gf, UsdGeom, UsdPhysics, UsdShade, PhysxSchema, Sdf  # noqa: E402
import isaacsim.core.experimental.utils.app as app_utils      # noqa: E402
import isaacsim.core.experimental.utils.stage as stage_utils  # noqa: E402
from isaacsim.core.experimental.objects import GroundPlane    # noqa: E402
from isaacsim.core.experimental.prims import Articulation     # noqa: E402
from isaacsim.core.simulation_manager import SimulationManager  # noqa: E402
from isaacsim.core.rendering_manager import RenderingManager, ViewportManager  # noqa: E402
from isaacsim.core.experimental.objects import DistantLight     # noqa: E402
import time                                                     # noqa: E402

from config import Robot, DROP_CLEARANCE            # noqa: E402
from physics import hip_map, knee_for_hip_height, static_crouch, com_state   # noqa: E402
import inverse_dynamics as s1                       # noqa: E402

r = Robot()
stage_utils.create_new_stage()
stage = stage_utils.get_current_stage(backend='usd')
UsdGeom.SetStageMetersPerUnit(stage, 1.0)
UsdGeom.SetStageUpAxis(stage, UsdGeom.Tokens.z)
GroundPlane('/World/GroundPlane', positions=[0, 0, 0])
if args.gui:
    DistantLight('/World/Sun').set_intensities(2000)
SimulationManager.setup_simulation(dt=args.dt, device=args.device)

L1, L2, rf = r.thigh_length, r.shank_length, r.foot_radius


# All links are AUTHORED with the leg straight (hip = knee = 0) and the hip at Z_AUTHOR, so
# every joint's two local frames coincide in the authored pose (PhysX otherwise snaps the
# links together at the first step). The real initial state is set later through the
# articulation API (set_dof_positions).
Z_AUTHOR = 1.0


def rigid(path, mass, com, inertia_diag, z=0.0):
    xf = UsdGeom.Xform.Define(stage, path)
    xf.AddTranslateOp().Set(Gf.Vec3d(0.0, 0.0, z))
    prim = xf.GetPrim()
    UsdPhysics.RigidBodyAPI.Apply(prim)
    m = UsdPhysics.MassAPI.Apply(prim)
    m.CreateMassAttr(mass)
    m.CreateCenterOfMassAttr(Gf.Vec3f(*com))
    m.CreateDiagonalInertiaAttr(Gf.Vec3f(*inertia_diag))
    return prim


# Planar model in the x-z plane; joints rotate about the world Y axis. A positive
# rotation about +Y moves a downward (-Z) link towards -X, the OPPOSITE of physics.py
# (positive angle rotates a downward link towards +x). Joint angles, velocities and
# efforts are therefore converted with SIGN = -1 everywhere below.
SIGN = -1.0
UsdGeom.Xform.Define(stage, '/World/leg')  # articulation root
small = 1e-6  # out-of-plane inertias are irrelevant in a planar motion; keep them small but positive
body = rigid('/World/leg/body', r.body_mass, (0, 0, 0), (small, small, small), z=Z_AUTHOR)
thigh = rigid('/World/leg/thigh', r.thigh_mass, (0, 0, -r.thigh_com), (small, r.thigh_inertia, small), z=Z_AUTHOR)
m_d = r.shank_mass + r.foot_mass
c_d = (r.shank_mass * r.shank_com + r.foot_mass * L2) / m_d          # composite CoM from knee
I_d = (r.shank_inertia + r.foot_inertia + r.shank_mass * (r.shank_com - c_d) ** 2
       + r.foot_mass * (L2 - c_d) ** 2)                                # about composite CoM
shank = rigid('/World/leg/shank', m_d, (0, 0, -c_d), (small, I_d, small), z=Z_AUTHOR - L1)
foot = UsdGeom.Sphere.Define(stage, '/World/leg/shank/foot')
foot.CreateRadiusAttr(rf)
foot.AddTranslateOp().Set(Gf.Vec3f(0, 0, -L2))
UsdPhysics.CollisionAPI.Apply(foot.GetPrim())


def visual(path, kind, size, z_offset, color):
    """Visual-only shape (no CollisionAPI) attached to a link so the GUI shows it."""
    if kind == 'box':
        g = UsdGeom.Cube.Define(stage, path); g.CreateSizeAttr(1.0)
        g.AddTranslateOp().Set(Gf.Vec3d(0, 0, z_offset)); g.AddScaleOp().Set(Gf.Vec3f(*size))
    else:  # capsule along the link's Z axis
        g = UsdGeom.Capsule.Define(stage, path); g.CreateAxisAttr('Z')
        g.CreateRadiusAttr(size[0]); g.CreateHeightAttr(size[1])
        g.AddTranslateOp().Set(Gf.Vec3d(0, 0, z_offset))
    g.CreateDisplayColorAttr([Gf.Vec3f(*color)])


if args.gui:
    visual('/World/leg/body/vis', 'box', (0.12, 0.08, 0.06), 0.0, (0.2, 0.4, 0.8))
    visual('/World/leg/thigh/vis', 'capsule', (0.015, L1 - 0.03), -L1 / 2, (0.85, 0.5, 0.1))
    visual('/World/leg/shank/vis', 'capsule', (0.012, L2 - 0.024), -L2 / 2, (0.3, 0.7, 0.3))
    foot.CreateDisplayColorAttr([Gf.Vec3f(0.8, 0.1, 0.1)])
    post = UsdGeom.Cylinder.Define(stage, '/World/rail_post')   # static picture of the rail, no physics
    post.CreateRadiusAttr(0.006); post.CreateHeightAttr(1.0); post.CreateAxisAttr('Z')
    post.AddTranslateOp().Set(Gf.Vec3d(0, -0.06, 0.5)); post.CreateDisplayColorAttr([Gf.Vec3f(0.5, 0.5, 0.5)])

# compliant contact roughly equivalent to the Hunt-Crossley pad (linearised at the static load)
# A physics material only acts when it is a UsdShade.Material bound to the collider with
# the 'physics' purpose (applying MaterialAPI to the collider itself does nothing).
foot_mat = UsdShade.Material.Define(stage, '/World/Materials/foot')
mat = UsdPhysics.MaterialAPI.Apply(foot_mat.GetPrim())
mat.CreateStaticFrictionAttr(r.friction); mat.CreateDynamicFrictionAttr(r.friction); mat.CreateRestitutionAttr(0.0)
pmat = PhysxSchema.PhysxMaterialAPI.Apply(foot_mat.GetPrim())
delta0 = (r.total_mass * r.gravity / r.ground_stiffness) ** (2 / 3)
k_lin = 1.5 * r.ground_stiffness * np.sqrt(delta0)
pmat.CreateCompliantContactStiffnessAttr(float(k_lin))
pmat.CreateCompliantContactDampingAttr(float(r.ground_damping * k_lin * delta0))
UsdShade.MaterialBindingAPI.Apply(foot.GetPrim()).Bind(
    foot_mat, UsdShade.Tokens.weakerThanDescendants, 'physics')

# joints
# PhysX articulations cannot have a prismatic joint to the world as their root joint (only a
# fixed one, which makes the articulation fixed-base). So a massive anchor link is fixed to the
# world and the rail is a prismatic joint anchor -> body; the rail is then an articulation DOF.
anchor = rigid('/World/leg/anchor', 1.0, (0, 0, 0), (1e-3, 1e-3, 1e-3), z=0.0)
fix = UsdPhysics.FixedJoint.Define(stage, '/World/leg/anchor_fix')
fix.CreateBody1Rel().SetTargets([anchor.GetPath()])  # body0 empty = world
rail = UsdPhysics.PrismaticJoint.Define(stage, '/World/leg/rail')
rail.CreateAxisAttr('Z'); rail.CreateBody0Rel().SetTargets([anchor.GetPath()]); rail.CreateBody1Rel().SetTargets([body.GetPath()])
# anchor frame at the origin, body frame at the hip: rail position = hip height (authored Z_AUTHOR)
rail.CreateLocalPos0Attr(Gf.Vec3f(0, 0, 0)); rail.CreateLocalPos1Attr(Gf.Vec3f(0, 0, 0))
# hip joint location = body origin; the body Xform is placed at the initial hip height below
hip = UsdPhysics.RevoluteJoint.Define(stage, '/World/leg/hip')
hip.CreateAxisAttr('Y'); hip.CreateBody0Rel().SetTargets([body.GetPath()]); hip.CreateBody1Rel().SetTargets([thigh.GetPath()])
hip.CreateLocalPos0Attr(Gf.Vec3f(0, 0, 0)); hip.CreateLocalPos1Attr(Gf.Vec3f(0, 0, 0))
knee = UsdPhysics.RevoluteJoint.Define(stage, '/World/leg/knee')
knee.CreateAxisAttr('Y'); knee.CreateBody0Rel().SetTargets([thigh.GetPath()]); knee.CreateBody1Rel().SetTargets([shank.GetPath()])
knee.CreateLocalPos0Attr(Gf.Vec3f(0, 0, -L1)); knee.CreateLocalPos1Attr(Gf.Vec3f(0, 0, 0))
hip_drive = UsdPhysics.DriveAPI.Apply(hip.GetPrim(), 'angular')
hip_drive.CreateStiffnessAttr(1e6); hip_drive.CreateDampingAttr(1e3)   # ideal (stiff) hip
UsdPhysics.DriveAPI.Apply(knee.GetPrim(), 'angular').CreateStiffnessAttr(0.0)
UsdPhysics.ArticulationRootAPI.Apply(stage.GetPrimAtPath('/World/leg'))

# QDD: reflected rotor + gearbox inertia as joint armature (counted ONCE)
plant_p = None
if args.actuator in ('QDD', 'SEA'):
    from comparison import design
    plant_p, _ = design(args.actuator, args.candidate, args.stiffness if args.actuator == 'SEA' else None)
    if args.actuator == 'QDD':
        PhysxSchema.PhysxJointAPI.Apply(knee.GetPrim()).CreateArmatureAttr(float(plant_p['reflected_inertia']))

leg = Articulation('/World/leg')
app_utils.play()
app.update()  # let physics initialise (the Articulation getters/setters need a playing timeline)

# Articulation DOF states and targets are in radians / metres (USD drive attributes are in degrees).
names = list(leg.dof_names)
print('[leg_isaac] articulation DOF names:', names)


def dof_index(name):
    """Index of a DOF by joint name; accepts full prim paths or names with a prefix/suffix."""
    for i, n in enumerate(names):
        if n == name or str(n).rstrip('/').split('/')[-1] == name:
            return i
    hits = [i for i, n in enumerate(names) if str(n).lower().endswith(name)]
    if len(hits) == 1:
        return hits[0]
    raise RuntimeError(f"joint '{name}' not found among articulation DOFs {names}")


i_rail, i_hip, i_knee = (dof_index(n) for n in ('rail', 'hip', 'knee'))

mp = s1.MotionParams()
q_td = knee_for_hip_height(mp.touchdown_height, r)
if args.case == 'drop':
    z0, q0 = mp.touchdown_height + DROP_CLEARANCE, q_td
    duration = args.duration or 1.5
elif args.case == 'crouch':
    eq = static_crouch(mp.crouch_height, r); z0, q0 = mp.crouch_height, eq['q']; duration = args.duration or 60.0
else:
    eq = static_crouch(mp.touchdown_height - mp.hop_stroke, r); z0, q0 = mp.touchdown_height - mp.hop_stroke, eq['q']; duration = args.duration or 6.0
pos = np.zeros((1, len(names))); pos[0, i_rail] = z0; pos[0, i_hip] = SIGN * hip_map(q0, r)[0]; pos[0, i_knee] = SIGN * q0
leg.set_dof_positions(pos)
leg.set_dof_velocities(np.zeros_like(pos))

render_every = 1
if args.gui:
    # side view of the x-z plane the leg moves in; render ~60 frames per simulated second
    ViewportManager.set_camera_view('/OmniverseKit_Persp', eye=[0.0, 1.4, 0.35], target=[0.0, 0.0, 0.25])
    render_every = max(1, round((1.0 / 60.0) / args.dt))
    fabric = SimulationManager.is_fabric_enabled()
    for _ in range(30):
        RenderingManager.render()
    print(f'[leg_isaac] GUI ready: playing {args.case}/{args.actuator} at {args.slow:g}x slow-down '
          '(viewport: side view; right-drag/scroll to move the camera)')
    time.sleep(2.0)
    wall0 = time.perf_counter()

# The same event-based motion laws as the Python reference, evaluated on Isaac states.
from actuators import qdd_plant, sea_plant  # noqa: E402
plant = None
if args.actuator == 'QDD':
    plant = qdd_plant(plant_p)
elif args.actuator == 'SEA':
    plant = sea_plant(plant_p, args.stiffness)
sea_x = q0; sea_dx = 0.0

if args.case == 'drop':
    phase, P = 'flight', dict(t0=0.0, q_hold=q0)
elif args.case == 'hop':
    # same event-based hop as inverse_dynamics.simulate_hop: thrust -> lift (swing) -> apex ->
    # fall -> compress -> thrust ..., with step-to-step regulation of the take-off speed
    H = dict(z_td=mp.touchdown_height, q_td=q_td, z_bottom=z0, flights=0, com_lo=None,
             v_to=float(np.sqrt(2 * r.gravity * mp.hop_apex_target) * 1.05))
    phase, P = 'thrust', dict(t0=0.0, z_to=H['z_td'], v_to=H['v_to'], ramp=mp.force_ramp)
else:
    phase, P = 'hold', dict(t0=0.0, z_hold=z0, freq=mp.hold_frequency, ramp=0.0)
hop_log = []
rows = []
steps = int(duration / args.dt)
prev_vcom = None
for k in range(steps):
    t = k * args.dt
    qpos = leg.get_dof_positions().numpy()[0]; qvel = leg.get_dof_velocities().numpy()[0]
    z, q, dz, dq = qpos[i_rail], SIGN * qpos[i_knee], qvel[i_rail], SIGN * qvel[i_knee]
    s = np.array([z, q, dz, dq])
    # simple phase machine for the drop (hop logic: see inverse_dynamics.simulate_hop)
    clearance = z - L1 * np.cos(hip_map(q, r)[0]) - L2 * np.cos(hip_map(q, r)[0] + q) - rf
    if args.case == 'drop' and phase == 'flight' and clearance <= 0:
        phase, P = 'compress', dict(t0=t, z_stop=mp.touchdown_height - mp.drop_stroke, ramp=mp.force_ramp)
    elif args.case == 'drop' and phase == 'compress' and dz > -0.02:
        phase, P = 'recover', dict(t0=t, z_hold=mp.stand_height, freq=mp.recover_frequency, ramp=0.0)
    elif args.case == 'hop':
        if phase == 'thrust' and z >= H['z_td']:
            phase, P = 'lift', dict(t0=t, swing=(mp.swing_time, q, dq, H['q_td'])); H['com_lo'] = None
        elif phase == 'lift':
            if H['com_lo'] is None and clearance > 0:
                H['com_lo'] = com_state(z, q, dz, dq, r)[0]          # CoM at actual lift-off
            if dz <= 0:                                              # apex
                com_rise = com_state(z, q, dz, dq, r)[0] - (H['com_lo'] if H['com_lo'] is not None else np.inf)
                H['flights'] += 1
                hop_log.append(dict(flight=H['flights'], time=t, v_to=H['v_to'],
                                    apex_clearance=clearance, com_rise=com_rise))
                print(f"[leg_isaac] hop {H['flights']}: foot apex {clearance:.3f} m, CoM rise {com_rise:.3f} m")
                err = min(clearance - mp.hop_apex_target, com_rise - mp.hop_com_target)
                H['v_to'] = float(np.clip(H['v_to'] - mp.apex_gain * err * r.gravity / max(H['v_to'], 0.3), 0.3, 4.0))
                phase, P = 'fall', dict(t0=t, swing=(0.05, q, dq, H['q_td']))
        elif phase == 'fall' and clearance <= 0:
            phase, P = 'compress', dict(t0=t, z_stop=H['z_bottom'], ramp=mp.force_ramp)
        elif phase == 'compress' and dz > -0.02:
            if H['flights'] >= mp.hop_count:
                phase, P = 'recover', dict(t0=t, z_hold=mp.stand_height, freq=mp.recover_frequency, ramp=0.0)
            else:
                phase, P = 'thrust', dict(t0=t, z_to=H['z_td'], v_to=H['v_to'], ramp=0.0)
    tau_d, qdd = s1.control(t, s, phase, P, r)
    if plant is None:
        tau = tau_d
    elif args.actuator == 'QDD':
        info = plant['info'](t, np.r_[s, 25.0], tau_d, qdd, r)
        tau = info['tau_knee']           # inertia is in the joint armature
    else:
        info = plant['info'](t, np.r_[s, sea_x, sea_dx, 25.0], tau_d, qdd, r)
        tau = info['tau_knee']
        sea_dx += (info['tau_gear'] - tau) / plant_p['reflected_inertia'] * args.dt
        sea_x += sea_dx * args.dt
    eff = np.zeros((1, len(names))); eff[0, i_knee] = SIGN * tau
    leg.set_dof_efforts(eff)
    # ideal hip: position target follows the posture law alpha = h(q). Set through the
    # articulation API (radians); writing the USD drive attribute each step is not
    # guaranteed to reach the running PhysX scene.
    leg.set_dof_position_targets(np.array([[SIGN * hip_map(q, r)[0]]]), dof_indices=[i_hip])
    if args.gui and k % render_every == 0:
        # push this step's poses to the renderer, draw, and wait to keep (slowed) real time
        SimulationManager.step(update_fabric=fabric)
        RenderingManager.render()
        lag = wall0 + (t + args.dt) * args.slow - time.perf_counter()
        if lag > 0:
            time.sleep(lag)
    else:
        SimulationManager.step()  # one physics step at args.dt, no rendering
    rows.append(dict(time=t, phase=phase, hip_z=z, hip_v=dz, knee_q=q, knee_w=dq, knee_torque=tau, foot_clearance=clearance))

df = pd.DataFrame(rows)
# ground force from whole-system momentum balance (independent of PhysX contact reporting)
m = r.total_mass
df['normal_force_momentum'] = m * np.gradient(df.hip_v, df.time) + m * r.gravity  # body-dominated estimate
out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
df.to_csv(out / f'isaac_{args.case}_{args.actuator}.csv', index=False)
print('wrote', out / f'isaac_{args.case}_{args.actuator}.csv')
if hop_log:
    pd.DataFrame(hop_log).to_csv(out / f'isaac_hop_{args.actuator}_flights.csv', index=False)
    ok = sum(h['apex_clearance'] >= 0.10 and h['com_rise'] >= 0.10 for h in hop_log)
    print(f'[leg_isaac] {len(hop_log)} hops, {ok} meet foot apex and CoM rise >= 0.10 m')
if args.gui:
    app_utils.pause()  # freeze the final pose; physics no longer advances
    print('[leg_isaac] run finished; close the Isaac Sim window to exit')
    while app.is_running():
        app.update()
app_utils.stop()
app.close()
