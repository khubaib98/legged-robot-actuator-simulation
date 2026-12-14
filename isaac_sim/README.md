### Isaac Sim implementation (status: written, **not executed**)

No GPU or Isaac Sim installation was available in the environment used for this investigation, so **no Isaac Sim
results exist yet** and no Isaac Sim validation is claimed. Streamlit Community Cloud cannot run Isaac Sim either.

Files:
* `isaac_sim/leg_isaac.py`: builds the leg with the USD physics schema (prismatic passive rail, revolute hip with a stiff
  position drive acting as the ideal hip and following the same posture law, effort-controlled knee, rigid foot sphere with compliant
  PhysX contact linearised from the Hunt-Crossley pad), applies the same Stage 1 motion laws and the same Python QDD/SEA actuator
  models each physics step, and exports a CSV. QDD reflected inertia is set as knee **joint armature** and not added again in the
  torque law (no double counting); SEA motor-side states are integrated in the script.
* `isaac_sim/compare.py`: quantitative comparison (max and RMS differences of hip height, knee angle and torque) with the Python reference.

To run (Isaac Sim 5.1 pip install, Python 3.11, Windows or Linux; see the Windows guide for setup).
Run from the repository root with the Isaac Sim environment active; it needs `scipy` and `pandas`
installed without upgrading Isaac Sim's numpy. Add `--gui` to open the viewer (default is headless).
The hop case currently only holds a stance (the hop phase machine is not ported yet); drop and crouch are complete.
```
python isaac_sim/leg_isaac.py --case drop --actuator ideal
python isaac_sim/leg_isaac.py --case drop --actuator QDD --candidate AK70-9_V3_KV60
python isaac_sim/leg_isaac.py --case drop --actuator SEA --stiffness 300
python isaac_sim/compare.py --case drop --actuator QDD
```
Expected differences: PhysX uses a linear compliant contact (stiffness/damping) instead of the δ^1.5 Hunt-Crossley law and
a velocity-level solver, so peak contact force and penetration will differ by tens of percent; body motion, knee torque and
energy should agree closely in flight and in quasi-static stance. The script's API calls (World, Articulation, set_joint_efforts,
UsdPhysics/PhysxSchema attributes) follow the Isaac Sim 5.0 documentation; the 'core' API family is marked deprecated in the 6.x
documentation, so check the installed version first. Sign convention: a positive rotation about +Y moves a downward link towards −x,
the opposite of the Python model, so the script converts joint states and efforts with SIGN = −1.
