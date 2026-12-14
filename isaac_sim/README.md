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

To run (Isaac Sim 6.2 pip install, Python 3.12, Windows or Linux). The script uses the 6.x Core Experimental API
(SimulationManager, isaacsim.core.experimental.prims.Articulation); physics runs on the CPU by default (`--device cuda` to change).
Run from the repository root with the Isaac Sim environment active; it needs `scipy` and `pandas`
installed without upgrading Isaac Sim's numpy. Add `--gui` to open the viewer (default is headless).
All three cases are ported: drop, hop (same event-based phase machine and take-off speed regulation as inverse_dynamics.simulate_hop; per-hop apex and CoM rise are printed and written to isaac_hop_<actuator>_flights.csv) and crouch.
```
python isaac_sim/leg_isaac.py --case drop --actuator ideal
python isaac_sim/leg_isaac.py --case drop --actuator QDD --candidate AK70-9_V3_KV60
python isaac_sim/leg_isaac.py --case drop --actuator SEA --stiffness 300
python isaac_sim/compare.py --case drop --actuator QDD
```
Expected differences: PhysX uses a linear compliant contact (stiffness/damping) instead of the δ^1.5 Hunt-Crossley law and
a velocity-level solver, so peak contact force and penetration will differ by tens of percent; body motion, knee torque and
energy should agree closely in flight and in quasi-static stance. The script's API calls were checked against the Isaac Sim v6.2.0 source and standalone examples. Sign convention: a positive rotation about +Y moves a downward link towards −x,
the opposite of the Python model, so the script converts joint states and efforts with SIGN = −1.
