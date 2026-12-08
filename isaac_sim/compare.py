"""Compare an Isaac Sim export (isaac_sim/out/isaac_<case>_<actuator>.csv) with the
independent Python reference and print quantitative differences.

    python isaac_sim/compare.py --case drop --actuator ideal
"""
import argparse, sys, json
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import inverse_dynamics as s1
from config import Robot

ap = argparse.ArgumentParser()
ap.add_argument('--case', default='drop'); ap.add_argument('--actuator', default='ideal')
ap.add_argument('--candidate', default='AK70-9_V3_KV60'); ap.add_argument('--stiffness', type=float, default=300.0)
a = ap.parse_args()
iso = pd.read_csv(ROOT / 'isaac_sim' / 'out' / f'isaac_{a.case}_{a.actuator}.csv')
r = Robot()
if a.actuator == 'ideal':
    ref, _ = s1.run_case(a.case, r)
else:
    from comparison import design, simulate
    p, sp = design(a.actuator, a.candidate, a.stiffness if a.actuator == 'SEA' else None)
    ref, _, _ = simulate(a.case, a.actuator, p, stiffness=a.stiffness)
t = iso.time.to_numpy()
rep = {}
for col in ['hip_z', 'knee_q', 'knee_torque']:
    yr = np.interp(t, ref.time, ref[col])
    rep[col] = dict(max_abs_diff=float(np.abs(iso[col] - yr).max()), rms_diff=float(np.sqrt(np.mean((iso[col] - yr) ** 2))),
                    peak_isaac=float(np.abs(iso[col]).max()), peak_python=float(np.abs(ref[col]).max()))
print(json.dumps(rep, indent=1))
(ROOT / 'isaac_sim' / 'out' / f'compare_{a.case}_{a.actuator}.json').write_text(json.dumps(rep, indent=1))
