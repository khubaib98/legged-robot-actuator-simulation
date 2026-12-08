"""Render GIF animations from stored simulation results (results/animations/)."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from config import Robot
import visualization as vz

out = ROOT / 'results' / 'animations'
out.mkdir(parents=True, exist_ok=True)
r = Robot()
qdd = sys.argv[1] if len(sys.argv) > 1 else 'A_QDD'
sea = sys.argv[2] if len(sys.argv) > 2 else 'A_SEA_k300'
speed = {'drop': 0.25, 'hop': 0.5, 'crouch': 6.0}
for case in ['drop', 'hop', 'crouch']:
    s1 = pd.read_csv(ROOT / 'results' / 'stage1' / f'{case}.csv')
    (out / f'stage1_{case}.gif').write_bytes(vz.animate([s1], r, title=f'Stage 1 ideal knee: {case}', labels=['ideal torque source'],
                                                       playback=speed[case], max_frames=120))
    dq = pd.read_csv(ROOT / 'results' / 'stage2' / f'{qdd}_{case}.csv')
    ds = pd.read_csv(ROOT / 'results' / 'stage2' / f'{sea}_{case}.csv')
    (out / f'qdd_vs_sea_{case}.gif').write_bytes(vz.animate([dq, ds], r, title=f'{case}: {qdd} vs {sea}', labels=[qdd, sea],
                                                          playback=speed[case], max_frames=120))
    print(case, 'done')
