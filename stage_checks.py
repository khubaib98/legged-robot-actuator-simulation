from config import Robot
from inverse_dynamics import solve_inverse,summarize
r=Robot()
d=solve_inverse(r,'crouch',dt=.05)
s=summarize(d,'crouch')
assert s['crouch_max_error_m']<1e-5
assert abs(s['peak_torque_Nm']-7.36)<.1
assert s['max_rail_residual_N']<1e-8
for case in ['drop','hop']:
    d=solve_inverse(r,case)
    assert summarize(d,case)['max_rail_residual_N']<1e-8
print('Stage 1 checks passed')
