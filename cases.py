"""Shared provisional test controllers."""
import numpy as np
from physics import angle_for_height,dynamics

def initial(r,p,test):
    z=.18 if test.name=='crouch' else .32
    q=angle_for_height(z,r)
    if test.name=='drop': z+=.30
    M,bias=dynamics(q,0,r)
    torque=bias[1]-M[0,0]*r.gravity*r.l2*np.sin(r.hip_angle+q) if test.name=='crouch' else 0.
    x=q+torque/p.spring if p.kind=='SEA' else q
    return np.array([z,q,0.,0.,x,0.,p.ambient])

def command(state,normal,r,test):
    z,q,dz,dq,*_=state
    M,bias=dynamics(q,dq,r)
    if test.name=='crouch':
        target=angle_for_height(.18,r)
        feed=bias[1]-M[0,0]*r.gravity*r.l2*np.sin(r.hip_angle+q)
    elif test.name=='drop':
        target=angle_for_height(.26 if normal>0 or z<.32 else .32,r)
        feed=0.
    elif test.name=='hop':
        target=angle_for_height(.24 if dz<-.15 else .39,r) if normal>0 else angle_for_height(.32,r)
        feed=0.
    else: raise ValueError(test.name)
    return test.kp*(target-q)-test.kd*dq+feed
