import numpy as np
from config import Robot,Actuator
from physics import geometry,dynamics,contact,angle_for_height
from actuators import motor
r=Robot();q=angle_for_height(.32,r)
assert abs(geometry(.32,q,r)[2][1]-r.radius)<1e-12
for q in np.linspace(-3,0,50):
    M,bias=dynamics(q,0,r)
    assert np.all(np.linalg.eigvalsh(M)>0)
    assert abs(bias[0]-3.5*9.81)<1e-10
    assert contact(1,q,0,0,r)[1]==0
p=Actuator()
for w in [-100,0,100]:
    torque,i,v,ok=motor(100,w,p)
    assert ok and abs(i)<=40 and abs(v)<=48/np.sqrt(3)+1e-10
    assert abs(1.5*v*i-torque/p.ratio*w-1.5*p.resistance*i*i)<1e-8
print('Basic analytical checks passed.')
