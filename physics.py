"""Planar rail dynamics with fixed hip angle. See THEORY.md."""
import numpy as np

def geometry(z,q,r):
    a,b=r.hip_angle,r.hip_angle+q
    hip=np.array([0.,z])
    knee=hip+r.l1*np.array([np.sin(a),-np.cos(a)])
    foot=knee+r.l2*np.array([np.sin(b),-np.cos(b)])
    return hip,knee,foot

def dynamics(q,dq,r):
    b=r.hip_angle+q
    m=r.body+r.thigh+r.shank+r.foot
    A=r.shank*r.c2+r.foot*r.l2
    B=r.I2+r.shank*r.c2**2+r.foot*r.l2**2+.4*r.foot*r.radius**2
    M=np.array([[m,A*np.sin(b)],[A*np.sin(b),B]])
    bias=np.array([A*np.cos(b)*dq**2+m*r.gravity,A*r.gravity*np.sin(b)])
    return M,bias

def contact(z,q,dz,dq,r):
    b=r.hip_angle+q
    J=np.array([[0.,r.l2*np.cos(b)],[1.,r.l2*np.sin(b)]])
    foot=geometry(z,q,r)[2]
    velocity=J@np.array([dz,dq])
    depth=max(0.,r.radius-foot[1])
    normal=r.ground_k*depth**1.5*max(0.,1-r.ground_d*velocity[1])
    horizontal=-r.friction*normal*np.tanh(velocity[0]/r.slip_speed)
    return J.T@np.array([horizontal,normal]),normal,depth

def angle_for_height(z,r):
    return -np.arccos(np.clip((z-r.radius-r.l1*np.cos(r.hip_angle))/r.l2,-1,1))-r.hip_angle
