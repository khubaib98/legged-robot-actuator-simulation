"""Stage 1: prescribe knee motion, integrate passive rail, recover required torque.
No actuator parameters enter this module. Contact is the same as Stage 2.
"""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from physics import dynamics,contact,geometry,angle_for_height

def reference(r,case,stroke=.06,period=.55):
    m=r.body+r.thigh+r.shank+r.foot
    depth=(m*r.gravity/r.ground_k)**(2/3)
    if case=='crouch':
        q0=angle_for_height(.18+depth,r)
        return 60.,.18,lambda t:(q0,0.,0.)
    q0=angle_for_height(.32,r)
    qlow=angle_for_height(.32-stroke,r)
    if case=='drop':
        impact=np.sqrt(2*.30/r.gravity)
        duration=.30
        def motion(t):
            s=np.clip((t-impact)/duration,0,1)
            h=10*s**3-15*s**4+6*s**5
            dh=(30*s**2-60*s**3+30*s**4)/duration
            ddh=(60*s-180*s**2+120*s**3)/duration**2
            return q0+(qlow-q0)*h,(qlow-q0)*dh,(qlow-q0)*ddh
        return 3.,.62,motion
    if case=='hop':
        # Smooth periodic knee motion; actual flight height is an output, not imposed.
        w=2*np.pi/period
        def motion(t):
            return qlow+(q0-qlow)*(1-np.cos(w*t))/2,(q0-qlow)*w*np.sin(w*t)/2,(q0-qlow)*w*w*np.cos(w*t)/2
        return 5.,.32-stroke-depth,motion
    raise ValueError(case)

def solve_inverse(r,case,stroke=.06,period=.55,dt=.002):
    duration,z0,motion=reference(r,case,stroke,period)
    def calculate(t,state):
        z,dz=state
        q,dq,ddq=motion(t)
        M,bias=dynamics(q,dq,r)
        force,normal,depth=contact(z,q,dz,dq,r)
        # Row 1 is passive: solve for rail acceleration, not a fictitious rail drive.
        ddz=(force[0]-bias[0]-M[0,1]*ddq)/M[0,0]
        # Row 2 is inverse dynamics: compute torque to realize the prescribed knee motion.
        tau=M[1,0]*ddz+M[1,1]*ddq+bias[1]-force[1]
        beta=r.hip_angle+q
        fx=-r.friction*normal*np.tanh(r.l2*np.cos(beta)*dq/r.slip_speed)
        # Newton force balance for shank + foot, contact applied at foot centre.
        A=r.shank*r.c2+r.foot*r.l2
        distal=r.shank+r.foot
        rx=A*(np.cos(beta)*ddq-np.sin(beta)*dq*dq)-fx
        rz=distal*(ddz+r.gravity)+A*(np.sin(beta)*ddq+np.cos(beta)*dq*dq)-normal
        residual=M[0,0]*ddz+M[0,1]*ddq+bias[0]-force[0]
        clearance=geometry(z,q,r)[2][1]-r.radius
        return [dz,ddz],[t,z,q,dz,dq,ddz,ddq,normal,fx,depth,tau,tau*dq,clearance,rx,rz,residual]
    t=np.linspace(0,duration,round(duration/dt)+1)
    sol=solve_ivp(lambda t,s:calculate(t,s)[0],(0,duration),[z0,0.],t_eval=t,method='LSODA',rtol=2e-7,atol=1e-9,max_step=.002 if case!='crouch' else .05)
    if not sol.success: raise RuntimeError(sol.message)
    return pd.DataFrame([calculate(t,s)[1] for t,s in zip(sol.t,sol.y.T)],columns=['time','hip_z','knee_q','hip_v','knee_w','hip_acc','knee_acc','normal_force','friction_force','penetration','knee_torque','power','foot_clearance','knee_reaction_x','knee_reaction_z','rail_residual'])

def summarize(d,case):
    t=d.time.to_numpy(); torque=d.knee_torque.to_numpy(); power=d.power.to_numpy()
    clear=d.foot_clearance.to_numpy()
    edges=np.flatnonzero(np.diff(np.r_[False,clear>1e-5,False]))
    apex=[float(max(clear[a:b])) for a,b in zip(edges[::2],edges[1::2]) if a>0 and b<len(t) and max(clear[a:b])>.015]
    return dict(peak_torque_Nm=float(max(abs(torque))),rms_torque_Nm=float(np.sqrt(np.trapezoid(torque**2,t)/(t[-1]-t[0]))),peak_speed_rad_s=float(max(abs(d.knee_w))),peak_power_W=float(max(abs(power))),positive_work_J=float(np.trapezoid(np.maximum(power,0),t)),absorbed_work_J=float(np.trapezoid(np.maximum(-power,0),t)),peak_ground_force_N=float(max(d.normal_force)),peak_knee_reaction_N=float(max(np.hypot(d.knee_reaction_x,d.knee_reaction_z))),max_rail_residual_N=float(max(abs(d.rail_residual))),completed_flight_apex_m=apex,hop_target_met=bool(len(apex)>=3 and min(apex[-3:])>=.10) if case=='hop' else None,crouch_max_error_m=float(max(abs(d.hip_z-.18))) if case=='crouch' else None)
