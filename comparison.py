"""Stage 2: track the same Stage 1 reference with candidate QDD and SEA.
Each architecture is integrated independently with shared contact and robot.
"""
import numpy as np
from scipy.integrate import solve_ivp
from physics import dynamics,contact,geometry
from actuators import evaluate
from run import HEAD

def track(r,p,ref,kp=85.,kd=5.,thermal_known=False):
    times=ref.time.to_numpy()
    def calculate(t,s):
        z,q,dz,dq,x,dx,temp=s
        M,bias=dynamics(q,dq,r)
        force,normal,depth=contact(z,q,dz,dq,r)
        qref=np.interp(t,times,ref.knee_q)
        wref=np.interp(t,times,ref.knee_w)
        feed=np.interp(t,times,ref.knee_torque)
        request=feed+kp*(qref-q)+kd*(wref-dq)
        torque,J,ddx,dtemp,i,v,ok,loss=evaluate(request,q,dq,x,dx,temp,p)
        M[1,1]+=J
        ddz,ddq=np.linalg.solve(M,force+np.array([0.,torque])-bias)
        return [dz,dq,ddz,ddq,dx if p.kind=='SEA' else dq,ddx if p.kind=='SEA' else ddq,dtemp if thermal_known else 0.],[normal,depth,request,torque,i,v,int(ok),loss,geometry(z,q,r)[2][1]-r.radius]
    a=ref.iloc[0]
    x=a.knee_q+(a.knee_torque/p.spring if p.kind=='SEA' else 0.)
    y0=[a.hip_z,a.knee_q,a.hip_v,a.knee_w,x,a.knee_w,p.ambient]
    sol=solve_ivp(lambda t,s:calculate(t,s)[0],(times[0],times[-1]),y0,t_eval=times,method='LSODA',rtol=2e-6,atol=1e-8,max_step=.002 if times[-1]<10 else .01)
    if not sol.success: raise RuntimeError(sol.message)
    data=np.column_stack((sol.t,sol.y.T,np.array([calculate(t,s)[1] for t,s in zip(sol.t,sol.y.T)])))
    if not thermal_known: data[:,7]=np.nan
    return data
