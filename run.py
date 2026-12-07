"""Integrate and visualize the first-principles model."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation,PillowWriter
from config import Robot,Actuator,Test
from physics import dynamics,contact,geometry
from actuators import evaluate
from cases import initial,command

HEAD='time hip_z knee_q hip_v knee_w motor_output_q motor_output_w temperature normal_force penetration torque_request knee_torque phase_current phase_voltage voltage_feasible copper_loss foot_clearance'.split()

def simulate(r,p,test):
    def calculate(s):
        z,q,dz,dq,x,dx,temp=s
        M,bias=dynamics(q,dq,r)
        force,normal,depth=contact(z,q,dz,dq,r)
        requested=command(s,normal,r,test)
        torque,J,ddx,dtemp,i,v,ok,loss=evaluate(requested,q,dq,x,dx,temp,p)
        M[1,1]+=J
        acceleration=np.linalg.solve(M,force+np.array([0.,torque])-bias)
        derivative=[dz,dq,*acceleration,dx if p.kind=='SEA' else dq,ddx if p.kind=='SEA' else acceleration[1],dtemp]
        return derivative,[normal,depth,requested,torque,i,v,int(ok),loss,geometry(z,q,r)[2][1]-r.radius]
    t=np.linspace(0,test.duration,round(test.duration/test.dt)+1)
    sol=solve_ivp(lambda t,s:calculate(s)[0],(0,test.duration),initial(r,p,test),t_eval=t,method='LSODA',rtol=2e-6,atol=1e-8,max_step=.002 if test.name!='crouch' else .01)
    if not sol.success: raise RuntimeError(sol.message)
    return np.column_stack((sol.t,sol.y.T,np.array([calculate(s)[1] for s in sol.y.T])))

def metrics(d,r,p,test):
    t,z,q,dz,dq,x,dx,temp,N,depth,req,tau,i,v,ok,loss,clear=d.T
    edges=np.flatnonzero(np.diff(np.r_[False,clear>0,False]))
    airborne=[a+np.argmax(clear[a:b]) for a,b in zip(edges[::2],edges[1::2]) if a>0 and b<len(t) and clear[a:b].max()>.015]
    return dict(case=test.name,actuator=p.kind,peak_force_N=float(max(N)),peak_knee_torque_Nm=float(max(abs(tau))),peak_current_A=float(max(abs(i))),peak_voltage_V=float(max(abs(v))),voltage_infeasible_samples=int(sum(ok==0)),max_temperature_C=float(max(temp)),copper_energy_J=float(np.trapezoid(loss,t)),peak_penetration_m=float(max(depth)),min_hip_height_m=float(min(z)),hop_apex_clearances_m=[float(clear[j]) for j in airborne],last_10s_height_error_m=float(max(abs(z[t>=max(0,t[-1]-10)]-.18))) if test.name=='crouch' else None)

def plot(d,path):
    t=d[:,0]
    fig,ax=plt.subplots(5,1,figsize=(9,11),sharex=True)
    for a,cols,lab in zip(ax,[(1,16),(8,),(10,11),(12,),(7,)],['Height (m)','Normal force (N)','Torque (Nm)','Phase current (A)','Temperature (C)']):
        for c in cols:a.plot(t,d[:,c],label=HEAD[c])
        a.legend();a.set_ylabel(lab);a.grid(alpha=.25)
    ax[-1].set_xlabel('Time (s)');fig.tight_layout();fig.savefig(path,dpi=130);plt.close(fig)

def animate(d,r,path):
    indices=np.linspace(0,len(d)-1,min(150,len(d)),dtype=int)
    fig,ax=plt.subplots(figsize=(4,5));ax.set_aspect('equal');ax.set_xlim(-.5,.5);ax.set_ylim(min(-.05,min(d[:,16])-.03),max(.7,max(d[:,1])+.1));ax.axhline(0,color='black');ax.axvline(0,color='gray',linestyle=':')
    line,=ax.plot([],[],'o-',lw=5);foot=plt.Circle((0,0),r.radius);ax.add_patch(foot);label=ax.set_title('')
    def frame(k):
        row=d[indices[k]];pts=np.array(geometry(row[1],row[2],r));line.set_data(pts[:,0],pts[:,1]);foot.center=pts[-1];label.set_text(f't = {row[0]:.2f} s');return line,foot,label
    FuncAnimation(fig,frame,frames=len(indices),interval=40).save(path,writer=PillowWriter(fps=25));plt.close(fig)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--case',choices=['all','drop','hop','crouch'],default='all')
    parser.add_argument('--actuator',choices=['both','QDD','SEA'],default='both')
    parser.add_argument('--animate',action='store_true')
    parser.add_argument('--ratio',type=float)
    parser.add_argument('--spring',type=float)
    parser.add_argument('--output',default='results')
    args=parser.parse_args()
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True);r=Robot()
    for kind in (['QDD','SEA'] if args.actuator=='both' else [args.actuator]):
        p=Actuator(kind=kind,ratio=args.ratio or (8 if kind=='QDD' else 15),spring=args.spring or 180)
        for name in (['drop','hop','crouch'] if args.case=='all' else [args.case]):
            test=Test(name=name,duration={'drop':3.,'hop':5.,'crouch':60.}[name])
            d=simulate(r,p,test);stem=out/f'{name}_{kind}'
            np.savetxt(str(stem)+'.csv',d,delimiter=',',header=','.join(HEAD),comments='')
            plot(d,str(stem)+'.png')
            Path(str(stem)+'.json').write_text(json.dumps(metrics(d,r,p,test),indent=2))
            if args.animate:animate(d,r,str(stem)+'.gif')
if __name__=='__main__':main()
