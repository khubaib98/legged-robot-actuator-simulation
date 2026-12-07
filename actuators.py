"""Interchangeable motor/transmission dynamics."""
import numpy as np

def motor(request,speed,p):
    # Peak q-axis current; effective Kt = 1.5 times phase back-EMF constant.
    emf=p.ke*speed/1.5
    vmax=p.voltage/np.sqrt(3)
    low=max(-p.current_limit,(-vmax-emf)/p.resistance)
    high=min(p.current_limit,(vmax-emf)/p.resistance)
    feasible=low<=high
    current=np.clip(request/(p.ratio*p.kt),low,high) if feasible else np.clip(-emf/p.resistance,-p.current_limit,p.current_limit)
    voltage=emf+p.resistance*current
    return p.ratio*p.kt*current,current,voltage,feasible

def evaluate(request,q,dq,x,dx,temp,p):
    J=p.rotor_inertia*p.ratio**2+p.output_inertia
    if p.kind=='QDD':
        drive,current,voltage,ok=motor(request+p.damping*dq,p.ratio*dq,p)
        torque=drive-p.damping*dq
        ddx=0.; added_inertia=J
    elif p.kind=='SEA':
        torque=p.spring*(x-q)+p.spring_damping*(dx-dq)
        command=request+p.torque_gain*(request-torque)-p.motor_velocity_gain*(dx-dq)
        drive,current,voltage,ok=motor(command,p.ratio*dx,p)
        ddx=(drive-torque-p.damping*dx)/J
        added_inertia=0.
    else: raise ValueError('Choose QDD or SEA')
    loss=1.5*p.resistance*current**2
    dtemp=(loss-(temp-p.ambient)/p.thermal_R)/p.thermal_C
    return torque,added_inertia,ddx,dtemp,current,voltage,ok,loss
