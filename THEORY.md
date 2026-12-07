# Physics and references
SI units; z=hip height, q=relative knee angle, alpha=fixed thigh angle, beta=alpha+q. Hip=(0,z); knee=hip+(L1 sin(alpha),-L1 cos(alpha)); foot=knee+(L2 sin(beta),-L2 cos(beta)). Clearance=foot_z-radius. J=[[0,L2 cos(beta)],[1,L2 sin(beta)]].
Let m=total mass, A=m_shank*c2+m_foot*L2, B=I_shank+m_shank*c2²+m_foot*L2²+I_foot. Kinetic energy=0.5*m*zdot²+A*sin(beta)*zdot*qdot+0.5*B*qdot². Potential energy=m*g*z-A*g*cos(beta)+constant. Euler-Lagrange gives M=[[m,A sin(beta)],[A sin(beta),B]], bias=[m*g+A*cos(beta)*qdot²,A*g*sin(beta)]. Solve M*acceleration=[0,knee_torque]+J.T*contact_force-bias. Body already includes both actuators.
Contact: penetration delta=max(0,r-foot_z); normal=k*delta^1.5*max(0,1-d*foot_vertical_velocity); tangential=-mu*normal*tanh(horizontal_velocity/slip_speed). No contact moment.
QDD: motor speed=N*qdot, drive torque=N*Kt*i, added inertia=N²*Jmotor+Joutput. SEA: independent geared motor angle x; spring torque=k*(x-q)+bs*(xdot-qdot); motor-side acceleration=(drive torque-spring torque-b*xdot)/(N²*Jmotor+Joutput).
Electrical: ideal fast FOC, peak q-axis convention, v=R*i+Ke_phase*omega, Ke_phase=effective ke/1.5, effective ke=Kt. Limit |i|<=40 A and |v|<=48/sqrt(3) V. Infeasible voltage/current intersection is flagged. Copper losses=1.5*R*i²; C*dT/dt=loss-(T-Tamb)/Rth.
## References
- Lynch & Park, Modern Robotics (2017), chapter 8: https://modernrobotics.northwestern.edu/chapters/chapter8/
- Wensing et al., Proprioceptive Actuator Design in the MIT Cheetah (2017): https://doi.org/10.1109/TRO.2016.2640183
- Pratt & Williamson, Series Elastic Actuators (1995): https://doi.org/10.1109/IROS.1995.525827
- Hunt & Crossley, Coefficient of Restitution Interpreted as Damping in Vibroimpact (1975): https://doi.org/10.1115/1.3423596
## Limitations
Hypothetical motor, mass and thermal properties; no joint or spring stops, link-ground collision, calibrated contact, thermal shutdown, inverter dynamics or solver convergence study. Controller is provisional; hopping target is not consistently achieved and crouch has steady error. Foot clearance is the chosen apex metric. Different default ratios confound architecture comparisons.
