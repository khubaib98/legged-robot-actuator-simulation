"""Two-stage Streamlit engineering testbench."""
from pathlib import Path
import tempfile,json
import numpy as np
import pandas as pd
import streamlit as st
from config import Robot,Actuator,Test
from inverse_dynamics import solve_inverse,summarize
from comparison import track
from run import HEAD,metrics,animate

st.set_page_config(page_title='Maiden actuator simulation',layout='wide')
st.title('Maiden — two-stage actuator analysis')
st.caption('Stage 1: inverse dynamics. Stage 2: parallel actuator tracking. Candidate trajectories and provisional inputs, not final validation.')
one,two,docs=st.tabs(['1 — Mechanical envelope','2 — QDD vs SEA','Theory and commercial data'])
with one:
    case=st.selectbox('Test',['drop','hop','crouch'])
    stroke=st.slider('Nominal stance compression stroke (m)',.02,.12,.06,.01)
    period=st.slider('Hop command period (s)',.25,1.,.55,.05)
    ground=st.number_input('Contact stiffness (N/m^1.5)',10000.,500000.,150000.)
    friction=st.number_input('Friction coefficient',0.,1.5,.7)
    if st.button('Compute mechanical envelope',type='primary'):
        r=Robot(ground_k=ground,friction=friction)
        with st.spinner('Solving passive rail and inverse knee dynamics'):
            d=solve_inverse(r,case,stroke,period)
        st.session_state['stage1']=(r,case,d)
        st.session_state.pop('stage2',None)
    if 'stage1' in st.session_state:
        r,c,d=st.session_state['stage1']
        st.subheader('Reference: '+c)
        s=summarize(d,c)
        st.json(s)
        if c=='hop' and not s['hop_target_met']:st.warning('This trajectory does not demonstrate three consecutive completed flights at 0.10 m. Tune stroke/period before treating it as a valid sizing duty cycle.')
        for cols in [['hip_z','foot_clearance'],['knee_q','knee_w'],['knee_torque'],['power'],['normal_force','friction_force'],['knee_reaction_x','knee_reaction_z']]:
            st.line_chart(d.set_index('time')[cols])
        st.scatter_chart(d,x='knee_w',y='knee_torque')
        st.download_button('Export Stage 1 CSV',d.to_csv(index=False),'mechanical_envelope.csv')
with two:
    st.info('Enter converted motor-side parameters. Defaults are illustrative, not confirmed commercial FOC values. Both architectures use the saved Stage 1 reference.')
    cols=st.columns(2)
    candidates=[]
    for col,kind in zip(cols,['QDD','SEA']):
        with col:
            st.subheader(kind)
            def num(label,lo,hi,default,step=None,fmt=None):
                kwargs={'key':kind+label}
                if step is not None:kwargs['step']=step
                if fmt:kwargs['format']=fmt
                return st.number_input(label,lo,hi,default,**kwargs)
            ratio=num('Gear ratio',1.,60.,8. if kind=='QDD' else 15.)
            kt=num('Effective torque constant (Nm/A peak)',.01,.5,.1,.01)
            resistance=num('Equivalent phase resistance (ohm)',.005,2.,.1,.005)
            inertia=num('Motor rotor inertia (kg m²)',.000001,.001,.00008,.000001,'%.6f')
            outj=num('Output-equivalent gearbox inertia (kg m²)',0.,.02,.0005,.0001,'%.5f')
            damping=num('Output-equivalent viscous damping',0.,1.,.015,.005)
            mass=num('Complete actuator mass estimate (kg)',.01,2.,.65,.01)
            peak=num('Published peak output torque (Nm), 0 = unknown',0.,150.,0.)
            rated=num('Published rated output torque (Nm), 0 = unknown',0.,100.,0.)
            speed=num('Published no-load output speed (rpm), 0 = unknown',0.,3000.,0.)
            spring=num('Spring stiffness (Nm/rad)',20.,800.,180.) if kind=='SEA' else 180.
            travel=num('Spring deflection limit (rad), 0 = unknown',0.,2.,0.) if kind=='SEA' else 0.
            bs=num('Spring damping (Nms/rad)',0.,2.,.15) if kind=='SEA' else 0.
            known=st.checkbox('Thermal parameters available',key=kind+'thermal')
            tr=num('Thermal resistance (K/W)',.1,20.,1.8) if known else 1.8
            tc=num('Thermal capacitance (J/K)',1.,1000.,45.) if known else 45.
            p=Actuator(kind=kind,ratio=ratio,kt=kt,ke=kt,resistance=resistance,rotor_inertia=inertia,output_inertia=outj,damping=damping,mass=mass,spring=spring,spring_damping=bs,thermal_R=tr,thermal_C=tc)
            candidates.append((p,known,peak,rated,speed,travel))
    if st.button('Run parallel comparison',type='primary'):
        if 'stage1' not in st.session_state:st.error('Compute Stage 1 first.')
        else:
            r,c,ref=st.session_state['stage1']
            results={}
            with st.spinner('Integrating QDD and SEA separately'):
                for p,known,peak,rated,speed,travel in candidates:
                    try:
                        data=track(r,p,ref,thermal_known=known)
                        df=pd.DataFrame(data,columns=HEAD)
                        s=metrics(data,r,p,Test(name=c,duration=float(ref.time.iloc[-1])))
                        if not known:s['max_temperature_C']=None
                        s['rms_knee_tracking_error_rad']=float(np.sqrt(np.mean((df.knee_q-ref.knee_q)**2)))
                        s['mass_budget_pass_estimate']=bool(p.mass<=.8)
                        s['peak_rating_exceeded']=bool(max(abs(df.knee_torque))>peak) if peak else None
                        s['rms_torque_above_rated_screen']=bool(np.sqrt(np.mean(df.knee_torque**2))>rated) if rated else None
                        motor_output_speed=df.motor_output_w
                        s['no_load_speed_exceeded']=bool(max(abs(motor_output_speed))>speed*2*np.pi/60) if speed else None
                        s['peak_spring_deflection_rad']=float(max(abs(df.motor_output_q-df.knee_q))) if p.kind=='SEA' else None
                        s['spring_travel_exceeded']=bool(s['peak_spring_deflection_rad']>travel) if travel else None
                        results[p.kind]=(df,s)
                    except Exception as e:st.error(f'{p.kind}: {e}')
            st.session_state['stage2']=results
    if 'stage2' in st.session_state and 'stage1' in st.session_state:
        r,c,ref=st.session_state['stage1']
        results=st.session_state['stage2']
        st.dataframe(pd.DataFrame({k:s for k,(df,s) in results.items()}).astype(str))
        for field in ['hip_z','knee_q','knee_torque','phase_current','foot_clearance']:
            curves={k:df[field].to_numpy() for k,(df,s) in results.items()}
            if field in ref:curves['Reference']=ref[field].to_numpy()
            st.subheader(field);st.line_chart(pd.DataFrame(curves,index=ref.time))
        for k,(df,s) in results.items():
            st.download_button('Export '+k+' CSV',df.to_csv(index=False),k+'.csv')
            if st.button('Animate '+k):
                with tempfile.TemporaryDirectory() as tmp:
                    path=Path(tmp)/'motion.gif';animate(df.to_numpy(),r,path);st.image(path.read_bytes())
with docs:
    for name in ['STAGED_METHOD.md','THEORY.md','working_log.md']:
        st.markdown(Path(__file__).with_name(name).read_text())
    st.json(json.loads(Path(__file__).with_name('commercial_data.json').read_text()))
