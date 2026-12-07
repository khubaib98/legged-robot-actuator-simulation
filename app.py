"""Streamlit entry point: same equations as the command-line simulator."""
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
import streamlit as st
from config import Robot,Actuator,Test
from run import simulate,metrics,animate,HEAD

st.set_page_config(page_title='Maiden actuator simulation',layout='wide')
st.title('Maiden — actuator simulation lab')
st.caption('First-principles Python testbench | v0.1 | provisional, not a validated architecture decision')
lab,theory,log=st.tabs(['Simulation','Theory and references','Working log'])
with theory:
    st.markdown(Path(__file__).with_name('THEORY.md').read_text())
with log:
    st.markdown(Path(__file__).with_name('working_log.md').read_text())
with lab:
    case=st.selectbox('Test case',['drop','hop','crouch'])
    kind=st.radio('Actuator',['QDD','SEA'],horizontal=True)
    with st.form('parameters'):
        a,b,c=st.columns(3)
        with a:
            ratio=st.number_input('Gear ratio',1.,30.,8. if kind=='QDD' else 15.,key='ratio_'+kind)
            kt=st.number_input('Torque constant (Nm/A peak)',.01,.5,.10,step=.01)
            resistance=st.number_input('Phase resistance (ohm)',.005,2.,.10,step=.005,format='%.3f')
            inertia=st.number_input('Rotor inertia (kg m²)',.000001,.001,.00008,format='%.6f')
        with b:
            spring=st.number_input('SEA spring stiffness (Nm/rad)',20.,800.,180.,disabled=kind=='QDD')
            spring_damping=st.number_input('SEA damping (Nms/rad)',0.,2.,.15,disabled=kind=='QDD')
            ambient=st.number_input('Ambient temperature (°C)',25.,40.,40.)
            thermal_r=st.number_input('Thermal resistance (K/W)',.1,10.,1.8)
            thermal_c=st.number_input('Thermal capacitance (J/K)',1.,200.,45.)
        with c:
            kp=st.number_input('Position gain',1.,200.,85.)
            kd=st.number_input('Velocity gain',.1,20.,5.)
            ground=st.number_input('Ground stiffness (N/m^1.5)',10000.,500000.,150000.)
            friction=st.number_input('Friction coefficient',0.,1.5,.7)
            animation=st.checkbox('Generate GIF animation',value=True)
        st.caption('Fixed: 48 V bus, 40 A phase peak limit, 3.5 kg system. Actuator mass is not validated.')
        submitted=st.form_submit_button('Run simulation',type='primary')
    if submitted:
        r=Robot(ground_k=ground,friction=friction)
        p=Actuator(kind=kind,ratio=ratio,kt=kt,ke=kt,resistance=resistance,rotor_inertia=inertia,spring=spring,spring_damping=spring_damping,ambient=ambient,thermal_R=thermal_r,thermal_C=thermal_c)
        test=Test(name=case,duration={'drop':3.,'hop':5.,'crouch':60.}[case],kp=kp,kd=kd)
        try:
            with st.spinner('Integrating physics...'):
                d=simulate(r,p,test)
                summary=metrics(d,r,p,test)
                gif=None
                if animation:
                    with tempfile.TemporaryDirectory() as temp:
                        path=Path(temp)/'motion.gif'
                        animate(d,r,path);gif=path.read_bytes()
                st.session_state['result']=(d,summary,gif)
        except Exception as exc:
            st.session_state.pop('result',None)
            st.error(f'Simulation failed: {exc}')
    if 'result' in st.session_state:
        d,s,gif=st.session_state['result']
        st.subheader(f"Last completed run: {s['case']} / {s['actuator']}")
        a,b,c=st.columns(3)
        a.metric('Peak contact force',f"{s['peak_force_N']:.1f} N")
        b.metric('Peak knee torque',f"{s['peak_knee_torque_Nm']:.2f} Nm")
        c.metric('Peak temperature',f"{s['max_temperature_C']:.2f} °C")
        if s['voltage_infeasible_samples']:st.warning('Voltage/current constraints incompatible in some samples; results are not physically valid there.')
        if gif:st.image(gif,caption='Simulated motion (accelerated for crouch)')
        df=pd.DataFrame(d,columns=HEAD)
        sample=df.iloc[::max(1,len(df)//2500)].set_index('time')
        for title,cols in [('Height (m)',['hip_z','foot_clearance']),('Ground force (N)',['normal_force']),('Knee torque (Nm)',['torque_request','knee_torque']),('Phase current (A)',['phase_current']),('Temperature (°C)',['temperature'])]:
            st.subheader(title);st.line_chart(sample[cols])
        st.json(s)
        st.download_button('Export full simulation CSV',df.to_csv(index=False),'simulation.csv','text/csv')
