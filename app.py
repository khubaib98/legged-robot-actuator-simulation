"""Maiden knee actuator investigation: Streamlit entry point (Streamlit Community Cloud runs this file).

Pages live in app_pages.py. Heavy studies are precomputed by scripts/run_studies.py into results/.
"""
import streamlit as st

st.set_page_config(page_title='Maiden knee actuator: QDD vs SEA', layout='wide')
import app_pages as P  # noqa: E402

pages = [st.Page(P.page_overview, title='1 Project overview', url_path='overview', default=True),
         st.Page(P.page_model, title='2 Robot model', url_path='model'),
         st.Page(P.page_stage1, title='3 Stage 1 inverse dynamics', url_path='stage1'),
         st.Page(P.page_studies, title='4 Trajectory & sensitivity', url_path='studies'),
         st.Page(P.page_library, title='5 Actuator library', url_path='library'),
         st.Page(P.page_stage2, title='6 Stage 2 QDD vs SEA', url_path='stage2'),
         st.Page(P.page_verification, title='7 Verification & validation', url_path='verification'),
         st.Page(P.page_theory, title='8 Theory & references', url_path='theory'),
         st.Page(P.page_decision, title='9 Engineering decision', url_path='decision'),
         st.Page(P.page_log, title='10 Working log', url_path='log')]
st.navigation(pages).run()
