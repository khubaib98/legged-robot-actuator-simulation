# Maiden knee actuator: QDD vs SEA

First-principles investigation of the knee actuator architecture for the rail-constrained single leg
of the Maiden simulation task (`documents/Maiden_Simulation_Engineer_Task.pdf`).

**Deliverables**
* Decision memo: `documents/decision_memo.md` (also page 9 of the app)
* Working log: `working_log.md` (page 10)
* Unresolved issues and hardware tests: section 6 of the memo
* Theory and derivation: `THEORY.md`, `derivations/symbolic_model.py`; assumptions: `ASSUMPTIONS.md`; method: `STAGED_METHOD.md`
* Commercial parameter database with sources: `commercial_data/actuators.json`
* Isaac Sim model (written, not yet executed here): `isaac_sim/`

## Run it

```bash
python -m venv .venv && . .venv/bin/activate        # Python 3.12
pip install -r requirements.txt pytest
python -m pytest -q tests                            # fast checks (~1 min)
python verification/checks.py                        # 25 independent checks -> results/verification.json (~1 min)
python scripts/run_studies.py                        # all sweeps and comparisons -> results/ (~30 min, 4 cores)
streamlit run app.py                                 # the engineering app
```

## Code map

| file | responsibility |
|---|---|
| `config.py` | client constants (fixed) and modelling assumptions (sweepable) |
| `physics.py` | kinematics, hip posture law, 3-DOF Lagrangian dynamics, Hunt-Crossley contact, energy, reactions |
| `inverse_dynamics.py` | **Stage 1**: event-synchronised motion laws with an ideal knee torque source, metrics, legacy method |
| `actuators.py` | **Stage 2**: commercial data conversion, electrical model, QDD and SEA plants, spring sizing, mass budget |
| `comparison.py` | Stage 2 simulations and metrics with the same motion laws |
| `visualization.py` | Plotly figures and GIF animations from simulated data only |
| `app.py`, `app_pages.py` | Streamlit app (10 pages) |
| `scripts/run_studies.py` | offline sweeps, screening, comparisons A/B, sensitivity |
| `verification/checks.py`, `tests/` | verification suite and CI tests |
| `isaac_sim/` | Isaac Sim model and comparison script |
