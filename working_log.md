# 2026-12-07
- Developed reduced planar dynamics and interchangeable actuators.
- Initial drop results sensitive to assumed contact.
- Initial hopping controller failed to produce consistent required-height hops; QDD did not lift off meaningfully, SEA alternated high and low flights.
- Explicit integration slow for SEA crouch; switched to LSODA. Convergence comparison pending.
- Both crouch baselines settled about 3.74 mm below target.
- Basic mathematical checks previously passed; motor parameters provisional.
- Porting to private repository and Streamlit UI. Hosted execution not yet validated.
