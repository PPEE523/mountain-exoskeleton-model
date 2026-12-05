# Extension: risk and deployment screening

Run from repository root with requirements.txt installed:

    python reproduce.py --check
    python -m unittest discover -s tests -v
    python risk_analysis.py --samples 1000
    python optimize_extension.py

Outputs go to results/extension (new tables; manuscript tables unchanged).

## Interpretation and outstanding work
- Q3: empirical participant median stride peaks, interpolated between matching participants and scaled by assumed load coefficient. This is a screening statistic, not a probability of injury or a peak of an interpolated time series. Subjects are intersected across visited supported conditions. Coverage below 1 means no full-route safety claim. Unassisted demand and optimistic per-joint 30 Nm reduction bound do not establish actual active net torque; no actuator allocation has been measured. The optimistic bound is applicable only as a theoretical bound on a powered joint.
- Battery risk is depletion before arrival in the original ODE, with fatigue as a competing stopping event. Passive penalty is instantaneous at the terminal terrain and fatigue, not a continuation simulation.
- Gait loss is expected mismatch energy under zero-mean Gaussian phase error and the assumed cosine penalty; it is post-processing only. Actual impact energy and feedback into fatigue still require implementation/validation.
- Monte Carlo uses independent uniform mass 1–4 kg, SOC .05–1, load coefficient .5–1.5, phase RMSE .03–.15 and reference activity 4–7 W/kg. Same draws across scenarios. These are exploratory distributions, not population frequencies. Spearman rank screening is not Sobol variance decomposition. No forced ranking of incommensurable metrics; choose explicit common loss scales and test weight sensitivity before claiming a dominant risk.
- Q4: 56 finite candidates per user/route/SOC; same lexicographic objective for sequential and joint search. Completion before energy, ascent before weight for incomplete tasks. This is a grid optimum, not continuous global optimum. Torque screening is reported, not enforced; therefore choices are not certified safe or ready for deployment. Original controller gain is tuned; independent feedback coefficients are not optimized.
- Fleet: illustrative energy per rental = one simulated ascent times 1, 2 or 3; not measured round-trip energy. Additional costs 0/10/20 CNY per rental are scenario assumptions. Capacity assumes deterministic rentals, full charging after each use, available chargers and initially charged inventory; no queuing simulation, rescue procurement model or actual site cost validation.
- Before paper submission: calibrate stair residual and fatigue model, select actuator joint/phase and link torque to mechanical power, integrate mismatch into ODE, enforce safety/coverage constraints in optimization, compare no-device and equal-energy baselines, specify risk scales, verify test and numerical results, generate figures, update manuscript and AI disclosure.
- These new scripts were authored using AI; runtime validation is not yet confirmed. Do not report generated numbers until the commands have been run and reviewed.
