# When Does Mountain Hiking Assistance Pay for Its Weight?

## Abstract

Portable assistance trades reduced biological work for hardware mass, battery drain and gait-control uncertainty. We combine a loaded-walking metabolic law with phase-resolved ankle, knee and hip constraints and a fatigue–battery state model. The study compares prescribed tourist and rescue ascents on three synthetic routes. A finite co-design search identifies a conditional tourist S1 candidate. In 32 independently seeded completed trips, it reduces modeled human energy relative to same-mass passive wear while raising energy relative to unaided walking by 3.73–28.35 Wh. Full-service operation remains conditional on hardware and downhill evidence. The rental model quantifies the logistical consequences under specified assumptions and preserves a conventional rescue baseline.

# Methods

## Task and metabolic model

The route consists of ramp and stair segments of measured-in-model length and slope. For speed v and slope theta, ds/dt = 60v and dH/dt = 60v sin(theta) with t in minutes. Both derivatives vanish in scheduled rests. N uses no hardware. P wears passive hardware. C uses a constant assistance target. D is adaptive or uses an energy objective.

External mass X is payload L for N and L + 4.5 + battery mass + bilateral hardware increment otherwise. The Pandolf activity term is A = 1.5 M + 2(M+X)(X/M)^2 + (M+X)(1.5v^2 + 0.35v × 100 tan(theta)) - P_r. An incremental stair term c_s(h/0.15)(M+X)gv sin(theta) is available for sensitivity. Main runs set c_s = 0. Step height still selects the stair gait reference. P_r = 1.2 M W. Walking human power equals max(P_r, P_r + (1+0.15F)A - beta p_plus + p_minus). Resting power equals P_r. Gross Wh is the time integral of P_h/60. Compare N and same-mass P with active assistance only over matched completed tasks. Passive diagnostic energy can be evaluated without the joint gate.

## Joint constraints and control

For joint j and phase phi, the Camargo group curves supply normalized torque q_j and angular velocity omega_j. Joint demand is d_j = q_j(M + alpha_L L + alpha_e m_d). Test all four corners of the independent coefficient rectangle [0.5, 1.5]^2 and the nominal setting (1, 1). At each phase, residual torque is affine in both coefficients. Reference joint profiles are held fixed as pace varies because a full-cycle speed correction lacks identification. P0 keeps missing data. P1 is a terminal-closure sensitivity. The 21.779-degree ramp remains outside reference coverage.

An installed joint uses nonnegative amplitude A_j times a periodic template b_j(phi - delta_j - epsilon_j), with delta_j the chosen timing and epsilon_j the realized error. Separate positive and negative power at each joint and phase, then sum and double for bilateral work. Residual torque is one-sided and obeys |d_j - A_j b_j| <= 120 - rho N m on the declared grid. Shared bilateral positive power is bounded by 0.4M W and represented mechanical and biological limits. Independent phase errors require the sum of per-joint worst power coefficients. Finite sampled checks enforce directional torque, instantaneous positive and negative power and torque rate where hypothetical caps are supplied. In the absence of a verified continuous envelope, these calculations give output requirements.

For fixed shapes, joint constraints reduce to amplitude intervals. Shared power constraints remain linear. Projection minimizes absolute deviations from command. Nominal relief is beta c_plus·A - c_minus·A. Robust weighted control maximizes b - lambda e with b at or below all scenario relief values and e at or above all scenario battery powers. Fallback minimum draw is at the componentwise lower endpoint when all battery coefficients are nonnegative. The controller does not observe the realized phase and load settings used for exposure checks.

## Battery, fatigue and stopping

Battery draw equals p_plus/eta + kappa_minus p_minus + idle; dE/dt = -P_b/60. The primary runs use no regeneration, zero braking surcharge, 5 W idle and 180 Wh per kg battery capacity. Fatigue evolves during walking at k_f[(P_h-P_r)/(P_ref M)]^1.5 and during rests at -k_r F. A held command reduces the positive net power to z = a + b F. Its solution is z(t) = z(0)/(1 - t b k_f sqrt(z(0))/(2(P_ref M)^1.5))^2. The power floor and its integral are accounted for exactly. Pair coincident arrival, fatigue and depleted or reserve events. Finite route arrival is a lower bound on capability. Repeated profiles, deadlines, unsupported geometry and refusals retain separate stop classifications.

Energy lookahead reserves the sum of future interval minimum worst-case draws plus rest idle. Current battery allowance is charge less the reserve floor and future suffix, scaled by interval duration. A failed sufficient budget applies to the declared robust plan. An optimistic gross human energy bound fixes pace and rest and assumes p_plus reaches 0.4M and p_minus is zero throughout walking. Scalar comparison implies lower fatigue and lower metabolic energy. If even that energy exceeds matched completed N, every controller with the same mass, cap and metabolic gain fails to save energy for that task.

## Risk, selection and deployment

E is physical depletion strictly before fatigue and arrival. Severity is positive fractional dead-load excess over matched unassisted power. G is integrated positive actual-minus-nominal-phase human power at the same fatigue and command, divided by integrated nominal human power. J is executed residual torque above 120 N m, with exceedance time and phase fraction. Pre-exposure stress refusal records a modeled proposal without executed overload. Unknown outcome intervals are [k/n,(k+u)/n] for k known events and u unknown outcomes. Wilson intervals describe known-outcome subsets. Pair policy comparisons on shared draws. Conditional rankings require identified loss.

Co-design screens a finite hardware and phase grid and compares held strategies on a shared reduced candidate set. Hierarchical selection fixes the battery from a declared reference first. Independent seeded draws evaluate the selected policy. Physical deployment requires complete represented safety and matched energy accounting, full-charge dispatch, battery reserve and complete service evidence including descent and return. Devices, charged packs and charging ports are separate finite resources. Annual contribution equals revenue less annualized frame, pack, charger and maintenance costs, electricity, wear, labor and transfer. Conventional rescue remains the baseline where active rescue equipment misses the admission gate.


# Final results

## Q1. Human metabolic energy

The selected tourist S1 configuration is candidate 157. It uses a signed hip–ankle basis, a 1.5 kg battery, 1.2 kg bilateral hardware increment and an assumed 30 N m ankle peak per side. All 32 matched independent confirmation tasks reached 3,000 m in 55 min. Human energy was 3.73–28.35 Wh above unaided and 19.14–43.76 Wh below the same-mass passive metabolic counterfactual. Passive energy is available even where passive torque prevents operational completion. The tourist S1 ideal break-even hardware increment is approximately 1.61 kg at 1 kg battery, 0.4 W/kg and beta = 2. The associated necessary ideal cap is approximately 0.376 W/kg at 1 kg battery and 1.2 kg increment. These bounds grant ideal full positive power and zero negative work.

## Q2. Fatigue, battery and ascent

The S1 completion reaches 417.11 m of cumulative ascent. It establishes a finite-route lower bound. The physical repetition cases and the sampled operational cases are tabulated with first stops, elapsed time and energy/fatigue trajectories. Where a reference disappears before a physical stop, maximum phase-resolved ascent remains unresolved. The historical aggregate-power repetition is an independent diagnostic with the original frame mass. Higher or lower pace changes progression and metabolic demand while the reference joint waveforms are fixed.

At 1 m/s, full initial charge, 30 min walking plus 5 min rest, and up to five repeats of S1, the physical diagnostic gives the following maxima under the prescribed controls and schedule.

Tourist diagnostic N/P/C/D ascent: 642.79/578.16/604.39/605.49 m. Fatigue stops all four cases.

Rescue diagnostic N/P/C/D ascent: 417.60/372.19/390.42/391.10 m. Fatigue stops all four cases.

## Q3. Modeled occurrence and exposure

The final risk suite evaluated 144,000 scenario-policy trials across two policies and 144 policy cells. There were 72,758 trials with positive executed model distance. Guided offline gating and diagnostic execution share the same draws. Risk cells report physical depletion, gait mismatch and executed overload, as well as unknown outcomes and refusal counts. A cell with incomplete exposure only identifies bounds. A modeled absence of executed overload can coexist with a substantial refusal rate. The simulations use synthetic distributions and support comparisons within this study.

For the tourist S1 robust-policy diagnostic at 0.03 cycle RMS and zero reserve, 1,000 draws produced 31 early depletion events, 327 gait mismatch events and 5 executed overloads. The corresponding unconditional modeled losses were 0.00255, 0.00394 and 0.00008. Gait mismatch leads this cell under equal loss normalization. The comparable rescue reference did not supply exposure, leaving the risk ranking unidentified.

The selected adaptive controller was tested separately in 12,000 trials. In its offline-gated 0.03 cycle RMS, 15% reserve case, 575 of 1,000 draws arrived, and 272 showed gait mismatch. There were 184 unknown outcomes. The mismatch occurrence is bounded by 27.2% and 45.6%. The zero observed overload count in this cell shares the unknown exposure denominator.

## Q4. Co-design and rental operations

Joint and conditional hierarchical selection gave mean matched human energy of 492.51 and 493.87 Wh, respectively. This gap is conditional on the common reduced design set and shared selection scenarios. The original hip reference has no sampled feasible battery in the relevant grid. Full-route refined feasibility was found only for T/S1. The independent rescue pool required 6 devices in the least-cost conditional service scenario. Procurement and dispatch require evidence for continuous hardware operation and the complete return journey. Retain conventional rescue and the zero-purchase case. The external rental benchmark assumes three hours and 58.5 Wh per service. It includes distinct sensitivity cases for duration, draw, demand, labor and equipment costs.

## Verification and limitations

The recovered M03 baseline reproduced 144/144 dynamic records. Frozen seven-table reproduction and actual test logs accompany the results. Modeled checks preserve 120 N m and shared positive power. Individual load transfer remains uncalibrated, the waveform evidence is finite phase sampling, the operational model lacks descent validation, and hardware requirements need instrumented bench validation.


# Figures

![Human energy changes on identical completed tourist tasks. Passive is a physiological counterfactual.](../../figures/final_v3/01_matched_energy.png)

![Negative upper bounds rule out net savings at the fixed speed, rest and 0.4 W/kg cap.](../../figures/final_v3/02_energy_bound.png)

![Counts use the declared directed test sets. Rescue has more hardware combinations.](../../figures/final_v3/03_corner_events.png)

![Repeated S1 profiles include scheduled rests. The phase-model diagnostic relaxes joint thresholds.](../../figures/final_v3/04_ascent.png)

![Tourist S1, 0.03 cycle RMS and zero reserve. Endpoints are identification bounds, with no confidence interpretation.](../../figures/final_v3/05_risk_bounds.png)

![Nondominance applies to the refined finite shortlist and shared selection cases.](../../figures/final_v3/06_design_frontier.png)

![Conditional external service scenario with no spare packs and one charger per five devices.](../../figures/final_v3/07_fleet_service.png)

![Contribution assumes 80 CNY per rental and an extra 300 CNY per frame-year.](../../figures/final_v3/08_fleet_economics.png)

# References and evidence scope

- Pandolf KB, Givoni B, Goldman RF (1977). Predicting energy expenditure with loads while standing or walking very slowly. Journal of Applied Physiology, 43, 577–581. DOI 10.1152/jappl.1977.43.4.577. [Primary publication](https://pubmed.ncbi.nlm.nih.gov/908672/)
- Camargo J, Ramanathan A, Flanagan W, Young A (2021). A comprehensive, open-source dataset of lower limb biomechanics in multiple conditions of stairs, ramps, and level-ground ambulation and transitions. Journal of Biomechanics, 119, 110320. DOI 10.1016/j.jbiomech.2021.110320. [Primary publication](https://www.sciencedirect.com/science/article/pii/S0021929021001007)
- Minetti AE, Moia C, Roi GS, Susta D, Ferretti G (2002). Energy cost of walking and running at extreme uphill and downhill slopes. Journal of Applied Physiology, 93, 1039–1046. DOI 10.1152/japplphysiol.01177.2001. [Primary publication](https://doi.org/10.1152/japplphysiol.01177.2001)
- Slade P, Kochenderfer MJ, Delp SL, Collins SH (2022). Personalizing exoskeleton assistance while walking in the real world. Nature, 610, 277–282. DOI 10.1038/s41586-022-05191-1. The portable prototype reports 1.2 kg per ankle and peak 54 N m at 1.5 m/s. A continuous duty envelope for this application's terrain and waveform remains unavailable. [Primary publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC9556303/)
- Bryan GM and colleagues (2021). A hip–knee–ankle exoskeleton emulator for studying gait assistance. International Journal of Robotics Research. DOI 10.1177/0278364920961452. Laboratory emulator evidence without a portable continuous duty validation for these cases. [Primary publication](https://journals.sagepub.com/doi/full/10.1177/0278364920961452)
- Ding Y, Kim M, Kuindersma S, Walsh CJ (2018). Human-in-the-loop optimization of hip assistance with a soft exosuit during walking. Science Robotics, 3, eaar5438. DOI 10.1126/scirobotics.aar5438. The protocol supports studying individualized timing, while the route-level benefit coefficients here remain scenario inputs. [Primary publication](https://www.science.org/doi/10.1126/scirobotics.aar5438)
- Mooney LM, Rouse EJ, Herr HM (2014). Autonomous exoskeleton reduces metabolic cost of human walking during load carriage. Journal of NeuroEngineering and Rehabilitation, 11, 80. DOI 10.1186/1743-0003-11-80. The study reported an 8 ± 3% reduction under its own load-carriage protocol. Its result supplies an external scale comparison for the modeled benefits. [Primary publication](https://jneuroengrehab.biomedcentral.com/articles/10.1186/1743-0003-11-80)
- 2027 MCM campus selection problem. 27美赛校选题目.pdf. Scenario masses, energy density, efficiency, resting power, fatigue coefficient and 120 N m modeled threshold.

Source links checked 2026-12-05. Load transfer, marginal metabolic gain, braking surcharge, idle and operating costs are declared model assumptions.


# AI Tool Usage Statement

ChatGPT contributed mathematical formulation, literature review and manuscript development. Codex implemented numerical methods, integrated experimental runners, ran tests and simulations, and generated the figures and this draft. The project team is responsible for checking claims, choosing the final text and submitting the report. Academic review is pending.
