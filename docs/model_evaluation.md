# Model evaluation

## Numerical verification

The study checks units, signed mechanical work, battery energy balance, joint constraints, reserve, lookahead control and risk statistics in the unit suite. All 95 tests pass when the two original Camargo fixtures are present. The baseline replay recalculates seven historical tables, six joint-feasibility tables, 238 reference-speed cases and 144 multi-joint dynamic cases. The complete manuscript run compares 34 newly computed CSV and compressed CSV tables to the frozen records. [Reproduction commands](reproducibility.md)

For the selected 25%-charge policy, hold sizes of 1, 0.5 and 0.25 min give gross human energy of 492.707, 492.572 and 492.516 Wh with the same completion event and ascent. Maximum representative battery imbalance is 5.58e-13 Wh. The independent and common timing audits use 100, 200 and 400 gait nodes. Across 11,398 walking commands the maximum sampled residual is 120 N m, the shared positive work rate is at most 25.999999 W, and the maximum battery allowance excess is 3.55e-15 W. [Convergence](../results/paper/finalist_control_convergence.csv) · [Command audit](../results/paper/finalist_dense_phase.csv) · [Run summary](../results/paper/final_status.json)

## Reference waveform validation

The leave-one-subject-out comparisons use the observed phase interval. For the ankle at 5.2°, the MAE changes from 0.10640 to 0.10335 N m/kg. At 9.207°, it changes from 0.10189 to 0.11087 N m/kg. Full-cycle speed calibration remains unsupported. S3 includes a 21.779° ramp outside observed coverage, and group mean curves can understate individual peak loads. [Holdout results](../results/validation/reference_speed/speed_model_validation_summary.csv) · [Coverage](../results/validation/reference_speed/coverage_policy_comparison.csv) · [Joint-feasibility evidence](joint_feasibility.md)

## Risk and deployment scope

The fixed-reference trials use 100-node exposure; the selected-policy diagnostics use 400 nodes, with a native-grid execution check. Gated runs can leave exposure and full-policy outcomes unknown. The risk tables retain counts, censoring, bounds and denominator definitions. The deployment calculations cover conditional costs and logistics. Descent and return safety, field effectiveness, actuator duty and population injury risk are unverified. [Results](result_index.md)
