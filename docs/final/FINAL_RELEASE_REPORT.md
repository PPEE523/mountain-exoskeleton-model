# V3.0-rc2 technical acceptance

This release updates `work/final-v3.0` and [PR #2](https://github.com/PPEE523/mountain-exoskeleton-model/pull/2) from rc1 commit `e1fe19d62feccb74780f986acbe72c717b425ab4`. The existing paper draft and frozen experiments remain archived at that commit and in the checkout. Review the results and English figure index before carrying numbers into the manuscript.

## F01. Safety and mathematical consistency

| Quantity | rc1 | rc2 |
| --- | ---: | ---: |
| Highest shared positive mechanical power over independent phase error (W) | 26.010197009 | 25.999999 |
| Highest shared positive mechanical power over common phase error (W) | 26.010197009 | 25.999999 |
| Audited walking commands | 54 first commands by segment and run | 11,398 held commands |
| Sampled gait and command audit rows | 162 | 34,194 |
| Minimum robust joint margin (N m) | 0.0 | 0.0 |
| Maximum independent battery power envelope (W) | unavailable | 52.918213 |
| Maximum excess over the interval battery allowance (W) | unavailable | 3.55e-15 |

The 26 W positive mechanical cap and 120 N m per-side criterion are fixed. The 1e-6 W numerical guard absorbs solver tolerance. Shared battery power includes one idle term and uses the same realized phase for positive and negative power at each joint. The four corner tests include finite-reserve cases that finish at the charge floor. Rated caps also remain unchanged for the rescue population. V3 now uses actual speed in (M + X)g v sin(theta) while retaining the 1 m/s default. Breakpoint constraints cover continuous phase-error values for the sampled gait quadratures. The refined gait grids remain finite audits of the modeled waveform. [Comparison and audit](../../results/final_v3_rc2/rectification_comparison.csv) · [Mathematical scope](FINAL_THEORY.md)

## F02. Risk reporting

The fixed-reference analysis re-scored 144,000 original trials. The corrected finalist ran 12,000 trials, 6,000 with offline gating. Each severity and occurrence measure has a stated unit and denominator. J's expected loss includes peak, time-average peak, exposure fraction and phase exposure in minutes. In three identified tolerance rows from one fixed-reference diagnostic, the dominant risk changes from J to G when J uses time-average excess or exposure fraction instead of peak excess.

At finalist RMS 0.03 cycles with 15% reserve and gating, arrivals changed from 575 to 611 of 1,000. G events changed from 272 to 307 and G unknowns from 184 to 247. The G identification interval changed from [27.2%, 45.6%] to [30.7%, 55.4%] after the control and denominator corrections. E and J each have zero observed events and 133 unknown outcomes in the corrected slice. An offline safety refusal, partial exposure and executed overload use separate fields. [Finalist evidence](../../results/final_v3_rc2/finalist_risk_cells.csv) · [Ordering changes](../../results/final_v3_rc2/ranking_changes.csv)

## F03. Selection and independent confirmation

Joint and hierarchical calculations compare the same 100-policy shortlist and 72 stress scenarios per policy. Sixty-six policies completed all cases. The new joint and hierarchical mean gross energy values are 492.405 and 493.749 Wh. The rc1 values were 492.506 and 493.872 Wh on its 12-case selection set. The comparison across releases includes the scenario expansion.

Candidate 157 remains the joint selection. Its exact policy ID is `841078283dcf0ddad93599abaea384d3e97a04ef8275dc84126edbe9db3bf247`. It uses nominal relief and reserve lookahead. The declared tie-break preferred two installed joints over three among policies tied on energy, mass and battery use. The independent confirmation completed 32/32 tasks and the corner confirmation completed 144/144 tasks. Matched human energy remained above unaided walking. Operations use the selected ID and its full-charge 1 min convergence trip for the conditional service extension. No device meets the operational admission criteria. [Selection](../../results/final_v3_rc2/joint_vs_sequential.csv) · [Independent confirmation](../../results/final_v3_rc2/candidates_confirmation.csv) · [Operations](../../results/final_v3_rc2/deployment_status.json)

## F04. Paper materials

Fourteen English figure groups include PNG at 300 dpi, PDF and SVG. The figure index includes captions, scoped use and exact data paths. The claim and parameter registries link assumptions, evidence and unresolved quantities. The results distinguish synthetic metabolic scenarios, matched trips, phase-resolved stops, optimistic bounds, reference diagnostics and conditional operational projections. [Paper handoff](README_DELIVERY.md) · [Figure index](../../results/final_v3_rc2/figure_index.csv)

## F05. Technical verification

- Full on-host unit suite passed 95 tests with zero skips. The run used Windows and the original AB06 test inputs. [Unit tests](../../results/final_v3_rc2/logs/unit_tests.txt)
- Seven frozen baseline tables reproduced. Six M01 tables and all 238 M02 directed runs had zero observed numerical change. All 144 M03 dynamic reference records passed. [Historical check](../../results/final_v3_rc2/logs/historical_reproduction.txt) · [M01/M02](../../results/final_v3_rc2/logs/m01_m02_replay.txt) · [M03](../../results/final_v3_rc2/logs/m03_replay.txt)
- The largest absolute representative battery energy-balance residual was 5.58e-13 Wh. At low charge, halving the hold from 0.5 to 0.25 min changed gross human energy by 0.0564 Wh. Tested step sizes preserve completion. [Convergence](../../results/final_v3_rc2/finalist_control_convergence.csv) · [Numerical status](../../results/final_v3_rc2/final_status.json)
- The frozen core equations, input datasets, historical result and figure trees, and rc1 draft artifacts were checked against the base commit. [Integrity log](../../results/final_v3_rc2/logs/frozen_integrity.txt) · [SHA256 manifest](../../results/final_v3_rc2/SHA256SUMS.txt) · [Reproduction](../../results/final_v3_rc2/README.md)

Technical acceptance is conditional on the represented model and reference data. Continuous hardware duty, continuous gait-phase power, group-to-individual load transfer, full-cycle speed effects, the S3 21.779° ramp, descent, field risk and complete-service demand still require evidence. The final design uses a finite shortlist and reaches zero worst-case modeled torque margin. The offline exposure gate is a simulated diagnostic. Its outputs give no real-time detector performance estimate or field hardware qualification.
