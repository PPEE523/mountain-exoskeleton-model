# Reference-speed analysis

The observed-phase analysis compares a geometry-only prediction with a speed-aware fit using leave-one-participant-out and participant–grade holdouts. Trial matching aligns the time basis of raw kinematics and kinetics and keeps participants together when splitting data. The comparison evaluates common observed phases over the training-support overlap. The resulting support excludes calibrated whole-cycle speed dependence, so the paper's phase-resolved controller uses the fixed reference waveform while evaluating the gravity and metabolic terms at actual task speed.

The periodic closure experiment fills only eligible missing terminal samples as a sensitivity case. The unsupported 21.779-degree S3 segment remains outside the reference coverage. [Validation output](../results/validation/reference_speed/) · [Fit and dynamic replay](../experiments/reference_speed.py) · [Raw matching and evidence](../experiments/speed_evidence.py)
