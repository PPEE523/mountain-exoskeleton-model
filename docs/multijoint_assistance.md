# Multi-joint reference

The multi-joint solver compares hip, knee and ankle layouts under a shared bilateral power cap. Its feasibility tests separate the ideal necessary bound from the realizable waveform template. It evaluates independent joint phase errors and distinguishes a single robust command from a phase-adjustable relaxation. The signed-work calculation separates positive and negative work per joint before summing and doubling for the two legs.

The dynamic reference contains 144 replay cases and corresponding stop events. The model checks nonnegative amplitudes, per-side torque constraints, a common power budget, reserve, matched-task energy, and unsupported routes. [Reference tables](../results/validation/multijoint/) · [Solver](../src/multijoint.py) · [Dynamic regression](../results/paper/multijoint_regression.csv)
