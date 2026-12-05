# Joint feasibility

The phase-resolved residual is the scaled unassisted reference torque minus the commanded assistive torque. A joint with zero assistive basis stays subject to its full reference demand. For an unactuated ankle, the necessary bound is the maximum absolute reference moment multiplied by effective mass. If this exceeds the modeled 120 N m limit at any studied phase, hip and knee commands cannot repair the violation.

The integrated design screen excludes 72,576 design–condition combinations using this necessary condition. The analytical exclusions count design records. Each individual state simulation has its own records. The group reference and participant diagnostics describe source-sample behavior under assumed mass scaling. [Necessary-condition receipt](../results/baseline/integrated/E08_status.json) · [Joint diagnostics](../results/validation/joint_feasibility/) · [Code](../experiments/joint_feasibility.py)
