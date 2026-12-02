# Unified energy and metabolic model

## Scope and evidence status

This note defines a dimensionally consistent accounting layer for the coupled
model. It separates (i) joint mechanical power, (ii) positive and negative
mechanical work, (iii) battery-side electrical energy, and (iv) human metabolic
energy. The Camargo dataset provides unassisted joint kinetics/kinematics; it
does not measure exoskeleton actuator torque, battery current, or metabolic
gas exchange. Consequently, the equations below are a model structure, not a
claim that all coefficients have been empirically calibrated for the hiking
routes.

## 1. Joint mechanical power

For joint j, with exoskeleton torque applied to the human and the same
anatomical sign convention as joint angular velocity,

    P_exo,j(t) = tau_exo,j(t) * omega_j(t).

For n assisted joints,

    P_exo(t) = sum_j P_exo,j(t).

Positive power is mechanical energy delivered by the exoskeleton to the
human-joint system. Negative power is mechanical energy absorbed by the
actuator. This sign convention must be checked against the actuator torque
sensor convention; the equal-and-opposite torque exerted by the actuator
housing is not the torque to insert here.

## 2. Positive, negative and net work

    P_plus = max(P_exo, 0)
    P_minus = max(-P_exo, 0)
    W_plus = integral(P_plus dt)
    W_minus = integral(P_minus dt)
    W_net = W_plus - W_minus.

For phase-resolved gait data sampled at N equally spaced points over one
stride of duration T_s, the per-stride energy is approximated by

    W_plus,stride = T_s/N * sum_k max(P_exo,k, 0)
    W_minus,stride = T_s/N * sum_k max(-P_exo,k, 0).

For bilateral data, sum the left and right limb contributions. Do not apply an
extra factor of two if both limbs are already present. For repeated strides,
multiply by stride count or integrate over the actual time history. Average
power is work divided by elapsed time, not the peak instantaneous power.

## 3. Battery-side energy

Let eta_m be motoring efficiency, eta_r be the fraction of absorbed negative
mechanical power returned to the battery, and P_aux be controller/sensor/idle
power. Then

    P_bat = P_plus/eta_m - eta_r*P_minus + P_aux
    E_bat_draw = integral(P_plus/eta_m + P_aux) dt
    E_regen = integral(eta_r*P_minus) dt
    Delta E_bat = E_bat_draw - E_regen.

If regenerative braking is not demonstrated for the selected actuator and
battery, set eta_r=0. A negative mechanical-work interval must never
automatically be treated as battery charging. A full battery also requires
charge acceptance limits; this first-order model does not credit energy that
cannot be accepted. Battery capacity is

    E_cap = battery_specific_energy * battery_mass
    SOC(t) = E_remaining(t)/E_cap.

The coupled hiking simulations retain eta_r=0 as the conservative baseline.
The motor efficiency in the scenario file is an assumed lumped drive-train
efficiency; it should eventually be replaced by measured efficiency maps
depending on torque, speed, voltage and temperature.

## 4. Human metabolic power and energy

Human metabolic power is not equal to exoskeleton mechanical power. Define

    P_h = max(P_rest,
        P_rest + (1 + k_F F) P_task
        - k_A P_plus
        + k_N P_minus
        + k_phi (2 pi e_phi)^2 P_plus).

Here P_task is the task-related metabolic increment above rest, F is the
dimensionless fatigue state, e_phi is the wrapped phase error in cycles,
k_F is fatigue feedback, k_A is an empirical metabolic-assistance coefficient,
k_N is an empirical cost coefficient for actuator-absorbed negative work,
and k_phi is a phase-mismatch penalty coefficient. The last two terms are
phenomenological penalties, not thermodynamic identities. All k coefficients
must be calibrated or sensitivity-tested. If no evidence exists for negative
work or phase penalties, set their coefficients to zero and report them as
uncalibrated extensions rather than silently assuming them.

    E_human = integral(P_h dt)
    E_human,net = integral((P_h - P_rest) dt).

The energy-saving comparison must use matched task completion, route, speed,
load and rest protocol. If one case stops earlier, compare energy only over
the common completed distance/time or explicitly report both task completion
and total energy; do not claim that a shorter truncated trial is more
efficient.

The metabolic benefit relative to a matched reference condition is

    B_met = E_human,reference - E_human,exo
    R_met = B_met/E_human,reference * 100%.

The reference condition must be stated: no device, passive device worn, or
device powered off. These are not interchangeable because device mass changes
the metabolic cost.

## 5. Fatigue coupling

The existing fatigue ODE uses a task-normalized metabolic increment:

    dF/dt = a_F * [(P_h - P_rest)/(M P_ref)]^gamma

during walking, and

    dF/dt = -r_F F

during rest. Time units in the implementation are minutes, so the rate
coefficients are per minute and power must be converted consistently when
integrating Wh. F is clipped by the terminal event at F=1. P_ref is a
normalization scale, not a measured aerobic capacity or clinical fatigue
threshold. These parameters remain assumptions until calibrated.

## 6. Coupling and optimization

The assistance torque waveform must be specified per joint and gait phase:

    tau_exo,j(phi) = A b_j(phi - e_phi).

The amplitude A is constrained by actuator peak torque and positive mechanical
power, and by residual human joint torque:

    |tau_human,j(phi) - tau_exo,j(phi)| <= tau_limit,j.

The present scalar-amplitude approximation and symmetric bilateral gait
assumption are screening simplifications. A future implementation should use
separate actuator limits per joint, measured left/right profiles, and torque
and power constraints at every phase sample.

A consistent design objective can be written as

    min J = w_h E_human,net + w_b E_bat_draw
            + w_m m_battery + w_r Risk

subject to route completion, SOC reserve, actuator torque/power limits,
fatigue bounds and data-coverage constraints. Weights require explicit units
or normalization. An alternative is lexicographic optimization: require
completion and feasibility first, then minimize metabolic energy, battery
energy and mass in a declared order. Do not combine incomparable raw Wh,
kg and risk scores without scaling.

## 7. What the current public data can and cannot identify

Camargo et al. joint moment and kinematic profiles can estimate reference
joint demand and angular velocity. Their product gives biological joint
mechanical power for the measured unassisted gait. It does not directly give
exoskeleton torque or exoskeleton battery draw. The current load correction
tau_loaded = q_reference (M + alpha L) remains an explicitly assumed
approximation; it is not validated for loaded rescuers or every joint/terrain.

The metabolic-assistance coefficient k_A, phase penalty k_phi, negative-work
cost k_N, motor efficiency map, auxiliary draw, and regenerative efficiency
cannot be identified from the Camargo kinetics data alone. They require
actuator bench tests, instrumented exoskeleton trials, and indirect
calorimetry. Until then, publish parameter ranges and scenario sensitivity,
not a single purportedly measured metabolic benefit.

## 8. Literature grounding

- Sawicki & Ferris (2008), *Mechanics and energetics of level walking with
  powered ankle exoskeletons*, J Exp Biol, DOI: 10.1242/jeb.009241. The paper
  separately evaluates exoskeleton mechanical power and human metabolic
  expenditure and reports that reductions in positive joint mechanical power
  are not proportional to metabolic reduction.
- Collins, Wiggin & Sawicki (2015), *Reducing the energy cost of human walking
  using an unpowered exoskeleton*, Nature, DOI: 10.1038/nature14288. Passive
  elastic assistance reduced metabolic cost without net positive mechanical
  work, demonstrating that mechanical work alone does not determine metabolic
  benefit.
- Zhang et al. (2017), *Reducing the metabolic cost of walking with an ankle
  exoskeleton: interaction between actuation timing and power*, J NeuroEng
  Rehabil, DOI: 10.1186/s12984-017-0235-0. Timing and power jointly affect
  metabolic outcomes; this supports an explicit phase term but does not
  supply coefficients transferable to mountain hiking.
- Autonomous exoskeleton load-carriage study (2014), J NeuroEng Rehabil,
  DOI: 10.1186/1743-0003-11-151. It reports separate mechanical and electrical
  power and distinct positive/negative power-transfer efficiencies. This
  supports separate actuator/battery accounting; the reported efficiencies
  are device-specific and must not be copied as universal constants.
