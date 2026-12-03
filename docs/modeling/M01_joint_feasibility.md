# M01 — 关节安全不可行性诊断 / V2.1 建模规范与 Codex 任务书
基准：c602cd527eea5905e69025af2bbb547a3bac2ff4。状态：解析诊断完成；数值复核及参数标定待 Codex。本文是建模交付，不替换 V2.0 方程，不宣称新模型已验证。

## 1. 代码审查
gait_coupling.GaitReference.segment(terrain,slope,height) 不接收速度；coupled_model 中 v 仅改变代谢、重力功率上限及行进时间，而非参考力矩/角速度。需求为 q_j(phi)*(M+alpha*(L+4.5+m_b))（N 模式不含设备）。所有关节、背包及设备质量采用同一 alpha；未负重 Camargo 不足以校准该系数。hip 与 hip_knee 均无踝助力；后者共享幅值且模板乘 0.5。120 N·m 是题设每关节峰值约束，不是临床伤害阈值，不得双侧求和后比较。能量积分仍按单侧参考曲线双侧折算。

## 2. 解析结果
令 Q_j=max_phi |q_j|，D=L+4.5+m_b。无踝助力必要条件 Q_a*(M+alpha*D)<=120。若 Q_a>0,D>0，则 alpha_crit=(120/Q_a-M)/D；D=0 时直接检查 M*Q_a。任意非负 alpha 均不可行当 M*Q_a>120。理想可变符号助力的峰值下界为 max(0,Q_a*(M+alpha*D)-120)，仅必要非充分。
由冻结 E07_certificates.csv 的 1 kg 电池、alpha=1 证书反推 Q，S1/S2 使用 5.0° 对 5.2° 边界近似。以下仅首段踝峰值，不代表完整任务。
| user/route | Q (Nm/kg) | body only Nm | payload included Nm | device included Nm | alpha_crit | required reduction fraction vs baseline |
|---|---:|---:|---:|---:|---:|---:|
| T S1/S2 | 1.70218248 | 110.6419 | 114.0462 | 123.4082 | 0.73303 | 0.02762 |
| T S3 | 1.73954246 | 113.0703 | 116.5493 | 126.1168 | 0.53115 | 0.04850 |
| R S1/S2 | 1.70218248 | 127.6637 | 158.3030 | 167.6650 | -0.19159 | 0.28429 |
| R S3 | 1.73954246 | 130.4657 | 161.7774 | 171.3449 | -0.25601 | 0.29966 |
Reduction=1-120/peak. Under frozen reference, rescue cannot pass by alpha>=0 alone; 30 Nm ankle actuator also insufficient at alpha=1, before hardware mass increase. Tourists may pass ankle-only necessary condition within existing exploratory alpha range; cannot infer other joints safe.

## 3. Evidence and M02 candidates (not calibrated)
- Camargo et al. 2021 DOI 10.1016/j.jbiomech.2021.110320: 22 unassisted adults; condition design differs by mode (treadmill speed, ramp inclination, stair height). Do not presume factorial speed-grade data.
- Huang & Kuo 2014 DOI 10.1242/jeb.091587: N=8, level walking 1.25 m/s, varying backpack loads; work and metabolic cost approximately linear with mass. Does NOT establish universal peak torque alpha.
- Sturdy et al. 2025 DOI 10.1016/j.gaitpost.2025.04.007: slope x backpack interactions; uphill hip extension and ankle plantarflexion peaks respond more to load than downhill. Supports joint/terrain-specific effects, not a coefficient to copy.
- Lee et al. 2017 DOI 10.1123/jab.2016-0221: 14 men, 15° uphill, military load protocol; gait and ankle ROM changed. Not a transferable peak torque factor.
- 2018 Royal Society Open Science DOI 10.1098/rsos.180550: 20 adults, speed 1.00/1.25/1.50 m/s, slope 0/±3/±6/±9°; supplementary data https://doi.org/10.6084/m9.figshare.c.4200461 . Speed/slope effects are joint/phase specific. Supplementary figure S2 is candidate quantitative evidence, not yet extracted.
- Nuckols et al. 2020 https://pubmed.ncbi.nlm.nih.gov/32857774/ : uphill redistribution of joint positive power supports distinguishing layouts; work shares are not peak moments.

Candidate model for sensitivity only: tau_j=q_j(terrain,phi)*s_j(terrain,v,phi)*(M+alpha_L,j*L+alpha_e,j*m_device). At s=1 and both alpha equal legacy alpha, exactly recovers baseline. alpha_L/e in [0.5,1.5] are inherited exploratory ranges, not measured confidence bounds. alpha=0 only mechanism check. With scalar s_j, critical s=120/(Q_j*(M+alpha_L L+alpha_e m_device)) for an unassisted joint; do not identify s with speed ratio or assume all moments proportional to v. Use actual speed-matched waveforms and angular velocities if supported; if only peak ratios available, use them for peak sensitivity only, not work/energy integration. Avoid transferring flat/stair/slope coefficients without explicit scope. Device mounting mass effects uncalibrated.

For candidate speed regression with matched phase/conditions, use signed normalized curves q_j(v,g,phi) or paired differences from a documented reference speed; estimate within-subject speed effect, allow slope interaction; no invented v_ref. Verify speed availability and normalization from Camargo metadata and raw signals (progression speed along slope, not horizontal). Hold out participants, not strides; held-out terrain validation separately. If external only peak data, record measured peak, units, speed, terrain, N and uncertainty, with digitization error; do not claim waveform fit. Reject unsupported grade/speed or label scenario extrapolation; stairs separate.

## 4. Codex execution specification (M01 only)
Create experiments/m01_joint_diagnosis.py and tests/test_m01_joint_diagnosis.py, write results/m01/ (do not overwrite frozen/integrated results). Preserve baseline main model and 120 Nm. No new actuators/optimizer this round. Use group_profiles.csv, condition_summary.csv, release subject_profiles.csv if available; report missing data rather than fabricate. Reuse GaitReference/assist_basis and physical cap logic exactly; baseline comparison to E07. Pin commit and output provenance.

D01: all T/R x S1–S3 x every actual route segment; modes N (payload retained), P, C, D; masses 1,2.5,4 kg when device worn; alpha 0,0.5,0.75,1,1.25,1.5; layouts hip, hip_knee for active only; nominal phase 0 initially. Compute per-joint demand peak and phase, zero-basis violations, hardware and positive power amplitude upper bound, safety lower/upper bounds, exact failure reasons (unsupported/missing, unactuated or zero basis phase, cap or interval conflict). Record signed demand and assistance, both raw/interpolated condition and boundary flags. Include counterfactual L=0 and device=0 to decompose mass contributions; do not call zero-alpha physical. Report first failed segment separately, full route necessary-pass only if every segment covered and passes; unknown not zero. For nonactive use amplitude=0; report actual vs hypothetical feasibility separately.

D02: critical alpha and peak reduction required for all supported segments, compare direct and analytic outputs. Two-factor sensitivity alpha_L,alpha_e in [0.5,0.75,1,1.25,1.5]; retain Q curve; report ankle-only and all-joint diagnostics, no claims of calibrated coefficients. Optional uniform moment multiplier s in [0.7,0.8,0.9,1,1.1] is a stress test, NOT speeds; compute exact critical s regardless of grid. Include phase-resolved min peak residual for bounded scalar A as LP: minimize z subject to -z<=d_jk-A*b_jk<=z, 0<=A<=A_cap. Record minimizing A, z, joint, phase. If unknown return unknown.

D03: individual profiles if present, equal-weight subject curves; compare peak of mean vs distribution of subject peaks, per-condition N, median, 5/95 empirical quantiles, min/max. Report percentage over 120 as empirical reference sample only under declared mass scaling, not population injury probability. Avoid pooling all strides as independent. Repeat with phase resolution 100/200/400 (interpolation only); measure stability near threshold. Verify original raw unit and sign where files exist; do not use bilateral sum for torque threshold. Separate 5->5.2 boundary from supported, unsupported above range. Record q and omega reference speed metadata, which fields are identifiable.

D04: evidence inventory for M02. Locate Camargo raw gait speeds or valid progression speed estimator; first audit condition support and subject counts. Acquire published supplement for DOI 10.1098/rsos.180550 and Sturdy load study if accessible; extract only verifiable quantitative peak/waveform data with source/figure/table and units. If unavailable, log access limitation, no fabrication. Assess whether speed/load model can be calibrated; no change to core equations yet.

Outputs: M01_segment_diagnostics.csv, M01_critical_thresholds.csv, M01_mass_sensitivity.csv, M01_subject_peaks.csv (or explicit missing status), M01_speed_evidence.csv, M01_summary.json, M01_report.md, M01_manifest.json (hashes/config/commit), logs/unit_tests.txt. Figures: mass/alpha ankle necessary-pass boundaries and failure modes by segment; label unsupported, boundary and diagnostic only.

## 5. Acceptance
- Original baseline 12 E07 rows reproduce within 0.01 Nm; alpha critical and equality checks within 1e-8 in analytic tests; alpha=0 rescue S1 exceeds 120; Q=0/D=0 handled; negative alpha disallowed.
- Unit test: opposite joint signs not cancel before work split; zero basis violation; cap conflicts; synthetic feasible/infeasible/unsupported cases; single-joint threshold, no bilateral torque sum.
- LP results agree with safe_interval existence (within 1e-7 Nm numeric tolerance) where active data supported; record solver failures unknown.
- No changes to frozen output or core equations; run python -m unittest discover -s tests -v and python reproduce.py --check; report pass/skip separately, original-data dependencies.
- No claim of complete safe task from ankle-only pass. If results remain infeasible, retain; if model evidence missing, keep uncertainty. Submit code + results and commit SHA for modeling review before M02/M03.

## 6. Paper-ready conclusion (conditional)
Under fixed reference kinematics and the original hip or hip–knee layouts, the unassisted ankle imposes a necessary feasibility bound. The tourist bound is sensitive to the assumed load coefficient, whereas the rescue bound is already violated by the mass-scaled unloaded reference at the first segment. This distinguishes model-based infeasibility from a measured injury risk and motivates independent verification of load/speed effects before changing actuator layout.
