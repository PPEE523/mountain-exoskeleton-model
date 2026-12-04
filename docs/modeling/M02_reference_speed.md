# M02 — 参考步态修复、速度效应识别与条件可行性
基准：V2.0 c602cd5；M01 任务 b7330b0；M01 实验 e29ac046。状态：建模验收及下一轮任务，不是已标定的 V2.1。以 work/m01-joint-feasibility 为基础新建 work/m02-reference-speed；先保留 M01 原始输出，未经审核不修改 main 核心模型。

## M01 验收
报告与日志记录 45 项测试通过，历史七表复算，12 证书零偏差；32,928 个 LP 解与区间一致，3,528 个未知。576 个路线配置 26 necessary_pass、498 fail、52 unknown。26 全是 T/S1：6 N、4 P、16 C/D；其中主动 12 个 alpha=0 机制反事实，4 个 alpha=.5（1 kg、C/D、hip/hip_knee）。不存在 alpha=1 的新可行主动方案。必要通过仅为各段固定参考相位/初始状态筛查，非动态到达、非实际安全概率。M01 新增代码与数据未改变 V2.0 方程。依据 results/m01/M01_report.md、M01_summary.json、M01_route_status.csv。

## M02.1 周期闭合与覆盖
已知 31 段：18 完整范围内、10 边界、2 missing_phase（S2/S3 第8段）、1 unsupported（S3 第10段21.779° >18°）。现有 API 检查101点，返回前100点。周期模型定义 phi∈[0,1)，周期端点不是独立测量。候选政策 P0=严格旧口径；P1=仅在所有 0..99 结点的 q 与 omega 均有限、缺失严格限于 100% 端点时，对缺失项采用 q(1)=q(0)、omega(1)=omega(0) 周期延拓，已测端点保持并报告 0/100 差异。不要填补内部缺测、不要更改原数据；标签 periodic_closure_assumed，记录锚点、关节、字段、缺失掩码。对完整样本用遮蔽末点检验闭合误差与峰值/功率/安全区间变化。个体相位加密时固定共同受试者集，另报可用人数变化；不可把换样本当分辨率效应。P1 仍属假设，不使未测相位成为实测。S3超范围严禁自动裁剪或外推；独立数据或明确替代路线作为独立情景，不能冒充原路线。

## M02.2 速度证据与峰值模型
Montgomery & Grabowski 2018 (doi:10.1098/rsos.180550) 的 +6° 踝峰值 1.52,1.73,1.90 Nm/kg at 1,1.25,1.5 m/s。速度对照倍率 1.52/1.73=0.8786；1.52/1.90=0.8。后者也大于救援 S1/S2 所需 0.7157，但仅为外部未负重同坡度峰值对照；Camargo 的参考速度未知，不能将这两倍率直接用作救援安全结论。
用每个坡度、每个有符号峰值类型分别保留 Q_ext(v,g)；仅在支持域 v=[1,1.5], g=[-9,9]° 做逐段线性或双线性插值。记录原始符号、SD、来源，核查膝伸展符号，不假定 105 条均独立。Q_ext>0 的绝对峰值比 r_j(v,v0,g)=|Q_ext(v,g)|/|Q_ext(v0,g)|；近零或不同峰类型禁止取比，直接比较有符号值。v0 未知时仅给条件网格 v0∈{1,1.25,1.5} 与 v∈{1,1.25,1.5}，不把它当 Camargo 真值。幅值比只用于峰值敏感性，不输入全周期功率、相位安全或动态 ODE。组均值 SD 不是配对差 SD，不可从缺失协方差构造精确比值CI。若需保守探索，可单列 mean±SD 情景（不是置信区间）。
完整 Camargo 原始坡道步态：在同一 stride、同一侧、同一时标配对 q/omega、坡度、沿坡速度。速度=位移向坡向单位向量投影/stride duration；核对坐标、方向、单位、过渡、横向运动、异常点；与时间步长和实际路径对照。先统计受试者×坡度×速度支持及重叠，若缺乏坡度内速度变化则速度系数不可识别。允许用受试者内中心化 v 和坡度固定效应做候选峰值/相位回归，例如 q_ij(g,v,phi)=mu_j(g,phi)+b_j(g,phi)(v-v_ref(g))+u_ij(phi)+error，只有存在支持和留一受试者检验才拟合；v_ref(g)取对应训练组可验证速度中心，不凭假设设为1.25。使用相位周期基函数或相位节点加正则化；不得用同人其他stride泄漏到测试。若没有角速度配对，不能计算速度修正机械功。比较 geometry-only 基准与 speed-aware 模型的 LOSO MAE/RMSE、峰值误差及分层覆盖；另报告留出工况。若无法识别就明确返回 unknown，不强行拟合。

## M02.3 负重与个体不确定性
候选需求 d_j(phi)=q_j(g,h,v,phi)[M+alpha_L,j L+alpha_e,j mdevice]；当 q=q_legacy、alpha_L=alpha_e=alpha 恢复原式。Sturdy 2025 仅摘要，定量未得；不把 .5 当已校准值。用 [0.5,1.5] 假设范围作区间诊断，逐段给最佳/最坏残余；若要求对所有 alpha 满足约束，固定幅值下 d 对 alpha 仿射，矩形角点足以检查凸绝对值约束，分别说明是否同一 A 对所有 alpha 可行，勿将各情景可调 A 混淆为鲁棒固定 A。不同关节/相位同一物理场景，不能混合任意极值当实际步态。个体样本按人等权，报告完整 n 与缺失，不将 10/16 等经验频率外推伤害率。可追加按受试者 bootstrap（非按stride）描述参考样本不确定性，不把样本不确定性等同于负重迁移误差。

## M02.4 定向动态试算
仅对 T/S1 的 4 个 alpha=.5、m_b=1kg、C/D、hip/hip_knee 条件，及 alpha=1 对照，用原 V2.0 simulate_coupled，safe=True，初始SOC .25/1、reserve .15/0，明确是否 budget=True（非再生）。报告 arrival/fatigue/reserve/torque_infeasible/coverage、距离/高程、实际峰值、疲劳、电耗、总/净代谢以及与匹配 N/P 的收益；若提前停止不宣称节能。加入 alpha 网格 .5,.6,.7,.75,1,1.5，检查安全边际；alpha=0 只作机制对照。不重跑72,000次，不增加执行器，不调120 Nm。通过必要条件未必动态完成。若所有仍失败，报告证据；若有完成也仅条件可行，不批准部署。

## 交付及验收
results/m02/ 下输出 coverage_policy_comparison.csv、endpoint_masking_validation.csv、subject_completeness.csv、speed_peak_sensitivity.csv、speed_support.csv、speed_model_validation.csv（或不可辨识状态JSON）、robust_load_bounds.csv、targeted_dynamic.csv、M02_report.md、M02_summary.json、M02_manifest.json、logs/。新增独立脚本和测试；先运行全部测试与 reproduce.py --check，保持 M01/E07 原结果哈希；需要原始数据、外部数据记录来源与可访问性；缺失不伪造。验证 P0 完全复现 M01；P1 仅端点政策差异且不会填内部缺失；支持域外返回 unknown；速度倍率=1 at v=v0；鲁棒固定幅值与逐情景调节明确分列；动态测试报告匹配任务和安全停止。Codex 完成后提交 SHA，建模手审查再决定 M03 多关节助力及最终整合。