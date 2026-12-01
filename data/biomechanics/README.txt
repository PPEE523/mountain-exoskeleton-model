关节生物力学数据处理交付说明
==========================

本目录处理 Camargo 等（2021）官方第 2 版原始数据，下载入口和 DOI 见 sources.csv。
研究原始数据许可为 CC BY 4.0：https://creativecommons.org/licenses/by/4.0/
使用本项目输出时应引用原始论文、相应数据分包，并说明本项目做过的处理。

直接获取处理好的数据：
https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1
从该 Release 下载 biomechanics-data-v1.tar.gz 和 .sha256 校验文件，在仓库根目录解压。
数据包包含 normalized_strides.npz、stride_qc.csv、subject_profiles.csv、汇总表和图。
包内 bundle_manifest.json 记录各文件 SHA256；GitHub 主分支提供处理代码及小型结果文件。
下面的下载命令用于从官方原始数据完整重算。

一、获取和复现

在仓库根目录运行：
  .venv/bin/python -m pip install -r requirements-data.txt
  .venv/bin/python scripts/run_data_pipeline.py --download

该命令完成下载、校验、处理、汇总、交付说明和原论文表复现检查。
已有完整数据时省略 --download。下面是分步命令：
  .venv/bin/python scripts/camargo_download.py --archive Subjects_Part1_AB06-AB14.zip --subjects all --fetch
  .venv/bin/python scripts/camargo_download.py --dataset k9kvm5tn3f --archive Subjects_Part2_AB15-AB24.zip --subjects all --fetch
  .venv/bin/python scripts/camargo_download.py --dataset jj3r5f9pnf --archive Subjects_Part3_AB25-AB30.zip --subjects all --fetch
  .venv/bin/python scripts/preprocess_biomechanics.py
  .venv/bin/python scripts/analyze_biomechanics.py
  .venv/bin/python scripts/audit_biomechanics.py
  .venv/bin/python -m unittest discover -s tests -v

Windows 使用 .venv\Scripts\python 替换 .venv/bin/python。
只做小规模试跑时，在下载和预处理命令中使用 --subjects AB06。
已存在且 CRC32 相符的文件会复用。下载按压缩包中的文件范围取数据；
每个提取文件由 ZIP CRC32 验证，并记录本地 SHA256。未声称验证整个压缩包的 SHA256。

二、数据范围和单位

选择 ramp、stair、treadmill 三类试验中的 id、ik、jp、gcLeft、gcRight、conditions。
id 是 OpenSim 逆动力学净关节力矩；ik 是角度；jp 是原作者估计的关节功率。
这次处理直接使用原作者已计算的动力学结果，没有从标记点重新做逆动力学。
原始时序的 Header 单位为秒，不能按文件行号对齐。
原始 id 为 N·m，原作者 STRIDES.m 也在分步后除以 subjectMass。
原始 ik 为角度，jp 为 W。输出分别转换为 N·m/kg、rad 和 W/kg。
角速度在原始秒时间轴上用数值微分得到，再做相位归一化；输出为 rad/s。
conditions 中 stairHeight 是英寸：4、5、6、7 对应 0.1016、0.1270、0.1524、0.1778 米。
左右腿分别使用自己的 HeelStrike 百分相位下降处划分完整周期，统一为 101 个相位点。
输出正方向统一为髋屈曲、膝屈曲、踝背屈；膝角和膝力矩同步乘 -1。
正负方向变换保留功率的符号和绝对峰值，未把力矩全部取绝对值。

三、质量处理

assumptions.json 是当前质量控制和假设的来源，预处理程序读取其中阈值。
默认保留周期时长 0.4～3 秒、主活动标签占比至少 90%、有效力矩覆盖至少 95%、
最长连续缺失不超过 0.03 秒的关节周期。跑台周期另排除速度变化大于 0.01 m/s 的阶段。
这些是本项目的处理规则，需要在论文方法中说明，并非原始研究的统一筛选标准。
缺失区域保留 NaN，不跨越缺失区插值，不补齐未测到的峰值。
拒收原因和拒收周期仍保存在 stride_qc.csv。
observed_peak_abs_Nm 是观测到的峰值；对不完整周期，它只是已观察部分的峰值。

用原始力矩乘角速度近似复算功率，并与原始 jp 比较。
相对 RMSE 超过 0.5 时标记 power_identity_warning；超过 5 N·m/kg 的力矩标记 moment_review_flag。
这两个标记是供复核的诊断，不自动删除记录，也不是生理或安全阈值。
功率复核会受到数值求导和原作者滤波方法影响，不能直接把每次不一致都判为原数据错误。
原始功率和复算功率分别保存；用于后续模型前应检查标记记录。

四、输出和字段

results/biomechanics/subjects.csv：原始 22 名受试者的体重、年龄、身高和性别。
results/biomechanics/stride_qc.csv：逐关节、逐步态的峰值、条件、覆盖率、接收状态和复核标记。
data/biomechanics/processed/normalized_strides.npz：所有接收周期的力矩、角度、角速度、原始/复算功率。
NPZ 中的 stride_id 与 joint 一起关联 stride_qc.csv 的同名字段，可取回试验条件和质量标记。
results/biomechanics/subject_profiles.csv：每名受试者在各条件下的平均周期。
results/biomechanics/group_profiles.csv：先在受试者内平均，再对受试者等权平均。
其中 SD 是受试者平均曲线之间的描述性标准差，不是置信区间。
每个相位保留有效受试者数；少量边缘缺失可能使有效人数随相位变化。
results/biomechanics/condition_summary.csv：各条件的样本量、筛选数量及峰值分位数。
peak_* 列汇总步态周期；participant_peak_median_* 列汇总每人周期峰值的中位数。
两者都是描述性统计，不是置信区间或真实伤害概率。
results/biomechanics/participant_peak_summary.csv：每名受试者的周期峰值均值、中位数和最大观测值。
results/biomechanics/validation_loso.csv：留一受试者预测；使用其余受试者相同条件下的平均曲线。
该检验只评价未负重数据中人群平均曲线的泛化误差，不验证救援负重修正。
results/biomechanics/route_data_coverage.csv：现有 S1/S2/S3 各段与实测条件的对应关系。
results/biomechanics/figures/：坡道上行和台阶上行的 PDF/PNG 曲线。
results/biomechanics/processing_report.json：本次实际处理数量和排除原因。
results/biomechanics/audit_report.json：原文件校验和原始文件覆盖情况。

activity 为 rampascent/rampdescent 时，condition_value 单位为度；
为 stairascent/stairdescent 时单位为米；为 treadmill 时单位为 m/s。
拟合或划分训练测试集应使用 subject 字段，不要随机拆分同一人的相邻周期。

五、交给建模队员的接口和假设

scripts/joint_reference.py 提供各实测条件之间的线性插值，返回 101 个相位的 N·m。
超出实测条件时直接报错；route_data_coverage.csv 已标记哪些路段需要外推。
对 5° 对 5.2°、18 cm 对 17.78 cm 这类小差别，可显式开启
allow_boundary_approximation=True，按 assumptions.json 中的 0.25°、3 mm
假设容差取边界条件。该近似也记录在路线覆盖表中；较大的范围外差异仍报错。
台阶按高度匹配不代表踏面长度、坡度和速度均匹配。跑台速度实验也不能直接
当成同速度坡道实验。

负重修正采用可调整的基线假设：
  tau_loaded(phi) = q_reference(phi) * (M + alpha * L)
其中 q_reference 单位 N·m/kg，M 为体重，L 为额外负重。
alpha=1 是简单的总质量比例修正，0.5～1.5 只是探索性敏感性范围。
Huang & Kuo (2014) 的平地试验支持负重增加机械需求，Sturdy 等 (2025) 显示
坡度与负重存在关节特异的交互；它们没有直接标定本项目各关节统一的 alpha。
因此上述公式是一项透明的近似假设，不能当成救援人员实测或已验证模型。
把外骨骼本体、电池视为背包集中负重还额外忽略了质量分布效应。

人体需求力矩与外骨骼助力后的净人体力矩是后续建模阶段的两件事。
本交付不从总平均助力功率反推各关节瞬时助力，也不将 30 N·m 同时分配给三个关节。
120 N·m 来自题目；这里提供数据基础，未由数据反推这个阈值。

六、已解决和后续判断

已实现公开入口获取、无需 MATLAB 的原始 table 解析、逐文件校验、单位和方向统一、
双侧步态分割、缺失处理、受试者等权汇总、留人验证和路线覆盖检查。
负重近似已有文献依据和明确可调整接口。
超范围地形、额外负重、疲劳和助力后的行为变化仍属于模型假设或后续验证范围。
交付给队友时以 processing_report.json、audit_report.json 的实际数量为准。
