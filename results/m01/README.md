# M01 复现说明

在仓库根目录运行。Python 3.13.9、NumPy 2.3.5、SciPy 1.16.3、Matplotlib 3.10.6 用于交付这次运行。仓库现有实验依赖与参数文件保留原版本。新虚拟环境可用下列命令建立本次环境。

```powershell
python -m pip install -r requirements.txt
python -m pip install matplotlib==3.10.6 requests==2.32.5
```

## 数据

1. 仓库已跟踪的 `group_profiles.csv`、`condition_summary.csv`、`subjects.csv` 和 E07 证书随提交提供。
2. 从 [biomechanics-data-v1 Release](https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1) 获取压缩包，验证 SHA-256 为 `bf758e9c8ada95f97b1dbbb290f318225f7564584c6c4a31078e444071251278`。从包内提取 `results/biomechanics/subject_profiles.csv` 到默认位置，或将提取路径传给 `--subject-profiles`。该 CSV 的 SHA-256 为 `ddef29304266a5610d80ab89522741df42d27ea4b3b4a75e8c74c30111d02328`。只需解出受试者 CSV，亦可解出 `data/biomechanics/processed/bundle_manifest.json` 复核包内单文件散列。
3. 原始文件用于单位、符号、台阶条件和 AB06 进展速度的检查。下列片段使用仓库已有取数器向 Camargo Part 1 v2 获取本次所需的小样本，提取时校验 ZIP 成员 CRC32。若已有完整原始数据，可通过 `--raw` 指定；此时原始检查范围和输出行数会增加。两个旧的原始数据单元测试读取仓库默认位置。
4. D04 [补充表摘录](sources/rsos2018_moment_peaks.csv) 随提交提供，自带原表 DOI、定位和源文件 SHA-256。可通过 [Figshare 补充材料](https://doi.org/10.6084/m9.figshare.c.4200461) 对照 S1 的 Peak Moment 和 S2/S3 的 Peak Flexion/Extension Moment 两列。保留表内原符号、两位小数和 SD，读入程序不对原表做方向统一或换算。

```powershell
@'
from scripts import camargo_download as source

archive = next(item for item in source.metadata("fcgm3chfff")
               if item["filename"] == "Subjects_Part1_AB06-AB14.zip")
source.fetch_support()
base = "AB06/10_09_18"
files = [f"{base}/ramp/{sensor}/ramp_{number}_l_01_01.mat"
         for sensor in ("conditions", "id", "ik", "jp", "gcLeft")
         for number in (1, 2, 3)]
files.extend((f"{base}/stair/conditions/stair_1_l_01_01.mat",
              f"{base}/treadmill/conditions/treadmill_01_01.mat"))
source.fetch_batch(archive, files)
'@ | python -
```

## 运行

```powershell
python experiments/m01_joint_diagnosis.py
python -m unittest discover -s tests -v
python reproduce.py --check
```

入口只将新计算写入 `results/m01/`。缺少 Release 曲线或原始文件时，分别输出受试者统计和原始复核的缺失状态。数据依赖单元测试会在原始文件缺失时跳过。保存在本目录的正式结果使用校验过的受试者 CSV 与上述原始小样本。静态报告、来源摘录和测试日志随提交保留，实验入口按运行时文件生成散列清单。`generation_head` 标识生成结果时的 Git HEAD，新增诊断脚本和测试单独记录 SHA-256。清单的 CSV、JSON、MD、PY、SVG 和 TXT 用 LF 文本计算散列，其余文件按原始字节计算。发布提交由 GitHub 历史定位。

## 字段和文件

| 文件 | 使用方式 |
|---|---|
| [M01_segment_diagnostics.csv](M01_segment_diagnostics.csv) | 段编号从 1 开始。按用户、路线、段、模式、布局、电池质量、α、质量反事实和关节定位。主动诊断的 `nominal_proposal_pass` 是固定入口状态的限幅提议，`amplitude_interval_pass` 是同一物理上界内的幅值存在性。N/P 的命令固定为零 |
| [M01_reference_waveforms.csv](M01_reference_waveforms.csv) | 按路线、段、关节、相位连接。需求为 `effective_mass_kg * q_signed_Nm_kg`，助力为所选幅值乘布局的 `basis_*`，净力矩为需求减助力。N/P 用零基底。状态未知的段没有波形行。投影幅值空项表示不可用 |
| [M01_route_status.csv](M01_route_status.csv) | 各情景中首个确认失败段和首个未知段独立记录。只有所有段有曲线且通过相应检查时才记 `necessary_pass`，边界近似段单独计数 |
| [M01_critical_thresholds.csv](M01_critical_thresholds.csv) · [M01_mass_sensitivity.csv](M01_mass_sensitivity.csv) | 各关节临界 α、精确力矩乘子、质量反事实或双系数结果。临界值的空项需结合 `alpha_domain`、`uniform_s_domain` 或参考状态读取。无正功率的上限列留空，硬件上限仍适用 |
| [M01_subject_peaks.csv](M01_subject_peaks.csv) · [M01_phase_resolution.csv](M01_phase_resolution.csv) · [M01_phase_near_threshold.csv](M01_phase_near_threshold.csv) | 区分完整受试者、全组波形和缺相位样本。近阈值表仅保留 100 节点距阈值不超过 1 N·m 或在加密后变类的有曲线配置关节行 |
| [M01_speed_evidence.csv](M01_speed_evidence.csv) · [M01_condition_support.csv](M01_condition_support.csv) · [M01_raw_unit_checks.csv](M01_raw_unit_checks.csv) | D03/D04 原始复核、条件支持、出版证据及访问限制 |
| [M01_E07_regression.csv](M01_E07_regression.csv) · [M01_summary.json](M01_summary.json) · [M01_manifest.json](M01_manifest.json) | 12 行冻结证书比较、实测覆盖与诊断计数、版本配置及输入输出 SHA-256 |

两张图均提供 PDF、SVG 和 PNG，可从 [报告](M01_report.md) 预览。空值与 0 N·m 有不同含义。涉及模型力矩、功率和质量的数值均保留实验精度，报告表格为展示作了四舍五入。
