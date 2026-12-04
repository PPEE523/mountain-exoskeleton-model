# 山地景区助行外骨骼建模与复现

## V3.0-rc1 决赛研究候选版

[发布报告](docs/final/FINAL_RELEASE_REPORT.md) · [英文论文源码](docs/final/FINAL_PAPER_DRAFT.md) · [英文 PDF](output/pdf/FINAL_PAPER_DRAFT.pdf) · [结果与复算清单](results/final_v3/) · [正式图件](figures/final_v3/)

```bash
python -m pip install -r requirements-final-v3.txt
python -m unittest discover -s tests -v
python reproduce.py --check
python experiments/final_v3.py --stage all --resume
python experiments/v3_finalist_risk.py
python experiments/v3_audit.py
python experiments/v3_report.py
python experiments/v3_paper_pdf.py
```

全量实验以 Python 3.12.4 运行。`MOUNTAIN_V3_OUTPUT` 可将快速检查结果另存，避免覆盖正式表。发布包中的逐试验数据以 `.csv.gz` 保存，复算程序输出等价的未压缩 CSV。历史复算独立存放在 `results/final_v3/legacy_regression/`。个体留一验证需要 [Camargo 处理数据发布包](https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1)，原始数据检查入口见 [数据说明](data/biomechanics/README.txt)。

当前计算支持游客 S1 条件性方案。救援和完整租赁的运营证据门槛仍未达到，维持传统救援和零采购基准。论文与发布候选等待团队学术终审。

## M03 多关节独立助力实验

本分支从 M02 提交 `7c1b3bf` 开始实现 M03；原 V2.0 核心模型、M01/M02 和冻结实验保持原样。新增模块同时计算逐关节力矩、共享双侧功率和硬件质量，结果见 [M03 报告](results/m03/M03_report.md)、[机器摘要](results/m03/M03_summary.json) 与 [图件](results/m03/figures)。新增硬件、负重系数和助力模板均有明确假设范围，静态通过不等于实际设备安全或全程节能。

```bash
python -m pip install -r requirements.txt -r requirements-data.txt
python experiments/m03_multijoint.py --stage all
python experiments/m03_audit.py --numerics
python experiments/m03_figures.py
python -m unittest discover -s tests -v
python reproduce.py --check
python experiments/m03_audit.py
```

可用 `--stage regression/static/sensitivity/dynamic` 分阶段重算；敏感性和动态阶段读取静态阶段表格。M03 求解使用仓库内平均参考曲线即可，原始数据依赖测试仍需先准备数据缓存。求解器在 `experiments/m03_solver.py`，新控制器使用按分钟更新的 L1 幅值投影，无再生、无电量前瞻。原 M02 的电量前瞻仍由未改动的 V2.0 接口单独复核。全过程没有修改 Google 文档。

从 [V2.0 项目整合说明](docs/项目整合_V2.0.md) 查版本、验证和复现入口，从 [统一能量模型](THEORY_ENERGY_MODEL.md) 查正负功、电池和人体代谢定义。V1.0 的模型推导与接口保存在 [中文论文初稿](docs/山地景区助行外骨骼_中文论文初稿.md) 和 [理论验收](docs/理论建模_V1.0_验收.md)。

## 冻结版实验与论文图

基于冻结提交 `0719207` 的实验结果见 [验证与交付说明](EXPERIMENTS_V2.txt)。已完成 72 组、共 72,000 次固定设计风险模拟，保存 E1–E10 的检查、诊断及情景输出，并提供 [12 张主图合并 PDF](figures/paper/All_12_figures.pdf)、[总览](figures/paper/Contact_sheet_12_figures.png)、[PNG/PDF/SVG 原图及中文图注](figures/paper)。

计算检查通过不代表设备已验证可用：当前髋/髋膝布局的安全选型无可行前沿，图 10 保留排除证据及历史对照；图 12 是外部完整服务输入下的条件运营情景。具体适用范围见交付说明和各图图注。

在整合版重算 E1–E10 前，安装 `requirements-data.txt` 并解压数据 Release 以取得 `subject_profiles.csv`。重算输出在 `results/experiments-integrated/`，包含表格、日志、哈希及 `figures/`。

```bash
python experiments/run_all.py --workers 4
```

仅根据该目录内整合版结果表重建图：

```bash
python experiments/run_all.py --figures-only
```

实验配置在 `configs/experiments_v2.json`。如需严格复现已提交的冻结结果，使用 `6315f9b` 对应工作树。原始 MAT 可沿用此前下载缓存，缺少时会跳过两项依赖原始文件的测试与原始工况算术核对。

本仓库对应英文初稿 *When Does Hiking Assistance Pay for Its Weight?*，包含论文表 1–7 的场景输入、数值模型和计算结果。路线为人工构造，结果描述指定参数下的模型行为。关节超限概率仍需实测力矩数据标定。

## 数据交付入口

2026-12-01 已完成 Camargo 官方第 2 版数据处理：22 名受试者、2,467 个试验，筛选保留 41,860 个步态周期、125,580 条关节周期。14,802 个原始 MAT 文件均通过长度和 CRC32 校验。新增数据流程已在 Linux、Python 3.12.4 下运行验证。

- [交付摘要](results/biomechanics/数据交付说明.txt)：完成内容、验证结果、假设和适用范围。
- [平均关节曲线](results/biomechanics/group_profiles.csv)、[每人峰值统计](results/biomechanics/participant_peak_summary.csv)、[条件汇总](results/biomechanics/condition_summary.csv)。
- [留一受试者验证](results/biomechanics/validation_loso.csv)、[路线覆盖](results/biomechanics/route_data_coverage.csv)、[PDF/PNG 图](results/biomechanics/figures)。
- [完整处理数据包及校验文件](https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1)：包含逐步态数组、全部质量记录、受试者曲线，以及汇总表和图。

需要逐步态数据时，从 Release 下载 `biomechanics-data-v1.tar.gz`，在仓库根目录解压：

```bash
tar -xzf biomechanics-data-v1.tar.gz
```

解压后，数组位于 `data/biomechanics/processed/normalized_strides.npz`，完整质量记录和受试者曲线位于 `results/biomechanics/`。下载包的 SHA256 见同一 Release 的 `.sha256` 文件及[资产记录](results/biomechanics/release_assets.json)。原始研究数据的引用、许可、字段及复现方法见[处理说明](data/biomechanics/README.txt)。

仅使用已提交的平均曲线，可直接调用：

```python
from scripts.joint_reference import JointReference

reference = JointReference()
hip_moment_Nm = reference.moment("rampascent", 8.0, "hip", body_mass_kg=65)
```

负重修正、边界近似和质量阈值记录在 [assumptions.json](data/biomechanics/assumptions.json)。该接口返回人体需求力矩参考，外骨骼助力分配需要在后续模型中指定。

## 快速复现

已在 Windows、Python 3.13 下验证。在仓库根目录执行以下命令。使用其他系统时，将虚拟环境解释器路径替换为 `.venv/bin/python`。

```powershell
python -m venv .venv
.\.venv\Scripts\python -m pip install -r requirements.txt
.\.venv\Scripts\python reproduce.py --check
```

`--check` 重新计算并与已提交的七张 CSV 表逐项比较，浮点数输出到小数点后六位。省略该参数会重新生成结果文件。只运行 `python model.py` 可打印附录中的基准工况和电池选择结果。

## 数据与结果

| 论文内容 | 文件 | 输出 |
|---|---|---|
| 表 1–2 | [场景配置](exoskeleton_scenarios.json) | 使用者、路线、子路段、参数来源和运营假设 |
| 表 3 | [坡道功率](results/ramp.csv) | 5° 和 10° 两类使用者的盈亏平衡助力 |
| 表 4 | [基准仿真](results/baseline.csv) | 2 类使用者 × 3 条路线 × 4 种设备模式 |
| 表 5 | [相位误差](results/phase_error.csv) | 3 档相位误差对应的预期额外代谢功率 |
| 表 6 | [全部候选](results/battery_grid.csv) · [选择结果](results/battery_selection.csv) | 两种初始电量下各 56 组电池和控制组合 |
| 表 7 | [运营结果](results/fleet.csv) | 10 档车队规模的容量、服务次数和年度贡献 |
| 延伸分析 | [敏感性结果](results/sensitivity.csv) | 低电量、台阶成本、体能、地形顺序、长路线和等耗电对照 |

T 为游客，R 为救援人员。N、P、C、D 依次表示无设备、穿戴但关闭助力、恒定助力和动态助力。距离及爬升以米计，时间以分钟计。human_Wh 为人体代谢能，used_Wh 为电池消耗。arrival、fatigue、depletion 和 reserve 分别记录到达终点、疲劳达限、电量耗尽和触及运营储备。

## 如何解读

24 个基准工况中有 5 个到达终点，19 个因模型疲劳达限停止。游客在 S1 走完全程时，无设备、穿戴但关闭助力、恒定助力的代谢能依次约为 473.0、519.1 和 495.6 Wh。比较节能效果时，应保持任务完成距离一致。

[模型实现](model.py) 保留论文附录的方程和默认系数；场景 JSON 还包含计划实验和参数范围，修改其中某个假设时应核对模型是否直接读取该字段。[结果生成程序](reproduce.py) 固定了本版比较条件。基准计算采用零台阶附加项和理想相位匹配。车队贡献扣除了电费、设备折旧和维护费，仍需承担人力、场地、回运等开支。

## 公开关节生物力学数据

新增的数据处理流程使用 Camargo 等（2021）官方第 2 版原始数据，支持按文件下载、MATLAB table 解析、双侧步态分割、质量检查、单位统一、受试者等权曲线和留一受试者验证。完整命令、字段和假设见 [数据处理说明](data/biomechanics/README.txt)，来源见 [sources.csv](data/biomechanics/sources.csv)。

```bash
.venv/bin/python -m pip install -r requirements-data.txt
.venv/bin/python scripts/camargo_download.py --archive Subjects_Part1_AB06-AB14.zip --subjects AB06 --fetch
.venv/bin/python scripts/preprocess_biomechanics.py --subjects AB06
.venv/bin/python scripts/analyze_biomechanics.py
.venv/bin/python -m unittest discover -s tests -v
```

原文件和逐步态数组保存在本地 `data/biomechanics/raw/`、`processed/`；汇总表和图在 `results/biomechanics/`。实际数量以生成的处理报告为准。力矩参考接口提供范围内插值及显式的负重近似；未将未负重实验解释为救援实测，未自动推定外骨骼的关节助力分配。原有七张表仍由 `reproduce.py --check` 单独核验。

完整数据使用 `.venv/bin/python scripts/run_data_pipeline.py --download` 获取并处理三个官方分包；本地原始文件齐全后，省略 `--download` 可从校验开始重跑。程序还生成 `results/biomechanics/数据交付说明.txt` 供团队对接。
