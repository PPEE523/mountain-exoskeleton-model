# M02 复现说明

在仓库根目录运行。交付环境为 Python 3.13.9、NumPy 2.3.5、SciPy 1.16.3。安装仓库的 `requirements.txt`，并使用与 M01 相同的 Matplotlib 3.10.6 和 requests 2.32.5。

## 准备数据

1. 从 [项目生物力学 Release](https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1) 下载 `biomechanics-data-v1.tar.gz`。先核对 SHA-256 为 `bf758e9c8ada95f97b1dbbb290f318225f7564584c6c4a31078e444071251278`，再提取下列四个文件到同一个缓存目录，保持包内相对路径。
   - `results/biomechanics/subject_profiles.csv`
   - `results/biomechanics/stride_qc.csv`
   - `data/biomechanics/processed/normalized_strides.npz`
   - `data/biomechanics/processed/bundle_manifest.json`
2. 下载原始坡道 IK 和 conditions 文件，范围由 Release 步态质控表中接受的 `rampascent` 行确定。下方 PowerShell 片段从三份 Camargo v2 ZIP 抽取准确的成员，复用已通过 CRC32 校验的本地文件。下载在缓存目录进行，预计需约 650 MB。实验入口另逐文件对照冻结版的 SHA-256 和原始坡道倾角。
3. M02 使用随仓库提供的 [M01 外部峰值摘录](../m01/sources/rsos2018_moment_peaks.csv)。若需要复现历史测试中两个依赖原始文件的测试，沿用 [M01 复现说明](../m01/README.md) 的 `SubjectInfo.mat` 和 AB06 原始台阶条件准备步骤。

```powershell
$env:M02_CACHE = Join-Path $env:TEMP 'mountain-exoskeleton-m02'
# 此处假定 Release 的四个文件已经按相对路径解出到 $env:M02_CACHE。
@'
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
from experiments.m02_speed_evidence import raw_member
from scripts import camargo_download as source

cache = Path(os.environ["M02_CACHE"])
with (cache / "results/biomechanics/stride_qc.csv").open(encoding="utf-8", newline="") as f:
    wanted = {raw_member(row["stride_id"], sensor)
              for row in csv.DictReader(f)
              if row["activity"] == "rampascent" and row["accepted"] == "True"
              for sensor in ("ik", "conditions")}
archives = [next(f for f in source.metadata(dataset) if f["filename"].startswith(prefix))
            for dataset, prefix in (("fcgm3chfff", "Subjects_Part1"),
                                    ("k9kvm5tn3f", "Subjects_Part2"),
                                    ("jj3r5f9pnf", "Subjects_Part3"))]
source.DATA = cache / "download"
(source.DATA / "metadata").mkdir(exist_ok=True, parents=True)

def fetch(file):
    with source.archive(file) as archive:
        members = sorted(wanted.intersection(archive.namelist()))
    source.fetch_batch(file, members, cache / "raw_ik")
    return len(members)

with ThreadPoolExecutor(max_workers=3) as pool:
    counts = list(pool.map(fetch, archives))
assert sum(counts) == len(wanted)
'@ | python -
```

## 运行

```powershell
python -m unittest discover -s tests -v
python reproduce.py --check
$subjects = Join-Path $env:M02_CACHE 'results/biomechanics/subject_profiles.csv'
python experiments/m02_reference_speed.py --cache $env:M02_CACHE --subject-profiles $subjects
```

有历史交付的本地环境也可使用默认的 `results/biomechanics/subject_profiles.csv`。缺少 Release 或原始坡道数据时，速度表保留缺失状态，相关速度系数和预测误差留空。M02 只写入 `results/m02/`。P0 的历史实验复算在内存中完成，且逐字段核对 M01 的六张计算表。报告及测试记录由交付保留。生成后的散列清单以 LF 文本为口径，原始 MAT 和 NPZ 按实际字节校验。原始 MAT 的成员路径、归档和逐文件 SHA-256 另见 [原始文件回执](raw_IK_receipt.csv)。

## 阅读结果

| 数据 | 行粒度和状态 |
|---|---|
| [覆盖](coverage_policy_comparison.csv)、[锚点审计](endpoint_anchor_audit.csv) | 每条路线、段及锚点字段。P1 的 `periodic_closure_assumed` 标记周期假设，原来可用的段保留逐节点不变 |
| [遮蔽](endpoint_masking_validation.csv)、[受试者](subject_completeness.csv) | 原来完整的三关节曲线，或按条件、关节、情景和相位分辨率汇总的完整样本数。每个分辨率报告相同的共同完整组和独立的可用人数 |
| [外部倍率](speed_peak_sensitivity.csv)、[配对步态](paired_stride_audit.csv)、[速度支持](speed_support.csv) | 外部组均值与 SD，原始时标、沿坡位移、横向摆动、角速度重算，受试者内速度范围及坡度内重叠。相位范围列区分 0–99% 全周期与 0–97% 已观测区间 |
| [速度验证](speed_model_validation.csv)、[汇总](speed_model_validation_summary.csv)、[状态](speed_model_status.json) | 每位被留出的受试者、坡度、关节及覆盖。误差比较只使用两个模型对同一批受试者在重叠域内的可比较样本。0–97% 的峰值误差指该区间的观测峰 |
| [负重稳健约束](robust_load_bounds.csv) | 逐段、P0/P1、用户、模式、电池和布局。固定幅值和所有角点各自调节的可行性分列。空白表示对应量未知或不存在 |
| [定向动力学](targeted_dynamic.csv)、[轨迹](targeted_trajectory.csv) | `case` 对应一次仿真，仿真首段序号为 0，报告 `stop_segment` 从 1 开始。完整任务可比条件成立时才填写对照节省量，以对照减主动的 Wh 给出 |
| [报告](M02_report.md)、[摘要](M02_summary.json)、[散列清单](M02_manifest.json)、[日志](logs/) | 模型范围、数据问题、运行环境、回归及冻结文件核对 |
