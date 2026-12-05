"""Generate a short Chinese handoff note from the actual processing reports."""
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/biomechanics"


def main():
    processing = json.loads((RESULTS / "processing_report.json").read_text(encoding="utf-8"))
    audit = json.loads((RESULTS / "audit_report.json").read_text(encoding="utf-8"))
    validation = []
    holdout = RESULTS / "validation_loso.csv"
    if holdout.is_file():
        with holdout.open(encoding="utf-8", newline="") as f:
            validation = list(csv.DictReader(f))
    with (RESULTS / "route_data_coverage.csv").open(encoding="utf-8", newline="") as f:
        coverage = list(csv.DictReader(f))
    modes = Counter(row["practical_mapping"] for row in coverage)
    lines = [
        "关节生物力学数据交付摘要", "",
        "数据：Camargo 等（2021）官方第 2 版原始数据的坡道、台阶、跑台试验。",
        "论文 DOI：https://doi.org/10.1016/j.jbiomech.2021.110320",
        "许可：CC BY 4.0；保留原始研究及分包 DOI 的引用。", "",
        f"实际下载：{audit['selected_files_local']:,} 个原始 MAT 文件，约 {audit['total_selected_bytes']/1e9:.2f} GB。",
        f"校验：缺失 {audit['missing_count']} 个，CRC32/长度不符 {audit['mismatched_count']} 个。",
        f"实际处理：{len(processing['subjects_processed'])} 名受试者，{processing['trials_found']:,} 个试验，解析失败 {processing['trial_errors']} 个。",
        f"质量筛选后：{processing['accepted_unique_strides']:,} 个双侧步态周期，{processing['accepted_joint_strides']:,} 条关节周期。",
        "一个步态周期有髋、膝、踝三个关节记录，不能把关节记录数当成独立步态数或受试者数。", "",
        "已完成：官方原始文件获取和校验、MATLAB table 读取、双侧周期分割、单位和方向统一、",
        "缺失区保留、质量标记、受试者内汇总、人群等权平均、按人留出验证、曲线和路线覆盖检查。", "",
        f"附加复核标记：{processing['power_identity_warnings_accepted']:,} 条接收关节周期的原始功率与力矩×角速度一致性较差，",
        f"{processing['moment_review_flags_accepted']:,} 条接收关节周期超过 5 N·m/kg 的人工复核提示值。",
        "标记不等于确定错误；原值和复算值分别保存。下游使用功率时需关注这些记录。", "",
        "留一受试者检验（同一条件下用其他人的平均曲线预测留出者，误差单位 N·m/kg）："]
    for activity, name in (("rampascent", "坡道上行"), ("stairascent", "台阶上行"), ("treadmill", "跑台")):
        rows = [r for r in validation if r["activity"] == activity]
        if rows:
            rmse = [float(r["rmse_Nm_kg"]) for r in rows]
            lines.append(f"  {name}：{len(rows)} 个受试者-条件-关节验证记录，RMSE 中位数 {np.median(rmse):.4f}。")
    if not validation:
        lines.append("  当前数据范围没有可计算的留一受试者比较。")
    lines += ["该检验不等于负重、疲劳或穿戴外骨骼条件下的验证。", "",
        "对现有三条路线的几何对应："]
    labels = {"measured_condition": "对应实测条件", "interpolation_supported": "位于可插值范围",
              "optional_nearest_boundary_approximation": "可按已记录的小差别近似取边界条件",
              "above_measured_range": "高于实测范围且超过近似容差",
              "below_measured_range": "低于实测范围且超过近似容差"}
    for key, count in modes.items():
        lines.append(f"  {labels.get(key,key)}：{count} 个路段。")
    lines += ["台阶这里只核对高度，不代表踏面、速度、坡度同时匹配。", "",
        "负重基线假设已提供接口：tau=q*(M+alpha*L)，alpha 基线 1，探索范围 0.5～1.5。",
        "该系数未用负重实测数据标定，范围不是统计置信区间。依据和局限见 assumptions.json。",
        "未从总功率推定外骨骼对各关节的瞬时助力；接入风险和优化前需要指定关节及相位分配。", "",
        "交付给队友：group_profiles.csv、participant_peak_summary.csv、condition_summary.csv、validation_loso.csv、route_data_coverage.csv，",
        "以及 data/biomechanics/processed/normalized_strides.npz、原始来源、处理脚本和 PDF 图。",
        "复现命令、字段、质量阈值见 data/biomechanics/README.txt。",
        "GitHub 主分支包含代码、说明、汇总表和图；逐步态数组、完整质量记录及受试者曲线在 Release 数据包中。",
        "下载：https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/biomechanics-data-v1",
        "在仓库根目录解压 biomechanics-data-v1.tar.gz 即可恢复上述完整处理数据。",
        "原有七张论文结果表使用 python -m experiments.historical_tables --check 独立核验。", ""]
    target = RESULTS / "数据交付说明.txt"
    target.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
