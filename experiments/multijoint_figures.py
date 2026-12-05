"""Static scientific figures from M03 tables; never reruns experiments."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results/validation/multijoint"
FIG = OUT/"figures"
LAYOUTS = ("hip", "hip_knee", "hip_ankle", "hip_knee_ankle")
NAMES = ("Hip", "Hip-knee", "Hip-ankle", "Hip-knee-ankle")
COLORS = {"feasible": "#248873", "infeasible": "#d67558", "excluded_peak_fail": "#874040",
          "excluded_power_fail": "#de9e36", "unknown_reference": "#a7a7a7", "unknown": "#a7a7a7"}


def read(name):
    return list(csv.DictReader((OUT/(name+".csv")).open()))


def f(row, key):
    return float(row[key]) if row.get(key) not in (None, "") else np.nan


def save(fig, name, pdf):
    fig.savefig(FIG/(name+".png"), dpi=300, bbox_inches="tight")
    fig.savefig(FIG/(name+".pdf"), bbox_inches="tight")
    fig.savefig(FIG/(name+".svg"), bbox_inches="tight")
    svg = FIG/(name+".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n", encoding="utf-8")
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def main():
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    hardware, lp = read("hardware_bounds"), read("layout_lp")
    routes, dynamic = read("feasibility_frontier"), read("targeted_dynamic")
    with PdfPages(FIG/"multijoint_all_figures.pdf") as pdf:
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), layout="constrained")
        for ax, user in zip(axes, "TR"):
            for a, style in ((1., "-"), (1.5, "--")):
                rows = sorted([r for r in hardware if r["policy"] == "P0" and r["user"] == user
                    and r["route"] == "S1" and r["segment"] == "1" and r["layout"] == "hip_ankle"
                    and f(r, "battery_mass_kg") == 1. and f(r, "ankle_cap_per_side_Nm") == 54.
                    and f(r, "alpha_payload") == a and f(r, "alpha_equipment") == a],
                    key=lambda r: f(r, "incremental_bilateral_hardware_kg"))
                ax.plot([f(r, "incremental_bilateral_hardware_kg") for r in rows],
                        [f(r, "ankle_required_peak_Nm") for r in rows], style, marker="o",
                        label=f"Load coefficients {a:g}")
            for cap, color in ((30, "#999"), (54, "#248873"), (75, "#de9e36"), (90, "#b84a4a")):
                ax.axhline(cap, color=color, alpha=.65, linewidth=.9)
                ax.text(3.65, cap, str(cap), va="center", fontsize=8, color=color)
            ax.set(title=f"{'Tourist' if user == 'T' else 'Rescue'}: S1 first segment (boundary)",
                   xlabel="Assumed bilateral incremental mass (kg)", ylabel="Necessary ankle peak torque per side (Nm)")
            ax.legend(fontsize=8)
        fig.suptitle("M03.1  Hardware requirement bound: not a device specification")
        save(fig, "multijoint_01_hardware_requirements", pdf)

        fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
        for ax, (user, scenario) in zip(axes.flat, ((u, s) for u in "TR" for s in ("alpha1", "robust_load"))):
            totals = []
            for layout in LAYOUTS:
                totals.append(Counter(r["status"] for r in routes if r["policy"] == "P0" and r["user"] == user
                    and r["scenario"] == scenario and r["layout"] == layout and r["template"] == "positive"))
            bottom = np.zeros(4)
            for state, color in (("static_pass", "#248873"), ("fail", "#b84a4a"), ("unknown", "#a7a7a7")):
                values = np.array([x[state] for x in totals])
                ax.bar(NAMES, values, bottom=bottom, label=state.replace("_", " "), color=color)
                bottom += values
            ax.set(title=f"{user}: {scenario} / zero nominal phase", ylabel="Route-design records")
            ax.tick_params(axis="x", rotation=20)
            ax.legend(fontsize=8)
        fig.suptitle("M03.2  Original total power cap; positive-work templates; P0")
        save(fig, "multijoint_02_route_feasibility", pdf)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        for ax, user in zip(axes, "TR"):
            for kind, marker in (("positive", "o"), ("signed", "s")):
                rows = [r for r in routes if r["policy"] == "P0" and r["user"] == user and r["route"] == "S1"
                        and r["scenario"] == "alpha1" and r["template"] == kind and r["status"] == "static_pass"]
                if rows:
                    ax.scatter([f(r, "battery_mass_kg")+f(r, "incremental_bilateral_hardware_kg") for r in rows],
                               [f(r, "ankle_cap_per_side_Nm") for r in rows], marker=marker, label=kind, alpha=.6,
                               color="#248873" if kind == "positive" else "#d58435")
            if not ax.collections:
                ax.text(.5, .5, "No full-route static survivor\nin declared grid", ha="center", va="center",
                        transform=ax.transAxes)
            else:
                ax.legend()
            ax.set(title=f"{user} / S1 / nominal load", xlabel="Battery + incremental hardware mass (kg)",
                   ylabel="Assumed ankle peak capability per side (Nm)")
        fig.suptitle("M03.3  Finite static design screen; includes ideal zero-mass increments")
        save(fig, "multijoint_03_static_design_screen", pdf)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        statuses = ("feasible", "infeasible", "excluded_peak_fail", "excluded_power_fail", "unknown_reference", "unknown")
        for ax, user in zip(axes, "TR"):
            counters = [Counter(r["status"] for r in lp if r["policy"] == "P0" and r["user"] == user
                               and r["scenario"] == "alpha1" and r["template"] == kind) for kind in ("positive", "signed")]
            bottom = np.zeros(2)
            for state in statuses:
                values = np.array([c[state] for c in counters])
                if values.sum():
                    ax.bar(("Positive-work", "Full signed"), values, bottom=bottom,
                           color=COLORS[state], label=state.replace("excluded_", "screen: ").replace("_", " "))
                    bottom += values
            ax.set(title=f"{user}: all segments, nominal load", ylabel="Segment-design records")
            ax.legend(fontsize=7)
        fig.suptitle("M03.4  Ideal screens and fixed-template LPs; shared original power cap")
        save(fig, "multijoint_04_failure_layers", pdf)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        for ax, user in zip(axes, "TR"):
            data = [r for r in dynamic if r["user"] == user and r["selection"] == "static_survivor"]
            if data:
                categories = sorted({r["event"] for r in data})
                for i, event in enumerate(categories):
                    vals = [f(r, "distance") for r in data if r["event"] == event]
                    ax.scatter(np.full(len(vals), i)+np.linspace(-.18, .18, len(vals)), vals, s=12, alpha=.45)
                ax.set_xticks(range(len(categories)), categories, rotation=30, ha="right")
                ax.axhline(3000, color="#999", linestyle="--", linewidth=.8)
            else:
                ax.text(.5, .5, "No selected full-route candidate", ha="center", va="center", transform=ax.transAxes)
            ax.set(title=f"{user}: new candidates + timing stress", ylabel="Executed distance (m)")
        fig.suptitle("M03.5  Conditional dynamic runs; no energy lookahead; early rejection retained")
        save(fig, "multijoint_05_dynamic_stops", pdf)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        for ax, control in zip(axes, ("N", "P_diagnostic")):
            for user, color in (("T", "#248873"), ("R", "#446caa")):
                rows = [r for r in dynamic if r["user"] == user and r["selection"] == "static_survivor"
                        and r.get(f"{control}_matched_full_task") == "True"]
                if rows:
                    ax.scatter([f(r, "incremental_bilateral_hardware_kg") for r in rows],
                               [f(r, f"{control}_minus_active_net_Wh") for r in rows],
                               s=15, alpha=.45, color=color, label=user)
            ax.axhline(0, color="#999", linestyle="--")
            if ax.collections:
                ax.legend()
            else:
                ax.text(.5, .5, "No matched completed-task comparison", ha="center", transform=ax.transAxes)
            ax.set(title=f"{'No device' if control == 'N' else 'Passive metabolic counterfactual'} minus active",
                   xlabel="Assumed incremental hardware mass (kg)", ylabel="Net human energy saved (Wh)")
        fig.suptitle("M03.6  Matched completed tasks; passive counterfactual does not enforce joint safety")
        save(fig, "multijoint_06_matched_benefits", pdf)

    # Standalone captions include all labels needed when figures leave the repo.
    (FIG/"图表说明.txt").write_text("""M03 图件说明（PNG 300 dpi、PDF、SVG）
1 硬件需求：S1 首段边界近似；理论最少踝力矩；各额定线仅为独立假设情景。
2 路线可行性：P0、正功模板、名义相位零、原共享功率。静态通过不是动态完成。
3 有限设计筛查：只显示完整静态通过；含零新增质量的理想下界，不能作设备推荐。
4 失败分层：先用理想逐相位必要条件排除，再求固定模板 LP；没有把排除计作 ODE。
5 条件动态：仅显示新增候选；M02 的负重系数 .5 参照另存表格。相位应力在执行前拒绝；无电量前瞻。
6 匹配收益：只比较主动与对照均完成同一路线的记录；负值表示相对对照更费力。
  仅显示新增候选，M02 参照另存表格。
  右图被动佩戴为只计算代谢的诊断反事实，未执行关节安全限制，不能解释为可安全执行的对照。
所有新增硬件重量/额定组合均为假设，54 Nm 是论文原型的峰值参考，75/90 Nm 是需求应力。
原型不是本设计新增模块的物料清单；不外推论文节能百分比。无临床或真实部署验证。
""", encoding="utf-8")
    print("Six M03 figures exported as PNG/PDF/SVG plus combined PDF")
    from PIL import Image, ImageDraw
    sheet = Image.new("RGB", (1800, 1500), "white")
    for i, path in enumerate(sorted(FIG.glob("multijoint_0*.png"))):
        panel = Image.open(path).convert("RGB")
        panel.thumbnail((890, 465))
        sheet.paste(panel, ((i % 2)*900+(900-panel.width)//2, (i // 2)*500+25))
        ImageDraw.Draw(sheet).text(((i % 2)*900+10, (i // 2)*500+5), path.stem, fill="black")
    sheet.save(FIG/"multijoint_contact_sheet.png")


if __name__ == "__main__":
    main()
