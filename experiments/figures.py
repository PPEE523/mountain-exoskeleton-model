"""Rebuild Fig01--Fig12 from recorded experiments; no illustrative numbers."""
import csv
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image, ImageOps

from common import ROOT, OUT, SETTINGS, read, sha256
from model import config

FIGURES = ROOT/"figures/paper"
COLORS = ["#0072B2", "#009E73", "#E69F00", "#D55E00", "#CC79A7", "#777777"]
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9,
    "axes.labelsize":9,"axes.titlesize":10,"legend.fontsize":8,
    "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.7,
    "grid.alpha":.18,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none",
    "savefig.facecolor":"white"})
MANIFEST=[]
BOOK=None


def number(row,key):
    return float(row[key]) if row.get(key) not in (None,"") else float("nan")


def make(rows,cols,title,size=None):
    fig,axes=plt.subplots(rows,cols,figsize=size or (5.1*cols,3.3*rows),squeeze=False,layout="constrained")
    fig.get_layout_engine().set(rect=(0,.045,1,.93))
    fig.suptitle(title,fontsize=13,fontweight="bold",y=.995)
    return fig,axes


def save(fig,number_,slug,caption,files,status="computed"):
    stem=f"Fig{number_:02d}_{slug}" if isinstance(number_,int) else number_+"_"+slug
    fig.text(.015,.012,"Frozen theory 0719207 | scenario inputs and uncertainty assumptions recorded",fontsize=7,color="#555555")
    for suffix in ("png","pdf","svg"):
        target=FIGURES/(stem+"."+suffix)
        fig.savefig(target,dpi=300)
        if suffix=="svg":
            target.write_text("\n".join(line.rstrip() for line in target.read_text().splitlines())+"\n")
    if isinstance(number_,int):BOOK.savefig(fig)
    MANIFEST.append(dict(id=number_,stem=stem,caption_zh=caption,evidence_status=status,
                         inputs=files,base_commit=SETTINGS["base_commit"],
                         input_sha256={file:sha256(ROOT/file) for file in files}))
    plt.close(fig)


def fig01():
    coverage=list(csv.DictReader((ROOT/"results/biomechanics/route_data_coverage.csv").open()))
    lookup={(r["route"],int(r["segment"])-1):r["practical_mapping"] for r in coverage}
    fig,axes=make(3,1,"Constructed routes and biomechanics reference coverage",(10.5,8))
    for ax,(name,route) in zip(axes[:,0],config["routes"].items()):
        s=h=0.
        for index,seg in enumerate(route["segments"]):
            end=s+seg["length_m"]; top=h+seg["length_m"]*np.sin(np.deg2rad(seg["slope_deg"]))
            color=COLORS[0] if seg["terrain"]=="ramp" else COLORS[2]
            ax.plot([s,end],[h,top],color=color,lw=2.3)
            status=lookup[name,index]
            if "approximation" in status:ax.axvspan(s,end,color=COLORS[2],alpha=.12)
            elif status not in ("measured_condition","interpolation_supported"):
                ax.axvspan(s,end,color=COLORS[3],alpha=.17,hatch="///")
            s,h=end,top
        ax.set(title=f"{name}: {h:.1f} m ascent; {100*route['stair_length_fraction']:.0f}% stairs",
               xlabel="Along-path distance (m)",ylabel="Cumulative ascent (m)")
        ax.grid(axis="y")
    axes[0,0].legend(handles=[Line2D([],[],color=COLORS[0],label="Ramp"),
        Line2D([],[],color=COLORS[2],label="Stairs"),Patch(color=COLORS[2],alpha=.2,label="Boundary approximation"),
        Patch(facecolor=COLORS[3],alpha=.2,hatch="///",label="Unsupported")],ncol=4,loc="upper left")
    save(fig,1,"terrain_profiles","三条合成上行路线的真实配置剖面。背景区分边界近似与未覆盖路段；横轴为沿坡距离。",
         ["exoskeleton_scenarios.json","results/biomechanics/route_data_coverage.csv"])


def fig02():
    model=read("E02_model_comparison"); literature=read("E02_assistance_literature")
    observed=list(csv.DictReader((ROOT/"data/literature/minetti_uphill.csv").open()))
    fig,axes=make(1,3,"Metabolic evidence: structural comparison, calibration and external transfer",(14.5,4.6))
    ax=axes[0,0]
    x=[number(r,"slope_deg") for r in model]
    ax.plot(x,[number(r,"pandolf_net_cost_J_kg_m") for r in model],label="Pandolf net, 1 m/s",color=COLORS[0])
    ax.plot(x,[number(r,"minetti_minimum_cost_J_kg_m") for r in model],label="Minetti speed-minimum fit",color=COLORS[1])
    ax.errorbar([np.rad2deg(np.arctan(number(r,"grade_fraction"))) for r in observed],
        [number(r,"walking_cost_J_kg_m") for r in observed],
        yerr=[number(r,"SD_J_kg_m") for r in observed],fmt="o",ms=3,color="#333333",capsize=2,label="Minetti data +/- SD")
    ax.axvspan(np.rad2deg(np.arctan(.45)),30,color="#777777",alpha=.12)
    ax.set(title="(a) Different speed protocols",xlabel="Slope (degrees)",ylabel="Net cost (J/kg/m)")
    ax.legend(fontsize=7);ax.grid(axis="y")
    ax=axes[0,1]; ding=[r for r in literature if r["study"]=="Ding2016"];x=np.arange(4)
    ax.bar(x-.18,[number(r,"metabolic_reduction_W_kg") for r in ding],.36,
        yerr=[number(r,"metabolic_SE_W_kg") for r in ding],capsize=3,label="Observed +/- SE",color=COLORS[0])
    ax.bar(x+.18,[number(r,"predicted_reduction_W_kg") for r in ding],.36,label="beta = 2",color=COLORS[2])
    ax.set(xticks=x,xticklabels=[r["condition"] for r in ding],ylabel="Metabolic reduction (W/kg)",title="(b) Ding: calibration consistency")
    ax.legend();ax.grid(axis="y")
    ax=axes[0,2]; external=literature[-1]
    ax.bar([0,1],[number(external,"metabolic_reduction_W_kg"),number(external,"predicted_reduction_W_kg")],
           color=[COLORS[0],COLORS[2]],width=.55)
    ax.set(xticks=[0,1],xticklabels=["Observed","beta = 2"],ylabel="Powered-off minus powered (W/kg)",
           title="(c) Mooney-Herr: external ankle study",ylim=(0,.65))
    ax.text(.5,.93,"Bilateral positive power: 0.210 W/kg\nDifferent device and protocol",transform=ax.transAxes,ha="center",va="top",fontsize=8)
    ax.grid(axis="y")
    save(fig,2,"metabolic_evidence","代谢文献核对。a 为不同速度协议下的结构比较，不作配对误差验证；b 为已参与选定 beta 的标定一致性；c 为独立踝部研究的系数迁移检查。SE、SD 含义分别保留。",
        ["results/experiments/E02_model_comparison.csv","results/experiments/E02_assistance_literature.csv",
         "data/literature/minetti_uphill.csv","data/literature/source_notes.txt"],"literature_comparison_with_protocol_limits")


def fig03():
    rows=read("E02_break_even");fig,axes=make(1,1,"Average-power break-even assistance requirement",(8.2,4.9));ax=axes[0,0]
    for user,color in zip("TR",COLORS):
        data=[r for r in rows if r["user"]==user]
        ax.plot([number(r,"slope_deg") for r in data],[number(r,"critical_fraction") for r in data],
                color=color,lw=2,label="Tourist (65 kg, 2 kg load)" if user=="T" else "Rescuer (75 kg, 18 kg load)")
    ax.axhline(1,color=COLORS[3],ls="--",label="Rated average-power ceiling")
    ax.axhspan(0,1,color=COLORS[1],alpha=.06)
    ax.set(xlabel="Slope (degrees)",ylabel="Critical fraction of rated assistance",xlim=(0,30),ylim=(0,None))
    ax.text(.02,.97,"2.5 kg battery; 4.5 kg frame; F = 0.10; beta = 2\nEnergy break-even alone does not imply torque feasibility",transform=ax.transAxes,va="top",fontsize=8)
    ax.legend(loc="lower right");ax.grid()
    save(fig,3,"break_even_assistance","历史平均功率模型的瞬时穿戴收支阈值，固定 1 m/s 和初始疲劳。超过比例 1 表示额定平均功率不足；比例低于 1 仍需检查关节约束。",
         ["results/experiments/E02_break_even.csv"],"historical_model_analytic_diagnostic")


def fig04():
    rows=read("E03_trajectories");fig,axes=make(3,3,"Diagnostic trajectories and competing termination events",(13,9))
    cases=[("T_S1_D","Tourist S1, D"),("R_S2_D","Rescuer S2, D"),("T_S1_lowSOC_0.05","Tourist S1, C; SOC = 5%, 1 kg")]
    for i,(case,title) in enumerate(cases):
        data=[r for r in rows if r["case"]==case]
        t=np.array([number(r,"minutes") for r in data])
        for j,(key,label,color) in enumerate((("fatigue","Fatigue F",COLORS[2]),
                ("remaining_Wh","Battery energy (Wh)",COLORS[0]),("ascent","Cumulative ascent (m)",COLORS[1]))):
            ax=axes[i,j];ax.plot(t,[number(r,key) for r in data],color=color,lw=1.7)
            ax.axvline(t[-1],color="#555555",ls=":",lw=1)
            if key=="fatigue":ax.axhline(1,color=COLORS[3],ls="--",lw=.8)
            if key=="remaining_Wh":ax.axhline(0,color=COLORS[3],ls="--",lw=.8)
            rest_times=[number(r,"minutes") for r in data if r["resting"]=="True"]
            if rest_times:ax.axvspan(min(rest_times),max(rest_times),color="#777777",alpha=.12)
            ax.set(xlabel="Time (min)",ylabel=label,title=f"{chr(97+i*3+j)}) {title}")
            ax.grid()
    save(fig,4,"state_trajectories","分相位诊断模型的实际积分轨迹：到达、疲劳停止和低电断电示例。灰区为休息。本图未强制关节安全，不能解释为可部署任务轨迹。",
         ["results/experiments/E03_trajectories.csv"],"unsafe_diagnostic_not_dispatch")


def fig05():
    rows=read("E03_baseline");fig,axes=make(2,3,"Executed ascent on a fixed 3 km task",(13,7.1))
    models=("historical_average","phase_diagnostic","safety")
    for i,user in enumerate("TR"):
        for j,model in enumerate(models):
            ax=axes[i,j]
            for k,mode in enumerate("NPCD"):
                data=[next(r for r in rows if r["user"]==user and r["route"]==route and r["mode"]==mode
                           and r["model"]==model and r["task_pace"]=="False") for route in ("S1","S2","S3")]
                x=np.arange(3)+(k-1.5)*.18;y=[number(r,"ascent") for r in data]
                ax.bar(x,y,.17,color=COLORS[k],label=mode)
                for xi,yi,r in zip(x,y,data):
                    if "arrival" in r["event"]:ax.plot(xi,yi,marker="^",color="#222222",ms=4)
                    elif yi==0:ax.plot(xi,0,marker="x",color=COLORS[3],ms=4)
            ax.set(xticks=range(3),xticklabels=["S1","S2","S3"],ylabel="Executed ascent (m)",
                title=f"{'Tourist' if user=='T' else 'Rescuer'} | {model.replace('_',' ')}")
            ymax=max(number(r,"ascent") for r in rows if r["user"]==user and r["task_pace"]=="False")
            ax.set_ylim(0,ymax*1.15)
            ax.grid(axis="y")
    axes[0,0].legend(ncol=4,title="Device mode",fontsize=8)
    save(fig,5,"executed_ascent","固定 3 km 任务的已执行爬升，不是统一的耐力上限。三角表示到达，零位叉号表示未出发；历史、分相位诊断、安全拒绝三种证据分列。重复路线耐力结果另存 E03_extended.csv。",
         ["results/experiments/E03_baseline.csv","results/experiments/E03_extended.csv"])


EVENTS=["arrival","fatigue","depletion","reserve","torque_infeasible","unsupported_terrain","budget_infeasible"]
EVENT_COLORS=["#009E73","#E69F00","#0072B2","#56B4E9","#D55E00","#999999","#CC79A7"]


def fig06():
    rows=read("E03_battery_grid");fig,axes=make(2,2,"Battery mass, initial charge and stopping event",(10.8,8))
    masses=[1,1.5,2,2.5,3,3.5,4];socs=[.05,.1,.2,.25,.5,.75,1.]
    for i,safety in enumerate(("False","True")):
        for j,(user,route) in enumerate((("T","S1"),("R","S2"))):
            ax=axes[i,j];data=[r for r in rows if r["user"]==user and r["route"]==route and r["mode"]=="D" and r["safe"]==safety]
            values=np.zeros((7,7));ascent=np.zeros((7,7))
            for r in data:
                a=socs.index(number(r,"soc"));b=masses.index(number(r,"mass"))
                event=r["event"].split("+")[0];values[a,b]=EVENTS.index(event)
                ascent[a,b]=number(r,"ascent")
            ax.imshow(values,origin="lower",cmap=ListedColormap(EVENT_COLORS),vmin=-.5,vmax=6.5,aspect="auto")
            for a,b in product_indices(7,7):ax.text(b,a,f"{ascent[a,b]:.0f}",ha="center",va="center",fontsize=7,color="white" if values[a,b] in (2,4) else "#111111")
            ax.set(xticks=range(7),xticklabels=masses,yticks=range(7),yticklabels=[f"{s:.0%}" for s in socs],
                xlabel="Battery mass (kg)",ylabel="Initial SOC (sampled categories)",
                title=f"{user}-{route}, {'safety enforced' if safety=='True' else 'diagnostic'}, D")
    fig.legend(handles=[Patch(color=c,label=e.replace("_"," ")) for e,c in zip(EVENTS,EVENT_COLORS)],
               loc="lower center",bbox_to_anchor=(.5,.036),ncol=4,fontsize=7)
    save(fig,6,"battery_stopping_map","离散电池质量—SOC 网格。颜色表示实际终止事件，格内数字为爬升米数；SOC 轴为采样类别，不暗示连续边界。图中储备为零，正储备对照见风险表。",
         ["results/experiments/E03_battery_grid.csv"])


def product_indices(a,b):
    return ((i,j) for i in range(a) for j in range(b))


def fig07():
    rows=read("E04_waveforms");fig,axes=make(2,3,"Proposed gait assistance and the unactuated ankle constraint",(13,7.2))
    for i,user in enumerate("TR"):
        for j,joint in enumerate(("hip","knee","ankle")):
            ax=axes[i,j];data=[r for r in rows if r["user"]==user and r["joint"]==joint and r["layout"]=="hip_knee"]
            x=[number(r,"phase_pct") for r in data]
            for key,label,color,style in (("demand_Nm","Required",COLORS[0],"-"),
                    ("proposed_residual_Nm","Proposed human residual",COLORS[1],"--"),
                    ("proposed_assist_Nm","Proposed assistance",COLORS[2],":")):
                ax.plot(x,[number(r,key) for r in data],label=label,color=color,ls=style,lw=1.7)
            ax.axhline(120,color=COLORS[3],ls="--",lw=.9);ax.axhline(-120,color=COLORS[3],ls="--",lw=.9)
            ax.set(xlabel="Gait cycle (%)",ylabel="Single-side moment (N m)",title=f"{user} | {joint.capitalize()}")
            if joint=="ankle":
                ax.text(.02,.97,f"Unactuated; demand peak {max(abs(number(r,'demand_Nm')) for r in data):.1f} N m",
                        transform=ax.transAxes,va="top",fontsize=7)
            ax.grid()
    axes[0,0].legend(fontsize=7)
    save(fig,7,"joint_waveforms","首段髋膝候选波形诊断。需求、拟议助力和拟议人体残余力矩按单侧显示，红虚线为正负 120 N·m。安全域为空时这些输出未被执行，踝关节曲线重合表示未提供踝助力。",
         ["results/experiments/E04_waveforms.csv"],"proposed_waveform_rejected_not_executed")


def fig08():
    rows=read("E05_risk_summary");fig,axes=make(2,2,"Risk probability intervals and task refusals (fixed 2.5 kg design)",(11,8))
    for i,safety in enumerate(("False","True")):
        for j,user in enumerate("TR"):
            ax=axes[i,j]
            for reserve,color,marker,offset in ((0.,COLORS[0],"o",-.12),(.15,COLORS[2],"s",.12)):
                data=[r for r in rows if r["safe"]==safety and r["user"]==user and r["route"]=="S1"
                      and number(r,"phase_rms")==.085 and number(r,"reserve")==reserve]
                for k,risk in enumerate("EGJ"):
                    r=next(r for r in data if r["risk"]==risk);x=k+offset
                    probability=number(r,"probability");lo=number(r,"sample_interval_lower");hi=number(r,"sample_interval_upper")
                    ax.vlines(x,lo,hi,color=color,lw=1.5)
                    ax.hlines([lo,hi],x-.035,x+.035,color=color,lw=1)
                    if np.isfinite(probability):ax.plot(x,probability,marker=marker,color=color,ms=6)
                    else:
                        ax.vlines(x,number(r,"coverage_lower"),number(r,"coverage_upper"),color=color,lw=5,alpha=.25)
                        ax.text(x,(lo+hi)/2,"unknown",ha="center",va="center",fontsize=7,rotation=90,
                                bbox=dict(facecolor="white",edgecolor="none",alpha=.8))
                first=data[0]
                ax.text(.02,.96-(.13 if reserve else 0),
                    f"reserve {reserve:.0%}: refusal {number(first,'refusal_rate'):.1%}, finish {number(first,'completion_rate'):.1%}",
                    transform=ax.transAxes,va="top",fontsize=7,color=color,
                    bbox=dict(facecolor="white",edgecolor="none",alpha=.8))
            ax.set(xticks=range(3),xticklabels=["E: depletion","G: mismatch","J: overload"],ylim=(-.05,1.15),
                ylabel="Scenario probability / identification bounds",title=f"{user}-S1 | {'safety enforced' if safety=='True' else 'diagnostic'}")
            ax.grid(axis="y")
    axes[0,0].legend(handles=[Line2D([],[],marker="o",color=COLORS[0],label="Zero reserve"),
        Line2D([],[],marker="s",color=COLORS[2],label="15% reserve")],loc="center right")
    save(fig,8,"risk_intervals","固定电池、控制与布局，代表性 S1 工况每组 1000 个共同随机样本，误差 RMS 为 8.5%。实心点为可识别概率及 Wilson 区间；未知风险只画区间，粗淡线为覆盖识别界。拒绝率和完成率同时报告。",
         ["results/experiments/E05_risk_summary.csv","configs/experiments_v2.json"])


PRIORITIES=["none","E","G","J","E+G","E+J","G+J","E+G+J","unknown","insufficient_coverage","joint_safety"]
PRIORITY_COLORS=["#d9d9d9","#0072B2","#E69F00","#D55E00","#56B4E9","#882255","#CC79A7","#444444","#bbbbbb","#999933","#AA3311"]


def fig09():
    rows=read("E06_priority_map");fig,axes=make(2,2,"Conditional risk priorities on three declared phase-error scenarios",(10.5,8))
    socs=[.05,.1,.2,.25,.5,.75,1.];alphas=list(np.linspace(.5,1.5,11))
    for i,safety in enumerate(("False","True")):
        for j,user in enumerate("TR"):
            ax=axes[i,j];values=np.zeros((11,7))
            data=[r for r in rows if r["user"]==user and r["safe"]==safety and number(r,"reserve")==0.]
            for r in data:
                a=int(np.argmin(abs(np.array(alphas)-number(r,"alpha"))));b=socs.index(number(r,"soc"))
                values[a,b]=PRIORITIES.index(r["category"])
            ax.imshow(values,origin="lower",aspect="auto",cmap=ListedColormap(PRIORITY_COLORS),vmin=-.5,vmax=10.5)
            if len(set(r["category"] for r in data))==1:
                ax.text(.5,.5,"Joint-safety priority in all 77 cells\nHard constraints precede risk ranking",
                        transform=ax.transAxes,ha="center",va="center",color="white",fontsize=9)
            ax.set_xticks(np.arange(-.5,7,1),minor=True);ax.set_yticks(np.arange(-.5,11,1),minor=True)
            ax.grid(which="minor",color="white",alpha=.18)
            ax.set(xticks=range(7),xticklabels=[f"{s:.0%}" for s in socs],
                yticks=range(0,11,2),yticklabels=[f"{alphas[k]:.1f}" for k in range(0,11,2)],
                xlabel="SOC (sampled categories)",ylabel="Assumed load coefficient alpha",
                title=f"{user}-S1 | {'safety enforced' if safety=='True' else 'diagnostic'}")
    used=sorted({PRIORITIES.index(r["category"]) for r in rows if number(r,"reserve")==0.})
    fig.legend(handles=[Patch(color=PRIORITY_COLORS[k],label=PRIORITIES[k].replace("_"," ")) for k in used],
               loc="lower center",bbox_to_anchor=(.5,.035),ncol=4)
    save(fig,9,"risk_priority_map","SOC 与负重缩放的有限情景优先级。每格使用 -8.5%、0、+8.5% 三个明确相位偏差，不解释为人口概率。关节安全优先，无法评估时保留未知；风险容许值及扫描另存配置与 E06_tolerance_scan.csv。",
         ["results/experiments/E06_priority_map.csv","results/experiments/E06_tolerance_scan.csv"])


def fig10():
    certificates=read("E07_certificates");old=read("E08_historical_reference_frontier")
    fig,axes=make(1,2,"Joint design: current infeasibility and historical Pareto reference",(11.5,5))
    ax=axes[0,0]
    for user,color in zip("TR",COLORS):
        records=[r for r in csv.DictReader((OUT/f"optimization/grid_{user}_S1_soc1.0.csv").open())
                 if r["a0"]=="0" and r["a_theta"]=="0" and r["a_fatigue"]=="0" and r["a_soc"]=="0"
                 and r["phase"]=="0.0" and r["layout"]=="hip"]
        ax.plot([number(r,"mass") for r in records],[number(r,"ankle_peak_Nm") for r in records],"o-",color=color,label=f"{user}-S1 ankle")
    ax.axhline(120,color=COLORS[3],ls="--",label="120 N m limit")
    ax.set(xlabel="Battery mass (kg)",ylabel="Unactuated ankle demand (N m)",title="(a) No feasible frozen-design frontier")
    ax.text(.03,.97,"6,048 designs x 12 conditions excluded\nCertificate checked with the new design API",transform=ax.transAxes,va="top",fontsize=8)
    ax.legend(loc="center right");ax.grid()
    ax=axes[0,1]
    for soc,color in ((.25,COLORS[2]),(1.,COLORS[0])):
        data=[r for r in old if number(r,"soc")==soc]
        ax.scatter([number(r,"mass") for r in data],[number(r,"human_Wh") for r in data],
                   s=20,facecolors="none",edgecolors=color,alpha=.5,label=f"Historical SOC {soc:.0%}")
        front=[r for r in data if r["nondominated_in_all_3_historical_objectives"]=="True"]
        ax.scatter([number(r,"mass") for r in front],[number(r,"human_Wh") for r in front],marker="*",s=110,color=color)
    ax.set(xlabel="Battery mass (kg)",ylabel="Human energy (Wh)",title="(b) Historical three-objective projection")
    ax.text(.03,.97,"Stars: nondominated in all three old objectives\nHistorical safety-unconstrained reference only",transform=ax.transAxes,va="top",fontsize=8)
    ax.legend(loc="lower right");ax.grid()
    save(fig,10,"design_frontier_status","新版没有安全可行前沿，左图给出不依赖反馈增益的踝关节排除证据。右图仅为历史平均功率三目标非支配集的二维投影，以星号表示；不能作为新版可部署前沿。",
         ["results/experiments/E07_certificates.csv","results/experiments/E08_historical_reference_frontier.csv",
          "results/experiments/optimization/grid_T_S1_soc1.0.csv","results/experiments/optimization/grid_R_S1_soc1.0.csv"],"infeasible_new_grid_with_historical_reference")


def fig11():
    rows=read("E09_signed_sensitivity_intervals");fig,axes=make(2,2,"Signed parameter associations with paired-bootstrap intervals",(12,8.2))
    names=list(SETTINGS["uncertainties"])+["phase_abs"]
    labels={"soc":"Initial SOC","initial_fatigue":"Initial fatigue","alpha":"Load coefficient", "reference_power":"Fatigue reference power",
        "fatigue_accumulation_per_min":"Fatigue accumulation","fatigue_recovery_per_min":"Fatigue recovery","efficiency":"Drive efficiency",
        "assist_metabolic_gain":"Metabolic assist gain","phase_abs":"Absolute phase error"}
    for i,outcome in enumerate(("ascent","mismatch_Wh")):
        for j,user in enumerate("TR"):
            ax=axes[i,j];data=[r for r in rows if r["user"]==user and r["route"]=="S1" and r["output"]==outcome]
            ordered=sorted(data,key=lambda r:abs(number(r,"rho")))
            for k,r in enumerate(ordered):
                ax.hlines(k,number(r,"lower"),number(r,"upper"),color=COLORS[j],lw=2)
                ax.plot(number(r,"rho"),k,"o",color=COLORS[j],ms=4)
            ax.axvline(0,color="#555555",lw=.7)
            ax.set(yticks=range(len(ordered)),yticklabels=[labels[r["parameter"]] for r in ordered],
                   xlabel="Spearman rho (95% paired-bootstrap interval)",xlim=(-1.05,1.05),
                   title=f"{user}-S1 diagnostic | {'Ascent' if outcome=='ascent' else 'Mismatch energy'}")
            ax.grid(axis="x")
    save(fig,11,"signed_sensitivity","固定设计、零储备、8.5% RMS 的诊断模型参数秩关联。200 次成对重抽样保留方向和不确定性。相位使用绝对误差；这不是因果效应或方差贡献率，安全拒绝模型的不同观测口径另存风险表。",
         ["results/experiments/E09_signed_sensitivity_intervals.csv"],"exploratory_association_not_variance_decomposition")


def fig12():
    rows=read("E10_conditional_fleets");rescue=read("E10_rescue_scenarios")
    fig,axes=make(1,3,"CONDITIONAL logistics scenarios - physical dispatch remains inadmissible",(14,4.9))
    choices=[]
    for n in SETTINGS["deployment"]["visitor_devices"]:
        options=[r for r in rows if number(r,"devices")==n and r["logistics_feasible"]=="True"]
        if options:choices.append(max(options,key=lambda r:number(r,"profit_CNY")))
    x=[number(r,"devices") for r in choices]
    axes[0,0].plot(x,[number(r,"profit_CNY")/1e6 for r in choices],"o-",color=COLORS[0])
    axes[0,0].set(xlabel="Tourist devices (tested candidates)",ylabel="Scenario annual profit (million CNY)",title="(a) Best tested logistics per fleet size")
    axes[0,1].plot(x,[100*number(r,"service_fraction") for r in choices],"o-",color=COLORS[1])
    axes[0,1].set(xlabel="Tourist devices",ylabel="Scenario requests served (%)",title="(b) Same selected logistics configurations",ylim=(0,105))
    data=[r for r in rescue if number(r,"spares")==0 and number(r,"chargers")==1]
    axes[0,2].plot([number(r,"devices") for r in data],[number(r,"shortage_probability") for r in data],"o-",color=COLORS[3])
    axes[0,2].axhline(.05,color="#555555",ls="--",label="Assumed 5% tolerance")
    axes[0,2].set(xlabel="Dedicated rescue devices",ylabel="Weighted shortage-day probability",title="(c) Declared concurrent-call scenarios",ylim=(-.03,1.03))
    axes[0,2].legend()
    for ax in axes.flat:ax.grid()
    save(fig,12,"conditional_fleet_scenarios","仅为外部完整服务输入下的事件调度情景：租赁 3 h、补电 58.5 Wh，需求日和成本均为显式假设；救援任务 2 h、25 Wh。物理任务安全接入仍无可行解，本图不构成实际投放或可出队承诺。",
         ["results/experiments/E10_conditional_fleets.csv","results/experiments/E10_rescue_scenarios.csv","configs/experiments_v2.json"],"conditional_logistics_not_deployment_recommendation")


def supplementary():
    rows=read("E04_loso_extended");conditions=read("E04_leave_condition_out")
    fig,axes=make(2,3,"Held-out biomechanics errors: subjects and intermediate terrain",(12,7))
    for j,joint in enumerate(("hip","knee","ankle")):
        for i,(table,title) in enumerate(((rows,"Leave one subject out"),(conditions,"Within-subject leave one condition out"))):
            ax=axes[i,j];groups=[[number(r,"rmse_Nm_kg") for r in table if r["joint"]==joint and r["activity"]==activity]
                for activity in ("rampascent","stairascent")]
            ax.boxplot(groups,tick_labels=["Ramp ascent","Stair ascent"],showfliers=False,patch_artist=True,
                       boxprops=dict(facecolor="#cce2ef"),medianprops=dict(color=COLORS[3]))
            ax.set(ylabel="Moment RMSE (N m/kg)",title=f"{title}\n{joint.capitalize()}");ax.grid(axis="y")
    save(fig,"FigS01","held_out_biomechanics","受试者留出及受试者内地形条件留出误差。归一化力矩参考的验证，不是负重救援或穿戴外骨骼条件的外部验证。",
         ["results/experiments/E04_loso_extended.csv","results/experiments/E04_leave_condition_out.csv"])
    checks=read("E01_convergence");fig,axes=make(1,2,"Numerical convergence of represented diagnostic dynamics",(10,4.5))
    for ax,axis in zip(axes[0],("rtol","phase_nodes")):
        for user,route in (("T","S1"),("R","S2")):
            data=[r for r in checks if r["axis"]==axis and r["user"]==user and r["route"]==route and r["mode"]=="D"]
            if not data:continue
            final=number(data[-1],"human_Wh")
            ax.plot([number(r,"value") for r in data],[max(abs(number(r,"human_Wh")-final),1e-13) for r in data],"o-",label=f"{user}-{route}")
        ax.set(xscale="log",yscale="log",xlabel="Relative tolerance" if axis=="rtol" else "Resampled phase nodes",ylabel="Energy difference to finest result (Wh)")
        ax.grid();ax.legend()
    save(fig,"FigS02","numerical_convergence","分别改变积分容差与相位节点。相位加密只是对既有曲线插值，不增加实测信息；细网格之间的通过标准与事件分类见 E01_convergence_checks.csv。",
         ["results/experiments/E01_convergence.csv","results/experiments/E01_convergence_checks.csv"])


def main():
    global BOOK
    FIGURES.mkdir(parents=True,exist_ok=True)
    with PdfPages(FIGURES/"All_12_figures.pdf") as BOOK:
        for function in (fig01,fig02,fig03,fig04,fig05,fig06,fig07,fig08,fig09,fig10,fig11,fig12):
            function();print(function.__name__,flush=True)
    supplementary()
    (FIGURES/"figure_manifest.json").write_text(json.dumps(MANIFEST,ensure_ascii=False,indent=2)+"\n")
    captions="论文图表索引与图注\n\n"+"\n\n".join(f"{m['stem']}\n{m['caption_zh']}\n证据类型：{m['evidence_status']}\n数据："+", ".join(m["inputs"]) for m in MANIFEST)
    (FIGURES/"图表索引与图注.txt").write_text(captions,encoding="utf-8")
    sheet=Image.new("RGB",(2400,2200),"white")
    for index,entry in enumerate(MANIFEST[:12]):
        image=Image.open(FIGURES/(entry["stem"]+".png")).convert("RGB")
        panel=ImageOps.contain(image,(800,550))
        sheet.paste(panel,((index%3)*800+(800-panel.width)//2,(index//3)*550+(550-panel.height)//2))
    sheet.save(FIGURES/"Contact_sheet_12_figures.png")


if __name__=="__main__":main()
