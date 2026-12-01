# 山地景区助行外骨骼建模与复现

本仓库对应英文初稿 *When Does Hiking Assistance Pay for Its Weight?*，包含论文表 1–7 的场景输入、数值模型和计算结果。路线为人工构造，结果描述指定参数下的模型行为。关节超限概率仍需实测力矩数据标定。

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
