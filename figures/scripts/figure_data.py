"""Derive the manuscript plot extracts from the experiment tables."""
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

ROOT = Path(__file__).resolve().parents[2]
FROZEN_PLOTS = ROOT / "figures/data"


def extract(results):
    def read(name):
        return pd.read_csv(results / (name + ".csv"), float_precision="round_trip")

    columns = ["N_minus_active_Wh", "P_minus_active_Wh_diagnostic"]
    confirmation = read("candidates_confirmation")[columns]

    keys = ["worn_kg", "max_used_Wh", "mean_human_Wh"]
    complete = read("candidates_selection").dropna(subset=keys)
    pareto = read("final_pareto")
    selection = read("joint_vs_sequential").dropna(subset=["joint_policy_id"]).iloc[0]
    marked = complete.assign(
        pareto=complete.policy_id.isin(pareto.policy_id).astype(int),
        selected=complete.policy_id.map({
            selection.joint_policy_id: "Joint", selection.hierarchical_policy_id: "Sequential"
        }),
    )
    objectives = marked.groupby(keys, sort=False, as_index=False).agg(
        n_policies=("policy_id", "size"), n_pareto=("pareto", "sum"), selected=("selected", "first")
    ).rename(columns={"worn_kg": "mass_kg", "max_used_Wh": "max_battery_Wh"})

    priority = read("risk_priority")
    risk = priority.loc[
        priority.route.eq("S1") & priority.diagnostic & priority.reserve.eq(0)
        & priority.tolerance_factor.eq(1) & priority.J_definition.eq("J_peak"),
        ["user", "policy", "phase_rms", "E_normalized", "G_normalized", "J_normalized"],
    ].rename(columns={"phase_rms": "rms", "E_normalized": "E", "G_normalized": "G", "J_normalized": "J"})
    risk["policy"] = risk.policy.str.removesuffix("_min_battery")

    cells = read("finalist_risk_cells")
    bounds = cells.loc[
        ~cells.diagnostic & cells.reserve.eq(.15) & cells.severity.isin(["E", "G", "J_peak"]),
        ["phase_rms", "risk", "identification_low", "identification_high"],
    ].rename(columns={"phase_rms": "rms", "identification_low": "low", "identification_high": "high"})
    objectives["selected"] = objectives.selected.fillna(float("nan"))

    fleets = read("conditional_fleet")
    fleet = fleets.loc[
        fleets.scope.eq("ascent_extension") & fleets.demand_factor.eq(1)
        & fleets.spare_packs.eq(0) & fleets.chargers.eq(np.ceil(.2 * fleets.devices)) & fleets.price_CNY.eq(80),
        ["devices", "chargers", "service_rate", "peak_service_rate", "contribution_CNY"],
    ].rename(columns={"service_rate": "service", "peak_service_rate": "peak_service"})

    trajectory = read("finalist_trajectories")
    values = {
        "minutes": "minutes", "ascent_m": "ascent_m", "remaining_Wh": "remaining_Wh", "fatigue": "fatigue",
        "command_hip_Nm": "hip_Nm", "command_ankle_Nm": "ankle_Nm", "realized_positive_W": "positive_W",
        "realized_negative_W": "negative_W", "resting": "resting", "segment": "segment",
    }
    trajectory = trajectory.loc[trajectory.case.eq("convergence-1-0.25"), list(values)].rename(columns=values)
    trajectory["resting"] = trajectory.resting.astype(int)
    return dict(confirmation=confirmation, objectives=objectives, risk=risk,
                risk_bounds=bounds, fleet=fleet, trajectory=trajectory)


def check_and_export(results, destination=None):
    sort_by = {
        "objectives": ["mass_kg", "max_battery_Wh"], "risk": ["user", "rms", "policy"],
        "risk_bounds": ["rms", "risk"], "fleet": ["devices"], "trajectory": ["minutes"],
        "confirmation": ["N_minus_active_Wh"],
    }
    if destination:
        destination.mkdir(parents=True, exist_ok=True)
    for name, computed in extract(results).items():
        key = sort_by[name]
        frozen = pd.read_csv(FROZEN_PLOTS / (name + ".csv"), float_precision="round_trip")
        computed = computed.sort_values(key)
        frozen_order = frozen.sort_values(key).index
        # Compare the trajectory at its published six-decimal precision.
        tolerance = 5.00001e-7 if name == "trajectory" else 1e-9
        assert_frame_equal(computed.reset_index(drop=True), frozen.loc[frozen_order].reset_index(drop=True),
                           check_dtype=False, atol=tolerance, rtol=1e-12, obj=name)
        if destination:
            computed.index = frozen_order
            computed.sort_index().to_csv(destination / (name + ".csv"), index=False,
                                         float_format="%.6f" if name == "trajectory" else None)
        print(f"{name}: {len(frozen)} plot rows match their source tables.")

    # The analytical ankle surface uses the peak of the signed native waveform.
    wave = pd.read_csv(ROOT / "results/validation/joint_feasibility/reference_waveforms.csv")
    ankle = wave[wave.route.eq("S1") & wave.segment.eq(1) & wave.joint.eq("ankle")]
    if len(ankle) != 100 or abs(ankle.q_signed_Nm_kg.abs().max() - 1.70218248) > 5e-9:
        raise ValueError("S1 first-segment ankle peak does not match the paper figure coefficient.")
