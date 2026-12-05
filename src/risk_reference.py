"""Participant-level empirical peak screening, not clinical injury probability.

No invented actuator allocation: report passive/unassisted demand and the
best-case lower bound under an assumed per-joint torque cap separately.
"""
import csv
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.model import config, common

ROOT = Path(__file__).resolve().parents[1]
JOINTS = ("hip", "knee", "ankle")

class PeakReference:
    def __init__(self):
        self.data = defaultdict(dict)
        with (ROOT / "results/biomechanics/participant_peak_summary.csv").open() as f:
            for row in csv.DictReader(f):
                a, j = row["activity"], row["joint"]
                if a not in ("rampascent", "stairascent"):
                    continue
                x = float(row["condition_value"])
                p = float(row["observed_peak_median_Nm_kg"])
                if np.isfinite(p):
                    self.data[a,j,x][row["subject"]] = p

    def peaks(self, activity, joint, value, boundary=False):
        xs = sorted(x for a,j,x in self.data if (a,j)==(activity,joint))
        if not xs:
            raise ValueError("No reference conditions")
        clipped = float(np.clip(value,xs[0],xs[-1]))
        gap = abs(value-clipped)
        tolerance = .25 if activity=="rampascent" else .003
        status = "interpolation" if gap==0 else (
            "boundary" if gap<=tolerance else "unsupported")
        if status=="unsupported" or (gap and not boundary):
            return {}, status
        lo = max(x for x in xs if x<=clipped)
        hi = min(x for x in xs if x>=clipped)
        a,b = self.data[activity,joint,lo],self.data[activity,joint,hi]
        w = (clipped-lo)/(hi-lo) if hi!=lo else 0
        return {s:(1-w)*a[s]+w*b[s] for s in a.keys() & b.keys()},status

    def route(self,user,route,mass=2.5,mode="P",alpha=1.,cap=30.,distance=None):
        person=config["users"][user]
        body=person["body_mass_kg"]
        load=person["carried_load_kg"]+(common["exo_mass_kg"]+mass if mode!="N" else 0)
        scale=body+alpha*load
        # Route screening over visited segments; preserve subject correlation.
        maxima={}
        covered=total=0.
        for seg in config["routes"][route]["segments"]:
            length=seg["length_m"]
            if distance is not None:
                length=min(length,max(0.,distance-seg["s_start_m"]))
            if length<=0: continue
            total+=length
            stair=seg["terrain"]=="stairs"
            activity="stairascent" if stair else "rampascent"
            value=seg["step_height_m"] if stair else seg["slope_deg"]
            profiles=[self.peaks(activity,j,value,True)[0] for j in JOINTS]
            if not all(profiles): continue
            ids=set.intersection(*(set(p) for p in profiles))
            if not ids: continue
            covered+=length
            for s in list(maxima):
                if s not in ids: del maxima[s]
            if covered==length:
                maxima={s:0. for s in ids}
            for s in maxima:
                maxima[s]=max(maxima[s],*(p[s]*scale for p in profiles))
        v=np.array(list(maxima.values()))
        limit=common["joint_net_torque_limit_Nm"]
        return dict(subjects=len(v),coverage=covered/total if total else 0.,
                    demand_peak_median=float(np.median(v)) if len(v) else float("nan"),
                    demand_exceed=float(np.mean(v>limit)) if len(v) else float("nan"),
                    optimistic_exceed=float(np.mean(v>limit+cap)) if len(v) else float("nan"),
                    mean_excess=float(np.mean(np.maximum(v/limit-1,0))) if len(v) else float("nan"))
