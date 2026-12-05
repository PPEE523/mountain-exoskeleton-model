"""Phase-resolved, bilateral symmetric assistance using Camargo group means."""
import csv
from functools import lru_cache
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
JOINTS=("hip","knee","ankle")
PHASE=np.arange(100)/100

class GaitReference:
    def __init__(self,path=None):
        self.data={}
        with Path(path or ROOT/"results/biomechanics/group_profiles.csv").open() as f:
            for r in csv.DictReader(f):
                a=r["activity"]
                if a not in ("rampascent","stairascent"): continue
                key=(a,float(r["condition_value"]),r["joint"])
                v=self.data.setdefault(key,np.full((2,101),np.nan))
                i=round(float(r["phase_pct"]))
                for k,col in enumerate(("moment_mean_Nm_kg","angular_velocity_mean_rad_s")):
                    if r[col]: v[k,i]=float(r[col])

    @lru_cache(maxsize=None)
    def segment(self,terrain,slope,height):
        a="stairascent" if terrain=="stairs" else "rampascent"
        x=height if terrain=="stairs" else slope
        xs=sorted(v for act,v,j in self.data if act==a and j=="hip")
        if not xs: return None,"unsupported"
        y=float(np.clip(x,xs[0],xs[-1]))
        gap=abs(x-y)
        status="interpolation" if gap<1e-9 else (
            "boundary" if gap<=(.003 if terrain=="stairs" else .25) else "unsupported")
        if status=="unsupported": return None,status
        lo=max(v for v in xs if v<=y); hi=min(v for v in xs if v>=y)
        w=(y-lo)/(hi-lo) if hi!=lo else 0
        if any((a,k,j) not in self.data for k in (lo,hi) for j in JOINTS):
            return None,"missing_phase"
        v=np.stack([(1-w)*self.data[a,lo,j]+w*self.data[a,hi,j] for j in JOINTS])
        if not np.isfinite(v).all(): return None,"missing_phase"
        return v[:,:,:100],status

def pulse(start,width):
    x=(PHASE-start)%1
    return np.where(x<width,np.sin(np.pi*np.minimum(x/width,1))**2,0.)

def shifted(profile,phase):
    return np.interp((PHASE-phase)%1,PHASE,profile,period=1)

def assist_basis(curves,terrain,phase=0.,layout="hip"):
    """Ramp demand-following positive-work template; stair hip timing hypothesis.
    Hip+knee uses one shared amplitude budget with half amplitude per joint.
    """
    tau,omega=curves[:,0],curves[:,1]
    b=np.zeros_like(tau)
    if terrain=="stairs":
        b[0]=-pulse(0,.4)+pulse(.45,.4)
    else:
        b[0]=np.where(tau[0]*omega[0]>0,tau[0],0)
        b[0]/=max(np.max(abs(b[0])),1e-12)
    if layout=="hip_knee":
        b[1]=np.where(tau[1]*omega[1]>0,tau[1],0)
        b[1]/=max(np.max(abs(b[1])),1e-12)
        b*=.5
    elif layout!="hip": raise ValueError("unknown layout")
    return np.array([shifted(v,phase) for v in b])

def power_coefficients(basis,omega):
    p=basis*omega
    return 2*np.maximum(p,0).mean(axis=1).sum(),2*np.maximum(-p,0).mean(axis=1).sum()

def amplitude(target,basis,omega,cap):
    # Positive-work cap and peak actuator cap; no arbitrary independent torque.
    pos,_=power_coefficients(basis,omega)
    return min(cap/max(np.max(abs(basis)),1e-12),max(0,target)/pos) if pos>1e-12 else 0.

def safe_interval(demand,basis,limit,upper):
    """All scalar amplitudes satisfying |demand - A*basis| <= limit."""
    mask=abs(basis)>1e-12
    if np.any(abs(demand[~mask])>limit): return None
    a=(demand[mask]-limit)/basis[mask]
    b=(demand[mask]+limit)/basis[mask]
    lo=max(0.,float(np.max(np.minimum(a,b))) if len(a) else 0.)
    hi=min(upper,float(np.min(np.maximum(a,b))) if len(a) else upper)
    return (lo,hi) if lo<=hi else None
