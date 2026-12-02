"""Coupled fatigue, energy and gait model; fixed kinematics approximation."""
from math import radians,sin,tan
import numpy as np
from scipy.integrate import solve_ivp
from model import config,common
from gait_coupling import GaitReference,assist_basis,power_coefficients,amplitude,safe_interval
from energy_accounting import battery_power_from_components

def simulate_coupled(ref,user,route,mode="D",mass=2.5,soc=1.,gain=1.,
                     phase=0.,alpha=1.,layout="hip",reserve=0.,safe=False,
                     stair_cost=0.,reference_power=5.,repeats=1,rtol=1e-7,
                     controller=None,regen_efficiency=0.):
    if mode not in "NPCD" or not 0<=reserve<=soc<=1 or mass<=0 or reference_power<=0 or not 0<=regen_efficiency<=1:
        raise ValueError("invalid scenario")
    p=config["users"][user]; M=p["body_mass_kg"]; L=p["carried_load_kg"]
    active=mode in "CD"
    if mode!="N": L+=common["exo_mass_kg"]+mass
    cap=common["battery_density_Wh_kg"]*mass
    initial=cap*soc if active else 0.
    y=np.array([p["initial_fatigue"],initial,0.,0.,0.,0.])
    # fatigue, battery Wh, metabolic Wh, positive mechanical Wh,
    # negative mechanical Wh, seconds-equivalent minutes above torque limit
    distance=ascent=elapsed=walked=covered=0.; peak=0.
    def result(event):
        return dict(event=event,distance=distance,ascent=ascent,minutes=elapsed,
                    fatigue=float(y[0]),remaining_Wh=float(y[1]),human_Wh=float(y[2]),\n                    human_net_Wh=float(y[2]-common["resting_metabolic_rate_W_kg"]*M*elapsed/60),
                    used_Wh=float(initial-y[1]),positive_Wh=float(y[3]),negative_Wh=float(y[4]),net_mechanical_Wh=float(y[3]-y[4]),
                    overload_minutes=float(y[5]),peak_Nm=peak if covered else float("nan"),
                    coverage=covered/distance if distance else 0.)
    if active and soc<=reserve: return result("reserve" if reserve else "depletion")
    rest=common["resting_metabolic_rate_W_kg"]*M
    v=1.; bout=30.; pause=5.
    lim=common["joint_net_torque_limit_Nm"]
    eta=common["efficiency"]; idle=common["idle_power_W"]
    coeff=controller or (.10,.40,.30,.20)
    def fatigue_event(t,z): return 1-z[0]
    def energy_event(t,z): return z[1]-reserve*cap
    fatigue_event.terminal=energy_event.terminal=True
    fatigue_event.direction=energy_event.direction=-1
    events=[fatigue_event,energy_event] if active else [fatigue_event]
    for seg in config["routes"][route]["segments"]*repeats:
        slope=seg["slope_deg"]; angle=radians(slope); h=seg["step_height_m"]
        curves,status=ref.segment(seg["terrain"],slope,h)
        known=curves is not None
        if not known and safe: return result("unsupported_terrain")
        gravity=(M+L)*9.81*v*sin(angle)
        base=1.5*M+2*(M+L)*(L/M)**2+(M+L)*(1.5*v*v+.35*v*100*tan(angle))
        activity=base-rest+stair_cost*h/.15*gravity
        if known:
            demand=curves[:,0]*(M+alpha*L)
            omega=curves[:,1]
            basis=assist_basis(curves,seg["terrain"],phase,layout) if active else np.zeros_like(demand)
            pos,neg=power_coefficients(basis,omega)
            upper=amplitude(min(common["assist_avg_power_cap_W_kg"]*M,gravity),basis,omega,common["assist_peak_torque_cap_Nm"])
            interval=safe_interval(demand,basis,lim,upper)
            if safe and interval is None: return result("torque_infeasible")
        else:
            # Unknown terrain: disable assistance rather than extrapolate.
            pos=neg=upper=0.; interval=None
        def command(z):
            u=0.
            if mode=="C": u=.5*gain
            elif mode=="D": u=gain*(coeff[0]+coeff[1]*(slope-5)/25+coeff[2]*z[0]+coeff[3]*z[1]/cap)
            target=min(common["assist_avg_power_cap_W_kg"]*M*float(np.clip(u,0,1)),gravity)
            A=min(upper,target/pos) if pos>1e-12 else 0.
            if safe and interval is not None: A=float(np.clip(A,*interval))
            return A
        remaining=seg["length_m"]/(60*v)
        while remaining>1e-9:
            resting=bout-walked<1e-9
            duration=pause if resting else min(remaining,bout-walked)
            def rates(t,z):
                if resting: return [-common["fatigue_recovery_per_min"]*z[0],-idle/60 if active else 0,rest/60,0,0,0]
                A=command(z); plus=A*pos; minus=A*neg
                phase_error=(phase+0.5)%1.0-0.5
                phase_penalty=common["phase_mismatch_penalty_coefficient"]*(2*np.pi*phase_error)**2*plus
                human=max(rest,rest+(1+common["fatigue_metabolic_feedback"]*z[0])*activity-common["assist_metabolic_gain"]*plus+common.get("negative_work_metabolic_cost",0.0)*minus+phase_penalty)
                over=float(np.mean(np.any(abs(demand-A*basis)>lim+1e-9,axis=0))) if known else 0.
                return [common["fatigue_accumulation_per_min"]*((human-rest)/(M*reference_power))**common["fatigue_exponent"],
                        -battery_power_from_components(plus,minus,eta,regen_efficiency,idle)/60 if active else 0,human/60,plus/60,minus/60,over]
            sol=solve_ivp(rates,(0,duration),y,events=events,rtol=rtol,atol=rtol*.01,max_step=1.)
            if not sol.success: raise RuntimeError(sol.message)
            dt=sol.t[-1]; y=sol.y[:,-1]; y[1]=min(cap,max(0.,y[1])); elapsed+=dt
            if resting: walked=0.
            else:
                ds=60*v*dt;distance+=ds;ascent+=ds*sin(angle);remaining-=dt;walked+=dt
                if known:
                    covered+=ds
                    # A is monotone in fatigue/SOC combination only approximately;
                    # maximum over solver output nodes is a diagnostic, not a certificate.
                    peak=max(peak,*(float(np.max(abs(demand-command(z)*basis))) for z in sol.y.T))
            if sol.status==1:
                hits=[]
                if y[0]>=1-1e-7:hits.append("fatigue")
                if active and y[1]<=reserve*cap+1e-6:hits.append("reserve" if reserve else "depletion")
                return result("+".join(hits))
    return result("arrival")
