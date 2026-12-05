"""Reproducible figures based on model release 02e2c674494e6179bd81fe890b4b6ffc5d3f791f.
Run: python -m figures.scripts.paper_figures.  Requires numpy, pandas, matplotlib.
No generative graphics, no simulated extra observations.
"""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap, LogNorm
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get('MOUNTAIN_PLOT_DATA', ROOT/'data'))
OUT = Path(os.environ.get('MOUNTAIN_FIGURE_OUTPUT', ROOT.parent/'_reproduction/figures/paper'))
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'normal','axes.linewidth':.7,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.width':.7,'ytick.major.width':.7,'xtick.direction':'out','ytick.direction':'out','legend.fontsize':8,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','figure.facecolor':'white'})
BLUE='#28617D'; TEAL='#238579'; RUST='#AD593D'; GRAY='#9BA8AD'; DARK='#26363D'
CMAP=LinearSegmentedColormap.from_list('energy',[RUST,'#F9F8F4',TEAL])
D=pd.read_csv(DATA/'confirmation.csv'); O=pd.read_csv(DATA/'objectives.csv'); R=pd.read_csv(DATA/'risk.csv'); B=pd.read_csv(DATA/'risk_bounds.csv'); L=pd.read_csv(DATA/'fleet.csv')
assert len(D)==32 and O.n_policies.sum()==66 and O.n_pareto.sum()==11

def save(fig,name):
    for ext in ('pdf','png','svg'):
        fig.savefig(OUT/f'{name}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.08)
    plt.close(fig)

def panel(ax,label,title):
    ax.set_title(f'{label}   {title}',loc='left',fontweight='bold',pad=10)

def Bpower(M,X,theta,v):
    return 1.5*M+2*(M+X)*(X/M)**2+(M+X)*(1.5*v*v+.35*v*100*np.tan(np.deg2rad(theta)))

def saving(M,L,theta,v,m=7.2):
    # fixed F=.1, alpha_F=.15, beta=2; ramp, no negative work
    penalty=(1+.15*.1)*(Bpower(M,L+m,theta,v)-Bpower(M,L,theta,v))
    cap=np.minimum(.4*M,(M+L+m)*9.81*v*np.sin(np.deg2rad(theta)))
    return 2*cap-penalty
# Check archived factorial rows at v=1.0, tourist L=2.
assert np.allclose(saving(65,2,np.array([0,5,10,15,20,25]),1),[-13.850744293491147,15.771405349848067,-6.951659419102384,-30.38678873352376,-54.947050814100294,-81.12291709637657],atol=1e-8)
theta=np.linspace(0,25,151); v=np.linspace(.8,1.4,101); T,V=np.meshgrid(theta,v); S=saving(65,2,T,V); S_R=saving(75,18,T,V)
lim=max(abs(S).max(),abs(S_R).max()); norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim)
# Opening result figure
fig,axs=plt.subplots(1,3,figsize=(10.8,3.5),layout='constrained',gridspec_kw={'width_ratios':[1.2,1.35,.8]})
a,b,c=axs
z=a.contourf(T,V,S,levels=np.linspace(-lim,lim,31),norm=norm,cmap=CMAP,extend='both'); a.contour(T,V,S,levels=[0],colors=DARK,linewidths=1.2);a.set(xlabel='Slope (deg)',ylabel='Speed (m/s)');panel(a,'a','Ideal energy boundary');cb=fig.colorbar(z,ax=a,shrink=.8,pad=.02);cb.set_label('Saving upper bound (W)');cb.set_ticks([-100,-50,0,50,100]);
order=np.argsort(D.N_minus_active_Wh.to_numpy()); n=D.N_minus_active_Wh.to_numpy()[order]; p=D.P_minus_active_Wh_diagnostic.to_numpy()[order]; y=np.arange(1,len(D)+1)
b.hlines(y,n,p,color='#D7DDDF',linewidth=.65); b.scatter(n,y,s=12,c=RUST,label=f'vs N ({n.mean():.2f} Wh)' );b.scatter(p,y,s=12,c=TEAL,label=f'vs P (+{p.mean():.2f} Wh)' );b.axvline(0,color=DARK,ls='--',lw=.8);b.set(xlabel='Human energy saved (Wh)',ylabel='Matched trial (sorted)',ylim=(0,34)); b.set_yticks([1,8,16,24,32]); b.legend(loc='lower center',bbox_to_anchor=(.5,-.30),ncol=2,handletextpad=.3,columnspacing=.9);panel(b,'b','Matched task benefit')
Q=1.70218248; demands=Q*np.array([65+2+5.5,75+18+5.5]); c.bar([0,1],demands,color=[BLUE,RUST],width=.52); c.axhline(120,color=DARK,ls='--',lw=1); c.text(.47,116,'120 Nm',ha='center',va='top',fontsize=8);c.set(xticks=[0,1],xticklabels=['Tourist','Rescue'],ylabel='Peak ankle demand (Nm)',ylim=(0,188));c.set_yticks([0,60,120,180]);panel(c,'c','Unassisted ankle');
for i,x in enumerate(demands): c.text(i,x+3,f'{x:.1f}',ha='center',fontsize=9)
save(fig,'01_opening_result')
# 2: analytic surfaces, matched axes + color scale, no interpolation of trials
fig=plt.figure(figsize=(9.6,4.1),layout='constrained'); axes=[fig.add_subplot(121,projection='3d'),fig.add_subplot(122,projection='3d')]
for a,s,lab,title in zip(axes,[S,S_R],['a','b'],['Tourist (65 kg, 2 kg payload)','Rescuer (75 kg, 18 kg payload)']):
    surf=a.plot_surface(T,V,s,cmap=CMAP,norm=norm,rstride=3,cstride=3,linewidth=0,antialiased=True,alpha=.98)
    a.plot_surface(T[::10,::10],V[::10,::10],np.zeros_like(T[::10,::10]),color='#CCD3D5',alpha=.16,linewidth=0)
    a.contour(T,V,s,levels=[0],colors=[DARK],linewidths=1.5)
    a.set(xlabel='Slope (deg)',ylabel='Speed (m/s)',zlabel='Saving bound (W)',zlim=(-lim,lim*.25)); a.set_zticks([-100,-50,0]);a.view_init(25,-63); a.set_box_aspect((1.15,.85,.85));panel(a,lab,title)
    for axis in (a.xaxis,a.yaxis,a.zaxis): axis.pane.set_facecolor('white');axis.pane.set_edgecolor('#D6DADC')
fig.colorbar(surf,ax=axes,shrink=.69,pad=.04,label='Ideal saving upper bound (W)')
save(fig,'02_energy_surfaces')
# 3: objective-space display; grouped duplicates, exact coordinates, 2D companion
fig=plt.figure(figsize=(9.5,4.2),layout='constrained'); a=fig.add_subplot(121,projection='3d',computed_zorder=False); b=fig.add_subplot(122)
for ax in (a,b):
    for pareto,g in O.groupby(O.n_pareto>0):
        x=g.mass_kg if ax is a else g.max_battery_Wh; y=g.max_battery_Wh if ax is a else g.mean_human_Wh
        kw=dict(s=18+9*g.n_policies,c=TEAL if pareto else GRAY,edgecolors='white',linewidths=.55,alpha=.95)
        if ax is a: ax.scatter(x,y,g.mean_human_Wh,depthshade=False,zorder=2,**kw)
        else: ax.scatter(x,y,**kw)
    for _,r in O[O.selected.notna()].iterrows():
        marker='*' if r.selected=='Joint' else 'D'; label='157' if r.selected=='Joint' else '229'; color=BLUE if r.selected=='Joint' else RUST
        if ax is a: ax.scatter(r.mass_kg,r.max_battery_Wh,r.mean_human_Wh,c=color,s=95,marker=marker,edgecolors='white',linewidths=.6,depthshade=False,zorder=5)
        else: ax.scatter(r.max_battery_Wh,r.mean_human_Wh,c=color,s=95,marker=marker,edgecolors='white',linewidths=.6,zorder=5);ax.annotate(label,(r.max_battery_Wh,r.mean_human_Wh),xytext=(-12,(-14 if label=='157' else 9)),textcoords='offset points',ha='right',color=color,fontsize=8)
a.set(xlabel='Worn mass (kg)',ylabel='Worst battery (Wh)',zlabel='Human energy (Wh)');a.view_init(24,-100);a.set_box_aspect((1,1,.8));a.set_xticks([7.2,7.7,8.2,8.7]);a.set_yticks([22,26,30,34,38]);panel(a,'a','Three-objective space');
for axis in (a.xaxis,a.yaxis,a.zaxis):axis.pane.set_facecolor('white');axis.pane.set_edgecolor('#D6DADC')
b.set(xlabel='Worst battery use (Wh)',ylabel='Mean human energy (Wh)');b.grid(alpha=.16);panel(b,'b','Energy trade-off projection');b.set_xlim(20,42);b.set_ylim(490,518)
legend=[Line2D([],[],marker='o',linestyle='',color=GRAY,label='Other complete'),Line2D([],[],marker='o',linestyle='',color=TEAL,label='Pareto'),Line2D([],[],marker='*',linestyle='',color=BLUE,label='Joint (157)',markersize=10),Line2D([],[],marker='D',linestyle='',color=RUST,label='Sequential (229)')]
b.legend(handles=legend,loc='center left',bbox_to_anchor=(.02,.57)); b.text(.02,.04,'Marker area increases with coincident policy count.\n66 policies, 16 distinct objective triples.',transform=b.transAxes,fontsize=8,va='bottom',color=DARK)
save(fig,'03_pareto_space')
# 4: analytical required ankle torque, fixed battery 1 kg, common mass scaling independent? explicitly independent alpha_e and alpha_L held 1.5
fig=plt.figure(figsize=(9.6,4.05),layout='constrained');axs=[fig.add_subplot(121,projection='3d'),fig.add_subplot(122,projection='3d')]
m=np.linspace(1,4,61); al=np.linspace(.5,1.5,61); MM,AA=np.meshgrid(m,al); zz=[]
for M,load in [(65,2),(75,18)]:zz.append(np.maximum(0,Q*(M+AA*(load+4.5+MM+1.2))-120))
for a,z,lab,title in zip(axs,zz,['a','b'],['Tourist','Rescuer']):
    surf=a.plot_surface(MM,AA,z,cmap='viridis',vmin=0,vmax=85,linewidth=0,antialiased=True,rstride=2,cstride=2)
    a.plot_surface(MM[::6,::6],AA[::6,::6],np.full_like(MM[::6,::6],30),color=RUST,alpha=.15,linewidth=0)
    a.set(xlabel='Battery mass (kg)',ylabel='Load coefficient',zlabel='Required ankle torque (Nm)',zlim=(0,85));a.view_init(25,-60);a.set_box_aspect((1,1,.8));panel(a,lab,title)
    for axis in (a.xaxis,a.yaxis,a.zaxis):axis.pane.set_facecolor('white');axis.pane.set_edgecolor('#D6DADC')
fig.colorbar(surf,ax=axs,shrink=.7,pad=.04,label='Ideal minimum per-side torque (Nm)');save(fig,'04_ankle_requirement')
# 5: risk scores (log scale, unknowns explicitly missing) and intervals
fig,axs=plt.subplots(1,3,figsize=(10.5,3.6),layout='constrained',gridspec_kw={'width_ratios':[1,1,1.15]})
colors={'E':BLUE,'G':TEAL,'J':RUST}; names={'E':'Depletion','G':'Mismatch','J':'Overload'}
for a,user,title,lab in zip(axs[:2],['T','R'],['Tourist','Rescuer'],['a','b']):
    for risk in ['E','G','J']:
        for pol,ls,mk in [('nominal','-','o'),('robust','--','s')]:
            s=R[(R.user==user)&(R.policy==pol)].sort_values('rms');a.plot(s.rms,s[risk],color=colors[risk],ls=ls,marker=mk,ms=4,lw=1.15)
    a.set(yscale='log',ylim=(.006,35),xlabel='Phase error RMS (cycles)',xticks=[.03,.085,.15]);a.set_xticklabels(['.03','.085','.15']);a.grid(axis='y',alpha=.18);panel(a,lab,title)
axs[0].set_ylabel('Normalized expected loss');axs[1].text(.5,.045,'Robust reference: unidentified',transform=axs[1].transAxes,ha='center',fontsize=8,color='#555555')
axs[0].legend(handles=[Line2D([],[],color=colors[r],label=names[r]) for r in colors],loc='upper left',fontsize=7)
axs[1].legend(handles=[Line2D([],[],color=DARK,ls='-',label='Nominal'),Line2D([],[],color=DARK,ls='--',label='Robust')],loc='upper left',fontsize=7)
c=axs[2];panel(c,'c','Selected policy: bounds');
for i,rms in enumerate([.03,.085,.15]):
    for j,risk in enumerate(['E','G','J']):
        r=B[(B.rms==rms)&(B.risk==risk)].iloc[0]; yy=8-i*3-j;c.hlines(yy,100*r.low,100*r.high,color=colors[risk],lw=2);c.scatter([100*r.low,100*r.high],[yy,yy],color=colors[risk],s=10)
c.set(yticks=[7,4,1],yticklabels=['.03','.085','.15'],xlabel='Occurrence bounds (%)',ylabel='Phase error RMS',xlim=(-2,102));c.grid(axis='x',alpha=.16)
save(fig,'05_risk_comparison')
# 6: economic-service tradeoff, exact sampled fleet sizes
fig,axs=plt.subplots(1,2,figsize=(8.4,3.35),layout='constrained'); a,b=axs
for ax,y,col,lab in [(a,L.contribution_CNY/1e6,BLUE,'Annual contribution (million CNY)'),(b,100*L.service,TEAL,'Annual service'),(b,100*L.peak_service,RUST,'Peak-day service')]: ax.plot(L.devices,y,'o-',color=col,lw=1.4,ms=4,label=lab)
a.set(xlabel='Fleet size (frames)',ylabel='Annual contribution (million CNY)');b.set(xlabel='Fleet size (frames)',ylabel='Service rate (%)',ylim=(0,105));panel(a,'a','Conditional contribution');panel(b,'b','Service coverage');b.legend(loc='lower right'); row=L.loc[L.contribution_CNY.idxmax()];a.scatter(row.devices,row.contribution_CNY/1e6,s=70,facecolors='none',edgecolors=RUST,lw=1.2);a.annotate('150 frames', (row.devices,row.contribution_CNY/1e6),xytext=(15,-22),textcoords='offset points',arrowprops={'arrowstyle':'-','color':DARK,'lw':.7},fontsize=8);a.grid(alpha=.16);b.grid(alpha=.16);save(fig,'06_conditional_fleet')
# 7: coupled trajectory with actual held-command interval boundaries.
tr=pd.read_csv(DATA/'trajectory.csv'); assert len(tr)==56 and abs(tr.ascent_m.iloc[-1]-417.108778)<1e-8
fig,ax=plt.subplots(4,1,figsize=(7.7,6.4),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[.95,1,1,1.15]})
t=np.r_[0,tr.minutes];
for a in ax:
    a.axvspan(30,35,color='#E5E9EA',zorder=0); a.set_xlim(0,55);a.grid(axis='y',alpha=.15)
ax[0].plot(t,np.r_[0,tr.ascent_m],color=BLUE,lw=1.4);ax[0].set_ylabel('Ascent (m)');ax[0].text(32.5,400,'Rest',ha='center',va='top',fontsize=8,color=DARK);ax[0].annotate('417.11 m',(55,417.108778),xytext=(-8,-12),textcoords='offset points',ha='right',fontsize=8)
ax[1].plot(t,np.r_[.1,tr.fatigue],color=RUST,lw=1.4);ax[1].axhline(1,ls='--',color=DARK,lw=.8);ax[1].set(ylabel='Fatigue',ylim=(0,1.08));ax[1].annotate('0.805',(55,.804597),xytext=(-5,6),textcoords='offset points',ha='right',fontsize=8)
ax[2].plot(t,np.r_[67.5,tr.remaining_Wh],color=TEAL,lw=1.4);ax[2].axhline(40.5,color=DARK,ls='--',lw=.8);ax[2].set(ylabel='Battery (Wh)',ylim=(37,70));ax[2].text(1,41.7,'15% reserve',fontsize=8);ax[2].annotate('40.71 Wh',(55,40.713855),xytext=(-5,8),textcoords='offset points',ha='right',fontsize=8)
# Each logged command applies to the interval ending at its recorded timestamp.
ax[3].stairs(tr.hip_Nm,t,color=BLUE,lw=1.3,label='Hip');ax[3].stairs(tr.ankle_Nm,t,color=TEAL,lw=1.3,label='Ankle');ax[3].set(xlabel='Elapsed time (min)',ylabel='Amplitude (Nm)',ylim=(-1,32));ax[3].legend(loc='upper right',ncol=2)
for i,a in enumerate(ax):a.text(-.07,1.02,chr(97+i),transform=a.transAxes,fontweight='bold',va='bottom')
save(fig,'07_coupled_trajectory')
print('Generated seven figure groups; all source assertions passed.')
