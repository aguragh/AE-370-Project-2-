"""Rebuild the five figures without a compiler or new simulations."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,TwoSlopeNorm
from matplotlib.patches import Patch
from params import T_uniform
from plot_data import read, categories

figs=Path(__file__).resolve().parent/'figures'
figs.mkdir(exist_ok=True)
z=read('sweep').reshape(25,-1)
d=read('design_summary')
t=read('timing')
u=z['u'][0]
r=d['r']
blue,orange,green,gray='#134e77','#b64919','#087566','#505865'
colors=[green,orange,blue]
series=z[[0,12,24]]
plt.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.titleweight':'bold','axes.labelcolor':'#233441',
                     'legend.fontsize':8.5,'legend.frameon':False,'pdf.fonttype':42})
duration=r'Move duration  $T_m/T_{1,u}$'
taper=r'Thickness ratio  $r$'


def pair(width=1,height=2.85):
    return plt.subplots(1,2,figsize=(7.25,height),layout='constrained',width_ratios=[width,1])


def grid(ax):
    ax.grid(color='#dbe2e5',lw=.6)
    ax.set_axisbelow(True)


def finish(fig,name):
    for ext in ['.pdf','.png']:
        fig.savefig(figs/(name+ext),dpi=250)
    plt.close(fig)


fig,(ax,bx)=pair(1.28)
for f,c in zip(series,colors):
    ax.semilogy(u,f['R'],color=c,label=f"r = {f['r'][0]:.2f}",lw=1.55)
ax.axhline(.1,color=gray,ls='--',lw=1.1)
ax.text(3.94,.13,'Limit',ha='right',color=gray,fontsize=8)
ax.set(title='(a)  Residual tip motion',xlabel=duration,ylabel=r'Peak / move distance  $R$',
       xlim=(.25,4),ylim=(.00005,3.2))
ax.legend(ncols=3,loc='lower left',columnspacing=.7,handlelength=1.25,fontsize=7.8)
a=(d['quiet_hi']+d['quiet_lo'])/2
bx.fill_betweenx(r,a,4*T_uniform,color='#d7eee7')
bx.plot(a,r,color=green,lw=2)
bx.text(.84,.82,'Below\nthe limit',ha='center',color=green,fontsize=8.5)
bx.scatter(d['best_T'],r,s=19,color=blue,label='Lowest resolved R')
bx.set(xlabel='Move duration (s)',ylabel=taper,xlim=(.1,4*T_uniform),ylim=(.37,1.03),
       title='(b)  Acceptable durations')

bx.text(.21,.85,'Above\nlimit',color=gray,fontsize=8)
for p in (ax,bx): grid(p)
finish(fig,'quiet')

fig,(ax,bx)=pair()
ax.semilogy(r,d['best_nm'],'o',color=blue,ms=4)
ax.plot(.85,d['best_nm'][18],'o',color=orange,ms=6)
ax.annotate('r = 0.85',xy=(.85,d['best_nm'][18]),xytext=(.54,4.8),
            arrowprops={'arrowstyle':'->','color':gray},fontsize=8.5)
ax.set(xlabel=taper,ylabel='Residual excursion (nm)',title='(a)  Best resolved move')
bx.plot(t['offset_ms'],t['R']*2000,color=blue,lw=1.7)
bx.scatter(t['offset_ms'][::10],t['R'][::10]*2000,color=orange,s=22,zorder=3)
bx.set(title='(b)  Timing sensitivity at r = 0.85',xlabel='Offset from selected duration (ms)',
       ylabel=r'Residual excursion ($\mu$m)',ylim=(-.02,.48))
for p in (ax,bx): grid(p)
finish(fig,'timing')

fig,(ax,bx)=pair()
for a,c in zip(series,colors):
    ax.semilogy(u,a['S'],color=c,lw=1.7,label=f"r = {a['r'][0]:.2f}")
    bx.plot(u,a['S_free']/a['S_move'],color=c,lw=1.6)
ax.legend()
ax.set(title='(a)  Peak anywhere on the boom',xlabel=duration,ylabel='Bending stress (MPa)',xlim=(.25,4))
bx.axhline(1,color=gray,ls='--',lw=1)
bx.text(.92,1.66,'After stop dominates',fontsize=8,color=gray)
bx.text(.34,.56,'Move dominates',fontsize=8,color=gray)
bx.set(title='(b)  When does the peak occur?',xlabel=duration,ylabel='Free peak / move peak',
       xlim=(.25,1.45),ylim=(0,2.05))
for p in (ax,bx): grid(p)
finish(fig,'stress')

fig,(ax,bx)=plt.subplots(1,2,figsize=(7.25,2.95),gridspec_kw={'width_ratios':[2.5,1]})
fig.subplots_adjust(bottom=.33,top=.89,left=.085,right=.98,wspace=.13)
cmap=ListedColormap(['#d6dce2',green,'#7d56a1','#efa448','#93352d'])
for p in [ax,bx]:
    p.pcolormesh(u,r[:-1],categories(z),shading='nearest',rasterized=True,cmap=cmap,vmin=-.5,vmax=4.5)
    p.set(xlabel=duration,ylim=(.3875,.9875))
ax.set(xlim=(.244,4.006),ylabel=taper,title='(a)  Relative to the uniform design')
bx.set(xlim=(.244,.406),title='(b)  Short moves',xticks=[.25,.30,.35,.40])
bx.tick_params(labelleft=False)
labels=['Both lower','Lower stress, higher vibration','Both higher','Small difference']
fig.legend(handles=[Patch(color=cmap(i),label=l) for i,l in zip([1,3,4,0],labels)],
           loc='lower center',ncols=2,columnspacing=1.7)
finish(fig,'tradeoff')

fig,(ax,bx)=pair(1.65,2.9)
cs=ax.pcolormesh(u,r,100*z['e_qs'],shading='nearest',rasterized=True,cmap='RdBu_r',
                 norm=TwoSlopeNorm(vcenter=0,vmin=-110,vmax=70))
ax.plot((d['qs_hi']+d['qs_lo'])/(2*T_uniform),r,lw=1.6,color='black')
ax.set(title='(a)  Signed stress discrepancy',xlabel=duration,ylabel=taper,xlim=(.25,4),ylim=(.4,1))
fig.colorbar(cs,ax=ax,ticks=[-100,-50,0,50],label='Error (%)',pad=.025)
v=(d['qs_hi']+d['qs_lo'])/2*1000
bx.fill_betweenx(r,v,205,color='#f4dbcd')
bx.plot(v,r,color='black',lw=1.6)
bx.set(xlabel='Move duration (ms)',title='(b)  10% boundary',xlim=(100,205),ylim=(.4,1))
bx.text(174,.57,'Above\n10%',color='#8f330f',ha='center')
bx.text(132,.83,'At or\nbelow\n10%',ha='center',color=gray)
grid(bx)
finish(fig,'static_error')
