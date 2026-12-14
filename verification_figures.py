"""Render the report figures from saved CSVs; no simulation required."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import T_uniform

ROOT = Path(__file__).resolve().parent
FIG = ROOT/'figures'
FIG.mkdir(exist_ok=True)
blue, red, gray = '#17597c','#ae481d','#545e68'
plt.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':'#233441','legend.frameon':False,
                     'axes.titleweight':'bold','legend.fontsize':8.2,'pdf.fonttype':42})


def read(name):
    return np.genfromtxt(ROOT/'data'/(name+'.csv'),names=True,delimiter=',')


def panels():
    return plt.subplots(1,2,figsize=(7.2,2.65),layout='constrained')


def finish(fig, axes, name):
    for ax in axes:
        ax.grid(color='#dce3e6',lw=.6)
        ax.set_axisbelow(True)
        ax.legend()
    for ext in ['.pdf','.png']:
        fig.savefig(FIG/(name+ext),dpi=260)
    plt.close(fig)


p = read('profile')
fig, axes = panels()
for ax,field,ref,title,unit in zip(axes,['w','k'],['ref','kref'],
        ['(a)  Relative deflection','(b)  Curvature'],['Deflection (mm)',r'Curvature ($10^{-3}$ m$^{-1}$)']):
    if field=='k':
        for j,el in enumerate(np.split(p,4)):
            ax.plot(el['x'],1e6*(el['k']-el['kref']),color=blue,lw=1.6,
                    label='Computed minus exact' if j==0 else None)
            if j:
                ax.axvline(el['x'][0],ls=':',color=gray)
        ax.axhline(0,color=gray,lw=.6)
        ax.set(xlabel='Span position (m)',ylabel=r'Error ($10^{-6}$ m$^{-1}$)',title='(b)  Curvature error')
        ax.margins(y=.24)
        continue
    ax.plot(p['x'],1000*p[ref],color=blue,lw=2,label='Moment integral')
    for i,element in enumerate(np.split(p,4)):
        ax.plot(element['x'],1000*element[field],'--',color=red,lw=1.6,label='4 elements' if i==0 else None)
    ax.set(xlabel='Span position (m)',ylabel=unit,title=title)
finish(fig,axes,'static')

p = read('spatial')
fig, axes = panels()
for ax,key,power,title in zip(axes,['disp','bend'],[4,2],['(a)  Displacement','(b)  Curvature']):
    for r,m,c in [(1,'o',blue),(.4,'s',red)]:
        f = p[p['r']==r]
        ax.loglog(f['dx'],f[key],marker=m,ms=4,color=c,label=f'r = {r:.2f}')
    x = f['dx']
    ax.loglog(x, f[key][-1]*(x/x[-1])**power,ls='--',color=gray,label=f'Slope {power}')
    ax.set(xlabel='Element length (m)',ylabel='Relative error',title=title)
    ax.set_xticks(x,[f'{i:g}' for i in x])
    ax.minorticks_off()
finish(fig,axes,'space')

p = read('temporal')
q = read('pulse')
fig, axes = panels()
ax,bx = axes
ax.loglog(p['dt'],p['error'],'o-',color=blue,label='First mode',ms=4)
ax.loglog(p['dt'],p['error'][0]*(p['dt']/p['dt'][0])**2,'--',color=red,label='Slope 2')
ax.set(title='(a)  Free motion',xlabel='Time step (s)',ylabel='Max. relative state error')
x = T_uniform/q['nm']
bx.loglog(x,q['disp'],'o-',color=blue,label='Displacement',ms=4)
bx.loglog(x,q['state'],'s-',color=red,label='Full state',ms=4)
bx.loglog(x,q['disp'][0]*(x/x[0])**2,'--',color=gray,label='Slope 2')
bx.set(title='(b)  Prescribed move',xlabel='Move time step (s)',ylabel='Relative error at stop')
finish(fig,axes,'time')

p = read('energy')
fig, axes = panels()
ax,bx = axes
ax.plot(p['t'],1e3*p['energy'],color=blue,lw=2.3,label='Energy')
ax.plot(p['t'],1e3*p['work'],color=red,ls='--',label='Accumulated work')
ax.set(title='(a)  Forced and free motion',xlabel='Time (s)',ylabel='Energy or work (mJ)')
bx.plot(p['t'],1e12*p['defect'],color=blue,lw=.7,label='Balance residual')
bx.set(title='(b)  Work balance',xlabel='Time (s)',ylabel=r'Normalized residual ($10^{-12}$)')
for a in axes:
    a.axvline(T_uniform,color=gray,ls=':',label='Stop')
finish(fig,axes,'energy')
