"""All tapers: report numerical brackets plus the minimum selected by the search."""
from summarize_results import typed,read,categories
from results import save,TAPERS
from params import T_uniform
import numpy as np


def summary():
    margins=typed('margins')
    tests=typed('sensitivity')
    rows=[]
    for r in TAPERS:
        a=tests[(tests['r']==r)&(tests['label']=='minimum')]
        m=margins[margins['r']==r]
        q=m[m['metric']=='R']['Tm']
        e=m[m['metric']=='e_qs']['Tm']
        z=a[a['test']=='both'][0]
        rows.append(dict(r=r,T1=z['T1'],quiet_lo=q.min(),quiet_hi=q.max(),
                         quiet_width=4*T_uniform-q.max(),best_u=z['u'],best_T=z['Tm'],
                         best_R=z['R'],best_nm=z['R']*2e6,qs_lo=e.min(),qs_hi=e.max()))
    save('design_summary',rows)
    z=read('sweep').reshape(len(TAPERS),-1)
    s=(z['S_free']-z['S_move'])/z['S']
    print('After, before, close:',(s>.01).sum(),(s<-.01).sum(),(abs(s)<=.01).sum())
    print('Cases below vibration threshold:', (z['R']<=.10).sum())
    print('Smallest signed discrepancy at low vibration:',z['e_qs'][z['R']<=.1].min())
    print('Classes: close, both down, only R down, only S down, both up',
          np.bincount(categories(z).ravel()))
    for k in ['mesh','time','both','long']:
        a=tests[tests['test']==k]
        print(k,'changes at R and e thresholds:',
              sum((a['R']<=.1)!=((a['R']-a['dR'])<=.1)),
              sum((a['e_qs']>.1)!=((a['e_qs']-a['de'])>.1)))


if __name__=='__main__':
    summary()
