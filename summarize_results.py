"""Recreate the summary statistics from the stored CSVs."""
from plot_data import read,typed,categories
from params import T_uniform
import numpy as np
TAPERS=np.round(np.linspace(.4,1,25),3)


def cuts(z,key):
    flag=z[key]>.1
    return np.where(flag[:-1]!=flag[1:])[0]


if __name__=='__main__':
    z=read('sweep').reshape(25,-1)
    for a in z:
        print(a['r'][0],*[a['u'][cuts(a,k)] for k in ['R','e_qs']],a['x_peak'].max(),a['u'][a['S_move']<a['S_free']][-1:],
              'min',a['u'][np.argmin(a['R'])])
    print('T=',T_uniform,'xpeak max',z['x_peak'].max(),'after',np.sum(z['t_peak']>z['Tm']),
          'slope',z['slope'].max(),'classes',np.bincount(categories(z).ravel()))
    for key in ['e_qs','S','R','slope','x_peak']:
        print(key,z.ravel()[np.argmax(z[key])])
    print('coarse/fine crossing counts',[(sum(len(cuts(a[::j],k)) for a in z),k)
                                         for j in [2,1] for k in ['R','e_qs']])


if __name__=='__main__':
    s=typed('sensitivity')
    for key in ('mesh','time','both','long'):
        d=s[s['test']==key]
        print(key,len(d))
        for k in ('dR','dS','de'):
            a=d[abs(d[k]).argmax()]
            print(k, a[k],a['r'],a['u'])
    for r in TAPERS:
        d=s[(s['r']==r)&np.isin(s['label'],['minimum','dip'])]
        a=d[d['label']=='minimum']
        winning=[]
        for key in ['base','mesh','time','both']:
            t=d[d['test']==key]
            winning.append(t['u'][t['R'].argmin()])
        print(r,round(a[0]['u'],6),round(a[0]['Tm'],6),np.round(a['R']*1e6,3),len(set(winning)))
    for a in s[(s['label']=='short')&(s['test']=='both')]:
        print('short',a['r'],a['R'],a['S'])
