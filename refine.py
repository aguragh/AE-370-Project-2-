"""Resolve all observed local minima and crossings; no monotonicity assumption."""
from results import case, save, DATA, TAPERS, ProcessPoolExecutor
import numpy as np
import csv
from time import perf_counter


def read(name):
    return np.genfromtxt(DATA/(name+'.csv'),delimiter=',',names=True)


def narrow(r,a,b):
    # Golden-section search on a bracket of one sampled minimum.
    d=(5**.5-1)/2
    left=case(r,b-d*(b-a))
    right=case(r,a+d*(b-a))
    while b-a>2e-7:
        if left['R']<right['R']:
            b,right=right['u'],left
            left=case(r,b-d*(b-a))
        else:
            a,left=left['u'],right
            right=case(r,a+d*(b-a))
    return min(left,right,key=lambda x:x['R'])


def cuts(z,key):
    flag=z[key]>.1
    return np.where(flag[:-1]!=flag[1:])[0]


def refine(z):
    r=z['r'][0]
    out=[]
    for key in ['R','e_qs']:
        for i in cuts(z,key):
            a,b=z['u'][i:i+2]
            for j in range(7):
                mid=(a+b)/2
                if (case(r,mid)[key]>.1)==(z[key][i]>.1):
                    a=mid
                else:
                    b=mid
            for u in [a,b]:
                out.append(dict(metric=key,**case(r,u)))
    loc=np.where((np.diff(z['R'])[:-1]<0)&(np.diff(z['R'])[1:]>0))[0]+1
    minima=[narrow(r,z['u'][i-1],z['u'][i+1]) for i in loc]
    minima.extend([case(r,.25),case(r,4.)])
    return out,minima


if __name__=='__main__':
    start=perf_counter()
    z=read('sweep').reshape(len(TAPERS),-1)
    cuts_out,mins=[],[]
    with ProcessPoolExecutor(7) as pool:
        for c,m in pool.map(refine,z):
            cuts_out.extend(c)
            mins.extend(m)
            print(m[0]['r'],len(c),len(m),round(perf_counter()-start,1),flush=True)
    save('crossings',cuts_out)
    save('minima',mins)
