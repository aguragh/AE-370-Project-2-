"""Test decision margins on both grids and timing offsets at the best sampled taper."""
from results import case,save,TAPERS,ProcessPoolExecutor
from summarize_results import typed
from params import T_uniform


def margins(b):
    key=b['metric']
    r=b['r']
    a,bhigh=b['lower']-.00025,b['upper']+.00025
    out=[]
    for u in (a,bhigh):
        z=case(r,u)
        for n,k in [(24,1),(48,1),(24,2),(48,2)]:
            v=case(r,u,n,4096*k,counts=(z['nm']*k,z['no']*k))
            out.append(dict(metric=key,**v))
            assert (v[key]>.10)==((u==a)==(key=='R'))
    return out


def jitter(job):
    r,u,delta_ms=job
    return dict(offset_ms=delta_ms,**case(r,u+delta_ms*.001/T_uniform,48,8192))


if __name__=='__main__':
    s=typed('sensitivity')
    t=s[(s['label']=='minimum')&(s['test']=='base')]
    best=t[t['R'].argmin()]
    jobs=[(best['r'],best['u'],j/10) for j in range(-20,21)]
    with ProcessPoolExecutor(7) as pool:
        save('timing',list(pool.map(jitter,jobs)))
        save('margins',[a for group in pool.map(margins,typed('boundaries')) for a in group])
