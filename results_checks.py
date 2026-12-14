"""Independent mesh/time changes at cutoffs and low residual candidates."""
import csv
from refine import read
from results import case, save, DATA, TAPERS, ProcessPoolExecutor
from time import perf_counter


def test(job):
    r,u,label=job
    a=case(r,u)
    rows=[]
    for key,n,k,cycles in [('base',24,1,5),('mesh',48,1,5),('time',24,2,5),
                           ('both',48,2,5),('long',24,1,10)]:
        if key=='long' and label not in ('example','minimum'): continue
        v=a if key=='base' else case(r,u,n,4096*k,cycles,(a['nm']*k,a['no']*k*cycles//5))
        rows.append(dict(label=label,test=key,**v,dR=v['R']-a['R'],dS=v['S']/a['S']-1,
                         de=v['e_qs']-a['e_qs']))
    return rows


def confirm(pair):
    r,key,lo,hi=pair
    # Start outside the narrow base bracket to allow for a shifted crossing.
    a,b=lo-.002,hi+.002
    def evaluate(u):
        return case(r,u,48,8192)[key]-.10
    assert evaluate(a)*evaluate(b)<0
    while b-a>.0001:
        mid=(a+b)/2
        if (evaluate(mid)>0)==(key=='R'): a=mid
        else: b=mid
    return dict(r=r,metric=key,lo=lo,hi=hi,fine_lo=a,fine_hi=b,
                lower=min(a,lo),upper=max(b,hi))


if __name__=='__main__':
    start=perf_counter()
    with (DATA/'crossings.csv').open() as f:
        raw=list(csv.DictReader(f))
    pairs=[(float(a['r']),a['metric'],float(a['u']),float(b['u']))
           for a,b in zip(raw[::2],raw[1::2])]
    jobs=[(r,u,key) for r,key,a,b in pairs for u in (a,b)]
    m=read('minima')
    for r in TAPERS:
        t=m[m['r']==r]
        for a in t[t['R']<.01]:
            jobs.append((r,a['u'],'minimum' if a['R']==min(t['R']) else 'dip'))
    jobs.extend((r,u,'example') for r in (.4,.7,1.) for u in (.25,1.,1.2,1.8375,4.))
    jobs.extend((r,u,'short') for r in (1.,.675,.725,.75,.775,.8,.85,.9) for u in (.3,))
    jobs.extend([(0.925,1.05,'extreme'),(.425,.25,'extreme'),(.975,.25,'extreme')])
    with ProcessPoolExecutor(7) as pool:
        save('sensitivity',[a for group in pool.map(test,jobs) for a in group])
        print('Cases checked:',len(jobs),perf_counter()-start,flush=True)
        save('boundaries',list(pool.map(confirm,pairs)))
    print('Check time',perf_counter()-start)
