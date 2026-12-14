"""Recheck all small or adverse pairs at doubled resolution in space and time."""
from results import ProcessPoolExecutor, save, case
from plot_data import read,categories
import numpy as np


def refined(pair):
    r,u=pair
    return case(r,u,48,8192)


if __name__=='__main__':
    z=read('sweep').reshape(25,-1)
    cats=categories(z)
    pairs=[(a['r'],a['u']) for a in z[:-1][(cats==0)|(cats==4)]]
    jobs=sorted(set(pairs+[(1.,u) for _,u in pairs]))
    with ProcessPoolExecutor(7) as pool:
        rows=list(pool.map(refined,jobs,chunksize=5))
    save('paired_checks',rows)
    d={(a['r'],a['u']):a for a in rows}
    for label in [0,4]:
        c=[]
        for p in z[:-1][cats==label]:
            a,b=d[p['r'],p['u']],d[1.,p['u']]
            c.append((a['R']-b['R'],a['S']/b['S']-1))
        print(label,len(c),np.min(c,axis=0),np.max(c,axis=0))
