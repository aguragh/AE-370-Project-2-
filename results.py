"""Run the parameter study after completing verification. See README."""
from pathlib import Path
import csv
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter
import numpy as np
from sweep_solver import case

DATA=Path(__file__).resolve().parent/'data'
TAPERS=np.round(np.linspace(.4,1,25),3)


def save(name,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as file:
        writer=csv.DictWriter(file,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def compare():
    with (DATA/'grid.csv').open() as file:
        checks=[a for a in csv.DictReader(file) if a['test']=='base']
    rows=[]
    for row in checks:
        r,u=float(row['r']),float(row['duration'])
        a=case(r,u)
        rows.append(dict(r=r,u=u,**{key:abs(a[key]-float(row[key])) for key in
                                     ['R','S','slope','t_peak','x_peak']}))
    assert len(rows)==14
    for key in rows[0]:
        print(key,max(a[key] for a in rows),flush=True)
    assert all(a['R']<1e-7 and a['S']<1e-7 for a in rows)
    save('solver_comparison',rows)


def sweep(r):
    return [case(r,round(.25+i*.0125,6)) for i in range(301)]


if __name__=='__main__':
    start=perf_counter()
    compare()
    rows=[]
    with ProcessPoolExecutor(7) as pool:
        for group in pool.map(sweep,TAPERS):
            rows.extend(group)
            print(group[0]['r'],len(rows),round(perf_counter()-start,1),flush=True)
    save('sweep',rows)
