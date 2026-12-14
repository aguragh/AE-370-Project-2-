"""Check the stored refinement results and print the numbers in Section 3."""
import csv
from grid_checks import DATA, CASES

with (DATA/'grid.csv').open() as f:
    rows = [{k:float(v) if k!='test' else v for k,v in a.items()} for a in csv.DictReader(f)]
base = {(a['r'],a['duration']):a for a in rows if a['test']=='base'}
assert set(base)==set(CASES)
for test in ('space','time','both','long'):
    same = [a for a in rows if a['test']==test]
    if test!='long':
        assert len(same)==len(base)
    print(test,len(same),'cases')
    if test != 'long':
        for a in same:
            if a['dR'] > 0.001 or a['dS'] > 0.005 or a['de'] > 0.005:
                print('Refinement tolerance exceeded', a)
    for k in ('dR','dS','de','slope','x_peak'):
        a=max(same,key=lambda v:v[k])
        print(k, '%.7g'%a[k], 'at', a['r'],a['duration'])
    for a in same:
        b=base[a['r'],a['duration']]
        if (a['R']<=0.1)!=(b['R']<=0.1) or (a['e_qs']>0.1)!=(b['e_qs']>0.1):
            print('Classification changed', a)
print('Base maximum slope',max(a['slope'] for a in base.values()))
for a in rows:
    if (a['duration'] in (0.456,0.284,1.835) and a['test'] in ('both','base','long')) or (a['r']==1 and a['duration']==0.25):
        print(a['test'],*(round(a[k],8) for k in ('r','duration','R','S','e_qs','t_peak')))
