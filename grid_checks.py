"""Resolution trials at common physical durations. Outputs use SI except MPa."""
import csv
from pathlib import Path
from simulate import run

DATA = Path(__file__).resolve().parent/'data'
DATA.mkdir(exist_ok=True)
CASES = [(r, u) for r in (0.4, 0.7, 1.) for u in (0.25, 1., 4.)]
CASES += [(1., 1.633), (0.4, 1.034), (1., 0.456), (0.4, 0.284), (1., 1.835)]


def study():
    with (DATA/'grid.csv').open('w', newline='') as file:
        writer = None
        for r, u in CASES:
            base = run(24, r, u, 4096)
            nm, no = base['nm'], base['no']
            variants = {'base':base}
            for name, n, k in [('space', 48, 1), ('time', 24, 2), ('both', 48, 2)]:
                variants[name] = run(n, r, u, k*4096, counts=(nm*k, no*k))
            if u in (0.25, 1.835, 1.034, 1.633):
                variants['long'] = run(24, r, u, 4096, cycles=10, counts=(nm, 2*no))
            if r == 1 and u == 0.25:
                for p in (512, 1024, 2048, 16384):
                    variants[str(p)] = run(24, r, u, p)
            for name, v in variants.items():
                row = dict(test=name, **v)
                row.update(dR=abs(v['R']-base['R']), dS=abs(v['S']/base['S']-1),
                           de=abs(v['e_qs']-base['e_qs']))
                if writer is None:
                    writer = csv.DictWriter(file, list(row))
                    writer.writeheader()
                writer.writerow(row)
            file.flush()
            print("Finished grid case:", r, u, flush=True)


if __name__ == '__main__':
    study()
