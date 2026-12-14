"""Run all Section 2 and 3 checks. No outside ODE solver or FE library."""
import argparse
import csv
import json
import numpy as np
from scipy.sparse.linalg import splu
from beam import assemble, modes, shape
from params import L, E, rho, hbar, b, T_uniform, D, acceleration
from integrator import segment, energy_norm
from simulate import run
from reference import curvature, static_w, reference_at_stop
from grid_checks import DATA, study


def save(name, rows):
    with (DATA/(name+'.csv')).open('w', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def space():
    """Evaluate field errors inside elements, not just at FE nodes."""
    errors, profiles, spectrum = [], [], []
    for r in (1., 0.4):
        for n in (2, 4, 8, 16, 32):
            M, K, g = assemble(n, r)
            for A in [M, K]:
                assert np.allclose(A.toarray(), A.T.toarray())
                np.linalg.cholesky(A.toarray())
            w, phi = modes(M, K)
            period = 2*np.pi/w[0]
            spectrum.append(dict(r=r,n=n,T1=period,omega_max=w[-1],rk4=np.sqrt(8)/w[-1]))
            d = np.r_[0.,0.,splu(K).solve(-g)]
            dx = L/n
            z, wt = np.polynomial.legendre.leggauss(10)
            N, C = [np.array(rows) for rows in zip(*(shape(s,dx) for s in (z+1)/2))]
            x = (np.arange(n)[:,None]+(z+1)/2)*dx
            local = np.stack([d[2*i:2*i+4] for i in range(n)])
            fe, kc = local@N.T, local@C.T
            if r == 1:
                exact = -rho*x**2*(6*L**2-4*L*x+x*x)/(2*E*hbar**2)
            else:
                exact = static_w(x,r)
                assert np.max(abs(exact-static_w(x,r,64))) < 1e-15
            k = curvature(x,r)
            def relative(y, ref, weight):
                return np.sqrt(np.sum(wt*weight*(y-ref)**2)/np.sum(wt*weight*ref**2))
            h = 2*hbar/(1+r)*(1-(1-r)*x/L)
            errors.append(dict(r=r,n=n,dx=dx,disp=relative(fe,exact,h),
                               bend=relative(kc,k,h**3),tip=d[-2],T1=period))
            if n == 4 and r == 0.4:
                for i in range(n):
                    for s in np.linspace(0,1,41):
                        xx = (i+s)*dx
                        N0, C0 = shape(s,dx)
                        profiles.append(dict(x=xx,w=N0@local[i],ref=static_w(xx,r),
                                             k=C0@local[i],kref=curvature(xx,r)))
    save('spatial',errors)
    save('profile',profiles)
    save('spectrum',spectrum)
    return errors


def time_order():
    """Free vibration over a full fundamental period: displacement AND velocity."""
    M,K,g = assemble(16,0.4)
    w, phi = modes(M,K)
    d = phi[:,0]*D/phi[-2,0]
    rows = []
    for count in (20,40,80,160,320,640):
        dt = 2*np.pi/(count*w[0])
        y = segment(M,K,g,dt,np.zeros(count+1),np.r_[d,0*d])
        phase = np.linspace(0,2*np.pi,count+1)[:,None]
        ref = np.hstack((np.cos(phase)*d, -w[0]*np.sin(phase)*d))
        err = energy_norm(y-ref,M,K)/energy_norm(ref[0],M,K)
        rows.append(dict(steps=count,dt=dt,error=np.max(err)))
    save('temporal',rows)
    return rows


def pulse():
    rows = []
    for nm in (100,200,400,800,1600,3200):
        a,t,y,M,K,g = run(16,0.4,1, nm, history=True, counts=(nm,5*nm))
        w, phi = modes(M,K)
        ref = reference_at_stop(w,phi,g,T_uniform)
        diff = y[nm]-ref
        d0, de = ref[:len(g)], diff[:len(g)]
        energy = energy_norm(y,M,K)**2/2
        drift = np.max(abs(energy[nm:]/energy[nm]-1))
        rows.append(dict(nm=nm,disp=np.sqrt((de@(M@de))/(d0@(M@d0))),
                         state=energy_norm(diff,M,K)/energy_norm(ref,M,K),
                         drift=drift,R=a['R'],S=a['S']))
    save('pulse',rows)
    # Independent endpoint work sum, no acceleration from the step routine.
    s = t/T_uniform
    ab = np.where(s<1,D/T_uniform**2*(60*s-180*s*s+120*s**3),0)
    work = np.r_[0,np.cumsum(-np.diff(y[:,:len(g)],axis=0)@g*(ab[1:]+ab[:-1])/2)]
    balance = (energy-work)/energy.max()
    save('energy',[dict(t=t[i],energy=energy[i],work=work[i],defect=balance[i])
                   for i in range(len(t))])
    rest = segment(M,K,g,0.001,np.zeros(1001))
    return rows, float(np.max(abs(balance))), float(np.max(abs(rest)))


def order(rows, key):
    return np.log2(rows[-2][key]/rows[-1][key])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true',help='omit the grid study')
    quick = parser.parse_args().quick
    spatial = space()
    temporal = time_order()
    pilot, work, rest = pulse()
    metrics = dict(work_balance=work, zero=rest, p_time=order(temporal,'error'),
                   max_drift=max(row['drift'] for row in pilot))
    for r in (1.,0.4):
        rows = [e for e in spatial if e['r']==r]
        for key in ('disp','bend'):
            metrics[f'p_{key}_{r}'] = order(rows,key)
    (DATA/'verification_metrics.json').write_text(json.dumps(metrics,indent=2))
    print(metrics,flush=True)
    assert rest == 0 and work < 1e-8 and metrics['max_drift'] < 1e-8
    assert abs(metrics['p_time']-2) < 0.05 and pilot[-1]['state'] < 0.001
    assert abs(spatial[4]['T1']/T_uniform-1) < 1e-6
    for r in (1.,0.4):
        assert abs(metrics[f'p_disp_{r}']-4) < 0.2
        assert abs(metrics[f'p_bend_{r}']-2) < 0.1
    if not quick:
        study()


if __name__ == '__main__':
    main()
