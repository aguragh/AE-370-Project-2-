"""Check competing stress peaks with a continuous uniform-beam series."""
import numpy as np
from scipy.optimize import brentq
from params import L, hbar, rho, E, T_uniform, D
from simulate import run
from beam import shape
from verification import save


def exact_uniform(t, Tm, count=32):
    """Uniform continuum series: displacement and root stress during free motion.
    Mode shape cosh - cos - eta*(sinh - sin) has squared integral L.
    The spatially uniform load projects onto each mode with factor 2*eta/beta.
    """
    assert np.min(t) >= Tm
    idx = np.arange(1,count+1)
    def root(x):
        return np.cos(x)+1/np.cosh(x)
    beta = np.array([brentq(root,(j-1)*np.pi,j*np.pi) for j in idx])
    eta = (np.cosh(beta)+np.cos(beta))/(np.sinh(beta)+np.sin(beta))
    omega = beta**2/L**2*np.sqrt(E*hbar**2/(12*rho))
    # Integrate cubic pulse against sin(omega*(t-tau))/omega by parts.
    p = omega*Tm
    a = p/2
    transform = 120*np.sin(a)/p**2 + 720*np.cos(a)/p**3 - 1440*np.sin(a)/p**4
    # Integral of (60s-180s^2+120s^3)*sin(p*(s-1/2)) on [0,1].
    amp = D*2*eta/beta*transform/p
    u = amp*np.cos((t[:,None]-Tm/2)*omega)
    return u@(2*(-1.)**(idx+1)), u@(E*hbar*beta**2/L**2/1e6)


def check():
    rows=[]
    for n,p in [(24,4096),(48,8192),(48,16384)]:
        a,t,y,*_ = run(n,1.,.456,p,history=True)
        j = a['nm']
        tip,stress = exact_uniform(t[j:],a['Tm'])
        tip64, stress64 = exact_uniform(t[j:],a["Tm"],64)
        root = y[j:,:2]@(shape(0,L/n)[1][2:]*E*hbar/2e6)
        for label,v in [('FE',root),('series',stress)]:
            for lo,hi in [(0.90,0.92),(1.51,1.54)]:
                ix = np.where((t[j:]>lo)&(t[j:]<hi))[0]
                k = ix[abs(v[ix]).argmax()]
                rows.append(dict(method=label,n=n,steps=p,time=t[j+k],stress=abs(v[k]),
                                 series_tip_change=np.max(abs(tip-tip64))/D,
                                 series_stress_change=np.max(abs(stress-stress64)),
                                 tip_error=np.max(abs(tip-y[j:,2*n-2]))/D,
                                 root_error=np.max(abs(stress-root))/np.max(abs(stress))))
    assert rows[-1]['root_error'] < 0.01 and rows[-1]['tip_error'] < 0.001
    save('peak_check',rows)
    for row in rows:
        print(*row.values())


if __name__=='__main__':
    check()
