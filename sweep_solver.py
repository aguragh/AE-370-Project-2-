"""Optional C acceleration of the same trapezoidal update, with band storage."""
import ctypes as ct
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import cholesky_banded
from params import L,D,E,thickness,acceleration,T_uniform
from beam import assemble,modes
from reference import static_peak

binary = Path(__file__).resolve().with_name('fast.so')
if not binary.exists():
    advance = None
else:
    lib = ct.CDLL(str(Path(__file__).resolve().with_name('fast.so')))
    advance = lib.advance
    advance.restype = None
    advance.argtypes = [ct.c_int]*2+[ct.c_double]*2+[ct.c_int]+[ct.c_double]*2+[
        np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')]*7
    
    
def bands(a):
    return np.stack([np.pad(a.diagonal(-i),(0,i)) for i in range(4)])


def pack(a):
    # shift the jth subdiagonal to the row where it acts
    return np.column_stack([np.roll(row,j) for j,row in enumerate(a)])


@lru_cache(None)
def system(n,r):
    M,K,g = assemble(n,r)
    T = 2*np.pi/modes(M,K)[0][0]
    return T,bands(M),bands(K),pack(bands(K)),g,thickness(np.linspace(0,L,n+1),r)


def case(r,u,n=24,P=4096,cycles=5,counts=None):
    if advance is None:
        # Portable alternative, using the original Section 3 Python loop.
        from simulate import run,measure
        v,t,y,*_ = run(n,r,u,P,cycles,history=True,counts=counts)
        j = v['nm']
        move = measure(y[:j+1],n,r,j,t[:j+1])['S']
        free = measure(y[j:],n,r,0,t[j:])['S']
        return dict(r=r,u=u,n=n,P=P,cycles=cycles,nm=j,no=v['no'],T1=v['T1'],
                    Tm=v['Tm'],R=v['R'],S=v['S'],x_peak=v['x_peak'],t_peak=v['t_peak'],
                    S_move=move,S_free=free,slope=v['slope'],S_qs=v['S_qs'],e_qs=v['e_qs'])
    T,M,K,k,g,h = system(n,r)
    tm = u*T_uniform
    nm,no = counts or (int(np.ceil(P*tm/T)),cycles*P)
    state = np.zeros(4*n+2)
    out = np.zeros(8)
    for free,(nt,dt,offset) in enumerate(((nm,tm/nm,0.),(no,cycles*T/no,tm))):
        a = np.zeros(no+1) if free else acceleration(np.linspace(0,tm,nm+1),tm)
        factor = cholesky_banded(M+dt**2*K/4,lower=True)
        factor[0] = 1/factor[0]
        advance(n,nt,dt,offset,free,L/n,E,h,g,a,k,pack(factor),state,out)
    if not np.isfinite(state).all():
        raise ArithmeticError('Non-finite solution')
    out[[0,3]] *= E/2e6
    S,x,t = out[:3] if out[0]>=out[3] else out[3:6]
    qs = static_peak(r,tm)
    return dict(r=r,u=u,n=n,P=P,cycles=cycles,nm=nm,no=no,T1=T,Tm=tm,R=out[6]/D,
                S=S,x_peak=x,t_peak=t,S_move=out[0],S_free=out[3],slope=out[7],
                S_qs=qs,e_qs=1-qs/S)
