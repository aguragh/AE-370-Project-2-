"""Independent static and modal comparisons."""
import numpy as np
from params import L, D, E, rho, hbar


def reference_at_stop(omega, modes, g, Tm):
    """Independent modal solution for the cubic acceleration pulse.
    For each oscillator u'' + omega^2 u = P(t), a particular solution is
    P/omega^2 - P''/omega^4. Add free terms to enforce zero initial data.
    """
    amp = -(modes.T @ g)*D/Tm**2
    def particular(s):
        a = 60*s-180*s**2+120*s**3
        ap = 60-360*s+360*s**2
        u = amp*(a/omega**2 - (720*s-360)/(Tm**2*omega**4))
        v = amp*(ap/(Tm*omega**2) - 720/(Tm**3*omega**4))
        return u, v
    u0, v0 = particular(0.)
    u1, v1 = particular(1.)
    c, s = np.cos(omega*Tm), np.sin(omega*Tm)
    return np.r_[modes@(u1-u0*c-v0*s/omega),
                 modes@(v1+omega*u0*s-v0*c)]


def static_peak(r, Tm):
    """Peak root stress in MPa from outboard moment, Eq. (static ratio)."""
    return (3*rho*L**2/hbar)*(10*D/(np.sqrt(3)*Tm**2))*(1+r)*(1+2*r)/6e6


def curvature(x, r):
    """Exact static curvature for +1 m/s^2 base acceleration."""
    c = 2*hbar*(1-r)/((1+r)*L)
    tip = 2*hbar*r/(1+r)
    a = L-x
    return -12*rho*a**2*(tip/2+c*a/6)/(E*(tip+c*a)**3)


def static_w(x, r, order=32):
    """Integrate exact curvature from the root; independent of FE assembly."""
    z, weights = np.polynomial.legendre.leggauss(order)
    u = np.asarray(x)[...,None]*(z+1)/2
    return np.sum(weights*(1-z)*curvature(u, r), axis=-1)*x**2/4
