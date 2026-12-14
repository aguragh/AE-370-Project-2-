"""Boom parameters in SI units; r is tip/root thickness."""
import numpy as np

L, b, hbar, rho, E, D = 2.0, 0.040, 0.012, 2700., 69e9, 0.002
beta = 1.875104068711961
T_uniform = 2*np.pi*L**2/beta**2 * np.sqrt(12*rho/(E*hbar**2))


def thickness(x, r):
    return 2*hbar/(1+r) * (1 - (1-r)*x/L)


def acceleration(t, Tm):
    s = t/Tm
    return np.where((s >= 0) & (s <= 1), 60*D/Tm**2*s*(1-s)*(1-2*s), 0.)


