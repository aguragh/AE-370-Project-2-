"""Trapezoidal rule for M d_tt + K d = -g a. All states relative to clamp."""
import numpy as np
from scipy.sparse.linalg import splu


def energy_norm(z, M, K):
    d, v = np.split(z, 2, axis=-1)
    return np.sqrt(np.sum(d*(K@d.T).T+v*(M@v.T).T, axis=-1))


def segment(M, K, g, dt, accel, initial=None):
    """Return one row per endpoint, including the supplied starting state."""
    if dt <= 0 or len(accel) < 2:
        raise ValueError("Need positive dt and at least two load values.")
    m = len(g)
    y = np.zeros((len(accel), 2*m))
    if initial is not None:
        y[0] = initial
    solve = splu(M + dt**2*K/4, permc_spec="NATURAL").solve
    for k, avg in enumerate((accel[1:]+accel[:-1])/2):
        d, v = y[k, :m], y[k, m:]
        dv = solve(-dt*(g*avg + K@(d+0.5*dt*v)))
        y[k+1, :m] = d + dt*(v+0.5*dv)
        y[k+1, m:] = v + dv
    return y
