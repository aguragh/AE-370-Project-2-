"""One maneuver. Stress in MPa; time in seconds; position in m."""
import numpy as np
from params import D, L, E, thickness, acceleration, T_uniform
from beam import shape, assemble, modes
from integrator import segment
from reference import static_peak


def measure(states, n, r, nm, times):
    """Two-sided element stresses: endpoints and any in-element stationary point."""
    dx = L/n
    h = thickness(np.linspace(0, L, n+1), r)
    R = np.max(np.abs(states[nm:, 2*n-2]))/D
    peak, slope = -1., 0.
    for start in range(0, len(states), 512):
        q = np.pad(states[start:start+512, :2*n], ((0, 0), (2, 0)))
        local = np.stack([q[:, i:i+2*n:2] for i in range(4)], axis=-1)
        left = local @ shape(0., dx)[1]
        right = local @ shape(1., dx)[1]
        # signed stress = A*s**2 + B*s + C for 0 <= s <= 1
        A = E/2*np.diff(h)*(right-left)
        B = E/2*(h[:-1]*(right-left)+np.diff(h)*left)
        C = E/2*h[:-1]*left
        s = np.divide(-B, 2*A, out=np.zeros_like(B), where=(A != 0))
        s = np.clip(s, 0., 1.)
        for positions, values in [(None, C), (1., A+B+C), (s, (A*s+B)*s+C)]:
            i, j = np.unravel_index(np.argmax(abs(values)), values.shape)
            if abs(values[i, j]) > peak:
                peak = abs(values[i, j])
                xi = s[i, j] if positions is s else (positions or 0.)
                x_peak, t_peak = (j+xi)*dx, times[start+i]
        # A slope extremum inside an element has zero curvature.
        z = np.divide(-left, right-left, out=np.zeros_like(left), where=right != left)
        z = np.clip(z, 0., 1.)
        interior = local[:,:,1]+dx*z*(left+z*(right-left)/2)
        slope = max(slope, np.max(abs(interior)), np.max(abs(q[:,1::2])))
    return dict(R=R, S=peak/1e6, x_peak=x_peak, t_peak=t_peak, slope=slope)


def run(n, r, duration, resolution, cycles=5, history=False, counts=None):
    """duration = Tm/T_uniform; resolution = steps per design period.
    Optional counts=(move steps, observation steps) for exact nesting.
    """
    if duration <= 0 or resolution < 1 or cycles <= 0:
        raise ValueError("Positive duration, cycles and resolution required.")
    M, K, g = assemble(n, r)
    omega, _ = modes(M, K)
    T1, Tm = 2*np.pi/omega[0], duration*T_uniform
    nm, no = counts or (int(np.ceil(Tm/T1*resolution)), cycles*resolution)
    move = np.linspace(0, Tm, nm+1)
    obs = np.linspace(0, cycles*T1, no+1)
    forced = segment(M, K, g, Tm/nm, acceleration(move, Tm))
    free = segment(M, K, g, obs[-1]/no, np.zeros_like(obs), forced[-1])
    t = np.r_[move, Tm+obs[1:]]
    y = np.vstack((forced, free[1:]))
    out = measure(y, n, r, nm, t)
    qs = static_peak(r, Tm)
    out.update(n=n, r=r, duration=duration, T1=T1, Tm=Tm, nm=nm, no=no,
               S_qs=qs, e_qs=(out['S']-qs)/out['S'])
    if history:
        return out, t, y, M, K, g
    return out
