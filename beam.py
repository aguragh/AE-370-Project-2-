"""Cubic Hermite beam. Each node stores displacement then physical slope."""
import numpy as np
from scipy.sparse import lil_matrix
from scipy.linalg import eigh
from params import E, L, rho, b, thickness


def shape(s, dx):
    N = np.array([1-3*s**2+2*s**3, dx*s*(1-s)**2,
                  3*s**2-2*s**3, dx*(s**3-s**2)])
    Nxx = np.array([12*s-6, dx*(6*s-4), 6-12*s, dx*(6*s-2)])/dx**2
    return N, Nxx


def assemble(n, r):
    """Return free-node mass, stiffness and base load weights."""
    if n < 1 or not 0 < r <= 1:
        raise ValueError("Use a positive element count and 0 < r <= 1.")
    dx = L/n
    size = 2*(n+1)
    M = lil_matrix((size, size))
    K = lil_matrix((size, size))
    g = np.zeros(size)
    points, weights = np.polynomial.legendre.leggauss(4)
    for j in range(n):
        Me, Ke, ge = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros(4)
        for p, weight in zip(points, weights):
            s = (p+1)/2
            N, Nxx = shape(s, dx)
            h = thickness((j+s)*dx, r)
            mu, EI = rho*b*h, E*b*h**3/12
            weight *= dx/2
            Me += weight*mu*np.outer(N, N)
            Ke += weight*EI*np.outer(Nxx, Nxx)
            ge += weight*mu*N
        ix = slice(2*j, 2*j+4)
        M[ix, ix] += Me
        K[ix, ix] += Ke
        g[ix] += ge
    return M.tocsc()[2:, 2:], K.tocsc()[2:, 2:], g[2:]


def modes(M, K):
    eig, phi = eigh(K.toarray(), M.toarray())
    if eig[0] <= 0:
        raise ValueError("Nonpositive frequency: check clamp and section.")
    return np.sqrt(eig), phi
