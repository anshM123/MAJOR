"""Floating-point checks of the identities recorded in A.md."""
import numpy as np, itertools
from lib import f_direct
rng = np.random.default_rng(3)
def ptrace(C, n, J):
    T = C.reshape([3]*n + [3]*n)
    for i in sorted(J, reverse=True):
        T = np.trace(T, axis1=i, axis2=T.ndim//2 + i)
        n_ = None
    return T
def q(C, n):
    s = 0
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            T = C.reshape([3]*n + [3]*n)
            m = n
            for i in sorted(J, reverse=True):
                T = np.trace(T, axis1=i, axis2=m + i); m -= 1
            s += (-0.5)**k * np.sum(np.abs(T)**2)
    return s
for n in (1, 2, 3):
    u, v = rng.standard_normal(3**n), rng.standard_normal(3**n)
    C = np.outer(u, v) - np.outer(v, u)
    print('n', n, 'q(u^v) - 2 f^-:', q(C, n) - 2*f_direct(u, v, n, -1),
          ' q(uv+vu) - 2 f^+:', q(np.outer(u, v)+np.outer(v, u), n) - 2*f_direct(u, v, n, 1))
# dilation antisym(n+1) <-> projector(n)
w = np.array([1, 1j, 0]) / np.sqrt(2)
for n in (1, 2):
    a = rng.standard_normal(3**n) + 1j*rng.standard_normal(3**n)
    # orthonormalise real/imag parts: make z isotropic & unit
    u, v = a.real, a.imag
    u /= np.linalg.norm(u); v -= (v @ u)*u; v /= np.linalg.norm(v)
    z = u + 1j*v
    zp = np.kron(z, w); up, vp = zp.real, zp.imag
    lhs = q(np.outer(up, vp) - np.outer(vp, up), n+1)
    rhs = q(np.outer(u, u) + np.outer(v, v), n)
    x, y = rng.standard_normal(3**n), rng.standard_normal(3**n)
    e1, e2 = np.eye(3)[0], np.eye(3)[1]
    X, Yv = np.kron(x, e1), np.kron(y, e2)
    l2 = q(np.outer(X, X) - np.outer(Yv, Yv), n+1); r2 = q(np.outer(x, x) + np.outer(y, y), n)
    print('n', n, 'antisym(n+1)/proj(n) =', lhs/rhs, '  sym-indef(n+1)/proj(n) =', l2/r2)
# product formula: z = (x) z_i unit, T = q(u^v)/... compare with (1/2)[2^-n - prod(c_i - 1/2)] * const
for n in (2, 3):
    zs = []
    for i in range(n):
        a = rng.standard_normal(3) + 1j*rng.standard_normal(3); zs.append(a/np.linalg.norm(a))
    z = zs[0]
    for t in zs[1:]: z = np.kron(z, t)
    u, v = z.real, z.imag
    cs = [abs(t @ t)**2 for t in zs]
    pred = 0.5*(0.5**n - np.prod([c - 0.5 for c in cs]))
    print('n', n, 'q(u^v) =', q(np.outer(u, v)-np.outer(v, u), n), ' predicted T_n =', pred)
