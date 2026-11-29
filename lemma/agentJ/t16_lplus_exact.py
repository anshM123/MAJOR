"""Explicit lambda_+ witness at n=2: z = w (x) e (x) vbar + e^{i th} e (x) wbar (x) v,
w=(1,i,0)/sqrt2, e=(0,0,1), v=(0,1,i)/sqrt2 (open site). Real skew J = -i(P_z - P_zbar)."""
import numpy as np, sympy as sp
from qlib import *
w = np.array([1, 1j, 0]) / np.sqrt(2); e = np.array([0, 0, 1.]); v = np.array([0, 1, 1j]) / np.sqrt(2)
for th in [0, 0.3, np.pi / 2, 2.0]:
    z = np.einsum('a,b,c->abc', w, e, v.conj()) + np.exp(1j * th) * np.einsum('a,b,c->abc', e, w.conj(), v)
    print('th', th, 'z^T z =', np.round(np.sum(z * z), 12))
    P = np.multiply.outer(z, z.conj()); J = np.real(-1j * (P - P.conj()))
    s, R = channels(J, 3)
    print('   s =', round(s, 12), ' R eig =', np.round(np.linalg.eigvalsh(R), 12), ' Q3*4 =', round(form(J, 3, (-0.5, 1, 1)), 12),
          ' s+2*4*TrR =', round(s + 8 * np.trace(R), 12))
    # padded to n=3 with real site
    Jp = np.einsum('abcdef,gh->abgcdefh', J, np.outer(e, e))  # insert real site after site 1? keep open last
    Jp = np.multiply.outer(J, np.outer(e, e))  # shape a b c d e f g h -> need reorder: rows a b c g, cols d e f h
    Jp = np.transpose(Jp, (6, 0, 1, 2, 7, 3, 4, 5))  # put real site first
    s4, R4 = channels(Jp, 4); print('   padded n=3: ratio s/(-2TrR) =', s4 / (-2 * np.trace(R4)))
