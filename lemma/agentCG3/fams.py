import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
def ket(s, d=2):
    v = np.zeros(d**len(s)); v[int(s, d)] = 1; return v
def kron(*a):
    out = np.array([1.0])
    for x in a: out = np.kron(out, x)
    return out
e = np.eye(2); phi = (kron(e[0], e[0]) + kron(e[1], e[1])) / np.sqrt(2)
plus = (e[0] + e[1]) / np.sqrt(2)
fams = {
 'onesite': (ket('000'), ket('100'), ket('000'), ket('100')),
 'GHZ': (ket('000'), ket('111'), ket('000'), ket('111')),
 'F2 k(x)Phi': (kron(e[0], phi), kron(e[1], phi), kron(e[0], phi), kron(e[1], phi)),
 'F1': (kron(e[0], phi), kron(e[1], phi), kron(e[0], e[0], e[1]), kron(e[1], e[0], e[1])),
 'recomb': (ket('000'), ket('001'), ket('110'), ket('111')),
 'Bell': (kron(phi, e[0]), kron((kron(e[0], e[1]) + kron(e[1], e[0])) / np.sqrt(2), e[0]), kron((kron(e[0], e[1]) + kron(e[1], e[0])) / np.sqrt(2), e[0]), kron(phi, e[0])),
}
n, d = 3, 2
for name, f in fams.items():
    U, V = frame_np(*f, n, d); P = Pmats(U, V, n)
    g = {S: gval(P[S]) for S in nonempty(n)}
    G1 = sum(g[S] for S in g if len(S) == 1); G2p = sum(g[S] for S in g if len(S) == 2); G3p = g[(0, 1, 2)]
    print(f'{name:12s} singles {[round(g[(j,)],4) for j in range(3)]} pairs {[round(g[S],4) for S in g if len(S)==2]} triple {G3p:.4f} | G1 {G1:.4f} G2 {G1+G2p/2:.4f} G3 {G1+G2p+G3p:.4f}')
