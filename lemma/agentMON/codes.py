"""Rank-2 code planes: T1 = Phi1 and MON on logical-qubit stabilizer codes (no product vector in range).
usage: python3 -I codes.py  -> codes.out"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
from functools import reduce
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1., -1]).astype(complex); Y = 1j*X@Z
PM = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}
def pauli(s): return reduce(np.kron, [PM[c] for c in s])
def codespace(gens):
    n = len(gens[0]); P = np.eye(2**n, dtype=complex)
    for g in gens: P = P @ (np.eye(2**n) + pauli(g))/2
    w, v = np.linalg.eigh(P); return v[:, w > .5]
CODES = {
 '[[5,1,3]]': ['XZZXI', 'IXZZX', 'XIXZZ', 'ZXIXZ'],
 '[[7,1,3]] Steane': ['IIIXXXX', 'IXXIIXX', 'XIXIXIX', 'IIIZZZZ', 'IZZIIZZ', 'ZIZIZIZ'],
 '[[9,1,3]] Shor': ['ZZIIIIIII', 'IZZIIIIII', 'IIIZZIIII', 'IIIIZZIII', 'IIIIIIZZI', 'IIIIIIIZZ', 'XXXXXXIII', 'IIIXXXXXX'],
 '[[4,2,2]] sub': ['XXXX', 'ZZZZ', 'XXII'],   # 2-dim subspace of [[4,2,2]] (fix one logical)
 '[[6,1,3]]-like (5,1,3)+ancilla Bell': None,
}
def report(name, U, n, d=2):
    out = []
    for a in [0.5, 0.7, 0.9, 1.0]:
        V = weighted(U, [a, 1-a]); P = agg(pat(V, n, d), n)
        out.append(f'a={a}: Phi1={Phi1(P, n):+.6f} MON={MON(P, n, d):+.6f}')
    print(f'{name:22s} n={n}: ' + ' | '.join(out), flush=True)
for name, g in CODES.items():
    if g is None: continue
    U = codespace(g); assert U.shape[1] == 2, (name, U.shape)
    report(name, U, len(g[0]))
# [[5,1,3]] code tensored with a Bell pair / product spectators
U = codespace(CODES['[[5,1,3]]'])
bell = (ket([0, 0], 2)+ket([1, 1], 2))/2**.5
report('[[5,1,3]] (x) Bell', np.stack([np.kron(U[:, k], bell) for k in range(2)], 1), 7)
report('[[5,1,3]] (x) |0>', np.stack([np.kron(U[:, k], ket([0], 2)) for k in range(2)], 1), 6)
# concatenated-ish: random LU of Steane
rng = np.random.default_rng(0)
U = codespace(CODES['[[7,1,3]] Steane'])
Lu = reduce(np.kron, [np.linalg.qr(rng.standard_normal((2, 2))+1j*rng.standard_normal((2, 2)))[0] for _ in range(7)])
report('Steane random LU', Lu@U, 7)
