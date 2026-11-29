"""Numerical sanity check: for the 1-design-twirl sum certificate at d=3, alpha=-1 (antisymmetric Werner,
1-copy distillable), Lemma 4's conclusion G_n(z) = [[C(uu^T), C(zu^T)],[C(uz^T), C(zz^T)]] >= 0 holds
for random z at n = 1 and n = 2 (C_2 = C (x) C, systems regrouped)."""
import numpy as np, json, sys
from fractions import Fraction
rng = np.random.default_rng(1)
d = 3; al = float(Fraction(sys.argv[1])) if len(sys.argv) > 1 else -1.0
import make_twirl_cert as M
data = M.build(d, Fraction(sys.argv[1]) if len(sys.argv) > 1 else Fraction(-1))
def mat(o):
    A = np.zeros(o['shape']); 
    for i, j, v in o['entries']: A[i, j] = float(Fraction(v))
    return A
KR = [(float(Fraction(t['weight'])), mat(t['L']['kraus'][0]), mat(t['M']['kraus'][0])) for t in data['terms']]
def C1(X):  # X on (A B), d*d
    return sum(w * np.kron(A, B) @ X @ np.kron(A, B).T for w, A, B in KR)
u = np.eye(d).reshape(-1)
print('rho:', np.allclose(C1(np.outer(u, u)), np.eye(9) + al * np.eye(9).reshape(3,3,3,3).transpose(0,1,3,2).reshape(9,9) ))
worst = []
for _ in range(50):
    z = rng.normal(size=9) + 1j * rng.normal(size=9)
    Gm = np.block([[C1(np.outer(u, u)), C1(np.outer(z, u))], [C1(np.outer(u, z.conj())), C1(np.outer(z, z.conj()))]])
    worst.append(np.linalg.eigvalsh(Gm).min())
print('n=1 min eig over 50 random z:', min(worst))
# n=2: Kraus of C (x) C on (A1 B1 A2 B2); regroup to (A1A2, B1B2) only for u_2; here act on A1B1A2B2 ordering
u2 = np.kron(u, u)
def C2(X):
    out = np.zeros((81, 81), complex)
    for w1, A1, B1 in KR:
        K1 = np.kron(A1, B1)
        for w2, A2, B2 in KR:
            K = np.kron(K1, np.kron(A2, B2)); out += w1 * w2 * K @ X @ K.T
    return out
worst = []
for _ in range(2):
    z = rng.normal(size=81) + 1j * rng.normal(size=81)
    Gm = np.block([[C2(np.outer(u2, u2)), C2(np.outer(z, u2))], [C2(np.outer(u2, z.conj())), C2(np.outer(z, z.conj()))]])
    worst.append(np.linalg.eigvalsh((Gm + Gm.conj().T) / 2).min())
print('n=2 min eig over 2 random z:', min(worst))
# distillability witness: Schmidt-rank-2 psi = |01> - |10>, <psi|rho^Gamma|psi>
rho = C1(np.outer(u, u)).real; rG = rho.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9)
psi = np.zeros(9); psi[0] = 1; psi[4] = 1   # |00>+|11>, Schmidt rank 2
print('<psi|rho^Gamma|psi> (negative => 1-distillable):', psi @ rG @ psi)
