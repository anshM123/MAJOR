"""Feasibility of a genuine strongly balanced projector for the full exact relaxation of cert_rep3.py
(N = 4: random complex plane of the [[4,2,2]]_3 code; N = 3: span{g,h} rotated).  Checks every equality,
inequality and PSD block, and that the objective equals q_N computed by partial traces."""
import itertools, sys, numpy as np
from fractions import Fraction as Fr
import rep3 as R, cert_rep3 as C, sitealg as S
from qtools_local import q_dense

def plane(N, rng):
    if N == 4:
        X = S.X1(); Z = S.Z1()
        kr = lambda *ms: __import__('functools').reduce(np.kron, ms)
        SX = kr(X, X, X, X); SZ = kr(Z, Z, Z @ Z, Z @ Z)
        P = sum(np.linalg.matrix_power(SX, a) for a in range(3)) / 3 @ (sum(np.linalg.matrix_power(SZ, b) for b in range(3)) / 3)
        ev, V = np.linalg.eigh((P + P.conj().T) / 2); code = V[:, ev > 0.5]
    else:
        cw = []
        for j in range(3):
            v = np.zeros(27)
            for k in range(3): v[9 * k + 3 * ((k + j) % 3) + (k + 2 * j) % 3] = 1
            cw.append(v / np.sqrt(3))
        code = np.array(cw).T
    Q, _ = np.linalg.qr(code @ (rng.standard_normal((code.shape[1], 2)) + 1j * rng.standard_normal((code.shape[1], 2))))
    return Q @ Q.conj().T

N = int(sys.argv[1])
rng = np.random.default_rng(1)
Pi = plane(N, rng)
md, n, eqs, ineq, cobj, blocks = C.build(N, ['Z', 'cap', 'PT', 'PTcap', 'COV', 'COVcap'])
Ts = np.zeros(md.M, complex); cnt = np.zeros(md.M)
for taus in itertools.product(R.PERMS, repeat=N):
    k = md.vec(md.counts_of(taus)); Ts[k] += R.T_explicit(Pi, N, taus); cnt[k] += 1
T = (Ts / cnt).real
T = (T + T[md.inv_map()]) / 2
# enumerators
labs = list(itertools.product(S.LAB, repeat=N))
A = np.zeros(N + 1)
for lab in labs:
    Dm = np.array([[1.0 + 0j]])
    for a in lab:
        Dm = np.kron(Dm, S.DM[S.idx(a)])
    A[sum(1 for a in lab if a != (0, 0))] += abs(np.trace(Pi @ Dm)) ** 2 / 4
x = np.concatenate([T, A])
ev = lambda d: sum(float(c) * x[k] for k, c in d.items())
print('max |equality residual|', max(abs(ev(d) - float(b)) for d, b in eqs))
print('min inequality', min(ev(d) for d in ineq))
mn = 0
for nm, info, ent, L in blocks:
    s = len(ent)
    F = [[C.apply_L(ent[a][b], L) for b in range(s)] for a in range(s)]
    B = np.array([[ev(F[a][b]) for b in range(s)] for a in range(s)])
    # scale: the block evaluated on |coefficients| (size of the data), so cancellation to ~0 is visible
    scale = max(1e-300, sum(abs(float(c)) * abs(x[k]) for a in range(s) for b in range(s) for k, c in F[a][b].items()))
    e = np.linalg.eigvalsh((B + B.T) / 2).min() / scale
    if e < mn:
        mn = e; worst = (nm, info, np.linalg.eigvalsh((B + B.T) / 2), scale)
print('min block eigenvalue relative to coefficient scale', mn, worst if mn < 0 else '')
print('objective', ev(cobj), ' q_N by partial traces', q_dense(Pi, N).real)
