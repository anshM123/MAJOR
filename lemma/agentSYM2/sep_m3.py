"""Separability of Q_3^+ = Q_3 + c P_e (e = vec(P_3)/sqrt10, the unique negative mode of Q_3) for several c."""
import numpy as np, sys
import sepcone as S
from scipy.optimize import linprog

def run_target(m, modify, seed=1, rounds=80):
    rng = np.random.default_rng(seed)
    Q, Cas, S1, D, N = S.build(m)
    V, lab, keys = S.blocks(Q, Cas, S1)
    nb = len(keys); d = np.bincount(lab, minlength=nb); qb = np.array([k[2] for k in keys])
    qb = modify(keys, qb.copy()); r = d * qb
    print('target q per block:', [(k[0], k[1], round(qb[i], 6), int(d[i])) for i, k in enumerate(keys)], flush=True)
    cols = []
    for _ in range(400):
        a = rng.standard_normal(D) + 1j * rng.standard_normal(D); b = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        cols.append(S.profile(np.kron(a / np.linalg.norm(a), b / np.linalg.norm(b)), V, lab, nb))
    for rd in range(rounds):
        A = np.array(cols).T; k = A.shape[1]
        c = np.concatenate([np.zeros(k), np.ones(2 * nb)])
        res = linprog(c, A_eq=np.hstack([A, np.eye(nb), -np.eye(nb)]), b_eq=r, bounds=(0, None), method='highs')
        y = res.eqlin.marginals; Y = (V * y[lab]) @ V.T
        best, bx = S.maximise(Y, D, N, rng)
        if res.fun < 1e-9: print(f'  round {rd}: SEPARABLE (residual {res.fun:.1e})'); return True
        if best <= 1e-9: print(f'  round {rd}: NOT separable; witness value {-(r@y):+.4e}, y={np.round(y,5)}'); return False
        cols.append(S.profile(bx, V, lab, nb))
        for _ in range(5):
            _, bx2 = S.maximise(Y, D, N, rng, starts=3); cols.append(S.profile(bx2, V, lab, nb))
    print('  undecided'); return None

if __name__ == '__main__':
    for cshift in map(float, sys.argv[1:]):
        def mod(keys, qb, c=cshift):
            for i, k in enumerate(keys):
                if k[1] == 0 and k[0] == 3: qb[i] += c
            return qb
        print(f'--- Q_3 + {cshift} P_e'); run_target(3, mod)
