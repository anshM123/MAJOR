"""Validation: physical moments satisfy every constraint and the objective equals q_k(t, C)."""
import itertools, sys, time
import numpy as np
import relax, rep

def qk(C, d, k, t):
    T = C.reshape((d,) * (2 * k))
    tot = 0.0
    for J in itertools.product([0, 1], repeat=k):
        X = T
        # trace copies in J
        kept = [i for i in range(k) if not J[i]]
        idx_in = list(range(k)) + [k + i for i in range(k)]
        letters = 'abcdefghijklmnop'
        sub_in = [letters[i] for i in range(k)] + [letters[i] if J[i] else letters[k + i] for i in range(k)]
        sub_out = [letters[i] for i in kept] + [letters[k + i] for i in kept]
        X = np.einsum(''.join(sub_in) + '->' + ''.join(sub_out), T)
        tot += (-t) ** sum(J) * np.sum(np.abs(X) ** 2)
    return tot

def random_pair(ns, rng):
    H = int(np.prod(ns[:-1]))
    A = rng.normal(size=(H, 2)) + 1j * rng.normal(size=(H, 2))
    A, _ = np.linalg.qr(A)
    a = (A / np.sqrt(2)).reshape(ns)
    b = rng.normal(size=(H, 2)) + 1j * rng.normal(size=(H, 2))
    b = (b / np.linalg.norm(b)).reshape(ns)
    return a, b

if __name__ == "__main__":
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    d = 3
    ns = (d,) * k + (2,)
    t0 = time.time()
    gcs = relax.all_gram_classes(4, [(), (3,), (2, 3)])
    R = relax.Relaxation(ns, 4, gram_classes=gcs, t=0.5)
    print('built', time.time() - t0, 'shape', R.shape)
    rng = np.random.default_rng(1)
    for trial in range(3):
        a, b = random_pair(ns, rng)
        X, m = R.physical(a, b)
        H = int(np.prod(ns[:-1]))
        C = a.reshape(H, 2) @ b.reshape(H, 2).conj().T
        q = qk(C, d, k, 0.5)
        print('obj', R.objective(X), 'q', q, '|C|^2', np.sum(abs(C) ** 2), 'tau', np.sum(R.tauvec * X['aaab']))
        for fam in R.fams:
            print('  inv', fam, np.abs(R.proj_inv_family(fam, X[fam]) - X[fam]).max())
        for fam in R.m_fams:
            print('  inv3', fam, np.abs(R.proj_inv_3(fam, m[fam]) - m[fam]).max())
        for kind, fam, mats, g in R.eqs:
            v = relax.apply_kron(mats, X[fam])
            if kind == 'marg':
                v = v - m[g]
            print('  eq', kind, fam, g, np.abs(v).max())
        for g in R.gram:
            Ys = R.gram_forward(g, X)
            mn = R.gram_project(g, Ys, return_min=True)
            print('  gram', g['F'], g['rows'], 'min eig', mn)
