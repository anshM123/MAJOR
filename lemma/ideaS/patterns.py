#!/usr/bin/env python3
"""Task 3: are k-copy minimisers products of one-copy minimisers?
(a) product-ness of saved minimisers: max fidelity of p (and q) with product states.
(b) product seeds built from the k=1 KF2 minimiser (bases u,v of p1,q1), local search from them.
"""
import numpy as np, sys, os, json
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ideas import Setup, orth, planes_to_x, objective, d

def prod_vec(x, k):
    v = np.ones(1, dtype=complex)
    for s in range(k):
        y = x[2*d*s:2*d*s+d] + 1j*x[2*d*s+d:2*d*(s+1)]
        v = np.kron(v, y/np.linalg.norm(y))
    return v

def max_prod_overlap(P, k, rng, restarts=6):
    """max over product unit v of ||P v||^2, P an N x m isometry (columns = basis)."""
    f = lambda x: -np.linalg.norm(P.conj().T @ prod_vec(x, k))**2
    best = 0.0; bestv = None
    for _ in range(restarts):
        r = minimize(f, rng.standard_normal(2*d*k), method='BFGS')
        if -r.fun > best:
            best, bestv = -r.fun, prod_vec(r.x, k)
    return best, bestv

def plane_product_report(A, k, rng):
    m1, v1 = max_prod_overlap(A, k, rng)
    # orthogonal complement of v1 inside the plane
    u = A - np.outer(v1, v1.conj() @ A)
    w = u[:, np.argmax(np.linalg.norm(u, axis=0))]
    w = w/np.linalg.norm(w)
    m2, _ = max_prod_overlap(w[:, None], k, rng)
    return dict(max_prod_fidelity=float(m1), complement_max_prod=float(m2))

def k1_minimiser():
    z = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'KF2_k1_t0.5_sweep_min.npz'))
    return z['A'], z['B']

def product_seeds(A1, B1, k, n, rng):
    seeds = []
    for _ in range(n):
        cols = []
        for M in (A1, B1):
            vs = []
            for _j in range(2):
                v = np.ones(1, dtype=complex)
                for _s in range(k):
                    c = rng.integers(2)
                    v = np.kron(v, M[:, c])
                vs.append(v/np.linalg.norm(v))
            cols.append(np.array(vs).T)
        seeds.append(cols)
    return seeds

if __name__ == '__main__':
    k = int(sys.argv[1]); mode = sys.argv[2]; nseeds = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    rng = np.random.default_rng(7)
    out = {}
    # (a) product-ness of the saved global minimiser for this (k, mode)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', f'{mode}_k{k}_t0.5_main_min.npz')
    if not os.path.exists(fn):
        fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', f'{mode}_k{k}_t0.5_sweep_min.npz')
    z = np.load(fn)
    out['minimiser_file'] = fn
    out['minimiser_spec'] = [float(v) for v in z['ev']]
    out['minimiser_p_product'] = plane_product_report(z['A'], k, rng)
    out['minimiser_q_product'] = plane_product_report(z['B'], k, rng)
    # (b) product seeds from k=1 minimiser
    A1, B1 = k1_minimiser()
    S = Setup(k, 0.5); N = S.N
    f = lambda x: objective(np.linalg.eigvalsh(S.gram(orth(x[:4*N], N), orth(x[4*N:], N))), mode, k)
    vals = []
    for A, B in product_seeds(A1, B1, k, nseeds, rng):
        x0 = planes_to_x(A, B)
        if abs(np.linalg.det(A.conj().T @ A)) < 1e-8 or abs(np.linalg.det(B.conj().T @ B)) < 1e-8:
            continue
        r = minimize(f, x0, method='L-BFGS-B', options={'maxiter': 3000})
        Ar, Br = orth(r.x[:4*N], N), orth(r.x[4*N:], N)
        ev = np.linalg.eigvalsh(S.gram(Ar, Br))
        vals.append(float(objective(ev, mode, k)))
    out['product_seed_local_min_values'] = sorted(vals)
    out['product_seed_best'] = min(vals) if vals else None
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results',
                                     f'patterns_{mode}_k{k}.json'), 'w'), indent=1)
