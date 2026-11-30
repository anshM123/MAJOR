"""Adversarial test of the basis-average inequality (AVG) on strongly balanced planes:

    F_s(Pi) := 4 q_M(Pi) - sum_{a=0,1,2} q_{M-1}(<a|_s Pi |a>_s)  >= 0 ?     (fixed computational basis at copy s)

Normalised as F / q_M; AVG at a copy whose one-copy contractions are balanced gives r_M >= beta_{M-1}/12.
(Without balance AVG fails at the thin zeros |0^n><0^n| -/+ |1^n><1^n|; compression-notes, 'No basis average'.)
Minimise F over B_M by Riemannian descent from random starts and from the minimisers.
usage: python avg_test.py M s nrand [start files...]
"""
import sys, os, time
import numpy as np
from indlib import *

M, s, nr = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
files = sys.argv[4:]
N = M - 1
E = np.eye(3)


def fg(X):
    q, Y = q_and_phiX(X, M)
    f = 4 * q; G = 16 * Y
    for a in range(3):
        Ma = [mat(X[:, i], M, (s,)) for i in range(2)]
        L = np.stack([E[a] @ Mx[0] for Mx in Ma], 1)
        qa, Ya = q_and_phiL(L, N)
        f -= qa
        for i in range(2):
            # embed 4 * Ya[:, i] back at row a of copy s
            Z = np.zeros((3, 3 ** N)); Z[a] = Ya[:, i]
            G[:, i] -= 4 * unmat(Z, M, (s,), Ma[i][1])
    return f, G


rng = np.random.default_rng(13)
starts = [(f"rand{i}", rng.normal(size=(3 ** M, 2))) for i in range(nr)] + [(os.path.basename(f), np.load(f)) for f in files]
for tag, X0 in starts:
    t0 = time.time()
    X, f, gn = riemannian_min_general(fg, X0, M, iters=400)
    q = q_and_phiX(X, M)[0]
    diag = 4 * q - f
    print(f"M={M} s={s} {tag}: min F = {f:.8f}  (q_M = {q:.6f}, sum_a q_(M-1)(<a|Pi|a>) = {diag:.6f}, 4q/diag = {4*q/diag:.4f}) "
          f"|grad_tan| {gn:.1e} ({time.time()-t0:.0f}s)", flush=True)
