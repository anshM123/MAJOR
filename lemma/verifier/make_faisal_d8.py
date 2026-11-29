#!/usr/bin/env python3
"""Build verifier inputs for Faisal's d=8 certificate (arXiv:2611.34921, App. A).

L and M are given by their defining formulas (1); their Choi matrices are obtained by
applying the maps to matrix units. Q = (1/40) sum_pi m_pi B_pi with B_pi the partial
transpose on the second system of the permutation operator U_pi, as in Appendix A.
Writes examples/faisal_d8.json (the certificate) and examples/faisal_d8_broken.json
(one diagonal entry of Q perturbed by 1/40).
"""
import itertools
import json
import os
from fractions import Fraction

import numpy as np

D = 8
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "examples")

# Appendix A coefficients, in the order of permutations sorted lexicographically by (pi(1),...,pi(4)).
M_COEF = [88, 77, 16, 24, 24, 16, 380, 40,
          -288, 128, -525, 760, -288, -525,
          884, -876, 612, -756, 128, 760,
          -876, 2060, -756, -172]
assert len(M_COEF) == 24


def L_map(X):
    # L(X) = 5 Tr(X) I - 3 X^T
    return 5 * np.trace(X) * np.eye(D, dtype=np.int64) - 3 * X.T


def M_map(X):
    # M(X) = 18 Tr(X) I + 37 X
    return 18 * np.trace(X) * np.eye(D, dtype=np.int64) + 37 * X


def choi_by_definition(Lam):
    """J[(a,al),(a2,al2)] = <al| Lam(|a><a2|) |al2>."""
    J = np.zeros((D * D, D * D), dtype=np.int64)
    for a in range(D):
        for a2 in range(D):
            E = np.zeros((D, D), dtype=np.int64)
            E[a, a2] = 1
            Y = Lam(E)
            for al in range(D):
                for al2 in range(D):
                    J[a * D + al, a2 * D + al2] = Y[al, al2]
    return J


def sparse_entries(A):
    rows, cols = np.nonzero(A)
    out = []
    for r, c in zip(rows.tolist(), cols.tolist()):
        v = int(A[r, c])
        out.append([r, c, str(Fraction(v))])
    return out


def build_Q():
    """Q = (1/40) sum_pi m_pi B_pi, exact integer numerators over 40."""
    n = D ** 4
    digits = np.stack(np.unravel_index(np.arange(n), (D,) * 4), axis=1)  # (n, 4)
    Qnum = np.zeros((n, n), dtype=np.int64)
    rr = digits[:, None, :]  # row labels r = (r1..r4), shape (n,1,4)
    cc = digits[None, :, :]  # column labels c, shape (1,n,4)
    for coef, pi in zip(M_COEF, itertools.permutations(range(4))):
        # partial transpose on the second system: entry of B_pi at (r, c) is (U_pi) at
        # (r with 2nd label replaced by c_2 ; c with 2nd label replaced by r_2)
        rp = [rr[..., 0], cc[..., 1], rr[..., 2], rr[..., 3]]
        cp = [cc[..., 0], rr[..., 1], cc[..., 2], cc[..., 3]]
        mask = np.ones((n, n), dtype=bool)
        for i in range(4):
            mask &= (rp[i] == cp[pi[i]])
        Qnum += coef * mask.astype(np.int64)
    return Qnum  # Q = Qnum / 40


def to_json_Q(Qnum):
    n = Qnum.shape[0]
    rows, cols = np.nonzero(Qnum)
    entries = []
    for r, c in zip(rows.tolist(), cols.tolist()):
        entries.append([r, c, str(Fraction(int(Qnum[r, c]), 40))])
    return {"shape": [n, n], "entries": entries}


def main():
    JL = choi_by_definition(L_map)
    JM = choi_by_definition(M_map)
    u = [1 if a == b else 0 for a in range(D) for b in range(D)]
    Qnum = build_Q()
    base = {
        "name": "Faisal d=8 certificate (arXiv:2611.34921 App. A), reconstructed from the text",
        "d": D,
        "alpha": "-3/23",
        "L": {"in": D, "out": D, "choi": {"shape": [D * D, D * D], "entries": sparse_entries(JL)}},
        "M": {"in": D, "out": D, "choi": {"shape": [D * D, D * D], "entries": sparse_entries(JM)}},
        "u": [str(x) for x in u],
        "Q": to_json_Q(Qnum),
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "faisal_d8.json"), "w") as fh:
        json.dump(base, fh)

    broken = json.loads(json.dumps(base))
    # perturb one diagonal entry of Q: Q[(0,0,0,0),(0,0,0,0)] += 1/40
    ent = broken["Q"]["entries"]
    hit = [e for e in ent if e[0] == 0 and e[1] == 0]
    if hit:
        val = Fraction(hit[0][2]) + Fraction(1, 40)
        hit[0][2] = str(val)
    else:
        ent.append([0, 0, str(Fraction(1, 40))])
    broken["name"] = "Faisal d=8 certificate with Q[0,0] perturbed by +1/40 (must FAIL)"
    with open(os.path.join(OUT, "faisal_d8_broken.json"), "w") as fh:
        json.dump(broken, fh)
    print("wrote", os.path.join(OUT, "faisal_d8.json"), "and faisal_d8_broken.json")


if __name__ == "__main__":
    main()
