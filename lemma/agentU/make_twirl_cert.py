"""Exact unflagged sum-of-products certificate for ANY Werner state rho(d, alpha), d >= 2, -1 <= alpha <= 1.
C = E o T,   T(X) = (1/|G|) sum_{V in G} (V (x) V) X (V (x) V)^T,   G = {diag signs} x {cyclic shifts}  (real 1-design),
             E(X) = sum_k w_k (I (x) B_k) X (I (x) B_k)^T,  with sum_k w_k psi_k psi_k^T = I + alpha F,  psi_k = (I (x) B_k) u.
So C = sum_{V,k} (w_k/|G|)  Ad(V) (x) Ad(B_k V)   (separable),  C(uu^T) = I + alpha F,
and S(X) = (u^T X u / d^2) (I + alpha F), whose Choi matrix is Q = (1/d^2) uu^T (x) (I + alpha F).
Usage: python3 make_twirl_cert.py d alpha out.json"""
import sys, json, itertools
from fractions import Fraction as Fr

def mat_entries(A):
    return {"shape": [len(A), len(A[0])], "entries": [[i, j, str(v)] for i, r in enumerate(A) for j, v in enumerate(r) if v != 0]}

def build(d, alpha):
    E = lambda i, j: [[1 if (a, b) == (i, j) else 0 for b in range(d)] for a in range(d)]
    add = lambda A, B, s=1: [[A[i][j] + s * B[i][j] for j in range(d)] for i in range(d)]
    mul = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
    # 1-design: D_s Z^k
    Z = [[1 if a == (b + 1) % d else 0 for b in range(d)] for a in range(d)]
    Zk = [[[1 if a == b else 0 for b in range(d)] for a in range(d)]]
    for _ in range(d - 1): Zk.append(mul(Z, Zk[-1]))
    Gset = []
    for s in itertools.product([1, -1], repeat=d - 1):
        Ds = [[(([1] + list(s))[a] if a == b else 0) for b in range(d)] for a in range(d)]
        for Zp in Zk: Gset.append(mul(Ds, Zp))
    # Werner decomposition: I + alpha F = (1+alpha) P_s + (1-alpha) P_a
    al = Fr(alpha); BW = []
    for i in range(d):
        BW.append((1 + al, E(i, i)))
    for i in range(d):
        for j in range(i + 1, d):
            BW.append(((1 + al) / 2, add(E(j, i), E(i, j))))      # psi = |ij> + |ji>
            BW.append(((1 - al) / 2, add(E(j, i), E(i, j), -1)))  # psi = |ij> - |ji>
    terms = []
    for V in Gset:
        for w, B in BW:
            if w == 0: continue
            terms.append({"weight": str(w / len(Gset)), "L": {"in": d, "out": d, "kraus": [mat_entries(V)]},
                          "M": {"in": d, "out": d, "kraus": [mat_entries(mul(B, V))]}})
    u = [1 if a == b else 0 for a in range(d) for b in range(d)]
    rt = [[(1 if r == c else 0) + (al if (r // d, r % d) == (c % d, c // d) else 0) for c in range(d * d)] for r in range(d * d)]
    K = d * d; Q = []
    for x in range(K):
        for o in range(K):
            for y in range(K):
                for p in range(K):
                    v = Fr(u[x] * u[y]) * rt[o][p] / (d * d)
                    if v != 0: Q.append([x * K + o, y * K + p, str(v)])
    return {"name": f"unflagged sum-of-products certificate, 1-design twirl, d={d}, alpha={al}",
            "d": d, "alpha": str(al), "u": [str(x) for x in u], "terms": terms,
            "Q": {"shape": [K * K, K * K], "entries": Q}}

if __name__ == "__main__":
    d = int(sys.argv[1]); alpha = Fr(sys.argv[2])
    json.dump(build(d, alpha), open(sys.argv[3], "w"))
