"""Block-certificate LP for TB_2.  Symmetrised click-diagonal certificates:
products prod_i (Q + beta_i Phi), at most m sites with beta=-1/2 (W_1/2, EP_m input), others beta in {0,4} (separable
extreme rays), plus pointwise-nonneg slack.  Target g_k = (-sig)^k for k<=M, 0 else.
Feasible  <=>  exists f in cone with f_k <= g_k for all k.   usage: python certlp.py sig m nmax [M]"""
import numpy as np, sys
from math import comb
from scipy.optimize import linprog
from fractions import Fraction as Fr

def gens(n, m):
    out = []
    for j in range(m+1):
        for t in range(n-j+1):
            e = [sum(comb(j, a)*(-0.5)**a*comb(t, k-a)*4.0**(k-a) for a in range(0, min(j, k)+1)) for k in range(n+1)]
            out.append(((j, t), np.array([e[k]/comb(n, k) for k in range(n+1)])))
    return out

def feasible(n, m, sig, M=2):
    g = np.array([(-sig)**k if k <= M else 0.0 for k in range(n+1)])
    G = gens(n, m); A = np.array([v for _, v in G]).T   # (n+1) x ngen
    # maximise margin: f_k + eps*w_k <= g_k ... simply: find lam>=0, A lam <= g, with A lam (k=0) = 1 normalisation free
    # we test feasibility of A lam <= g (lam=0 infeasible since g_1<0).
    res = linprog(np.zeros(A.shape[1]), A_ub=A, b_ub=g, bounds=[(0, None)]*A.shape[1], method='highs')
    return res.status == 0, res, G

if __name__ == "__main__":
    sig = float(sys.argv[1]); m = int(sys.argv[2]); nmax = int(sys.argv[3]); M = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    for n in range(1, nmax+1):
        ok, res, G = feasible(n, m, sig, M)
        s = "n=%d m=%d sig=%.4f M=%d feasible=%s" % (n, m, sig, M, ok)
        if ok:
            s += "  support=" + str([(G[i][0], round(x, 5)) for i, x in enumerate(res.x) if x > 1e-9])
        print(s, flush=True)
