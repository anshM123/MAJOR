"""Non-adaptive click-diagonal certificates for BC_{M+1}(s) on V_{M+1}, n sites.
Generators (symmetrised): W_1/2 on a block of b<=mb sites, Q+4Phi on t sites, Q on the rest.
(b<=mb covers EP_m blocks and BC_{M'} blocks, which are valid non-adaptively only on <=M sites.)
Target click function T(k)=(-sigma)^k for k<=M+1 (patterns of size >M+1 do not occur on V_{M+1}).
Feasibility: T(k) - sum_g lam_g f_g(k) >= 0 for k=0..M+1, lam>=0.  Prop 3.1 predicts n <= mb/(2 sigma)."""
import numpy as np, sys
from math import comb
from scipy.optimize import linprog

def f_gen(n, b, t, k):
    tot = comb(n, b)*comb(n-b, t); v = 0.0
    for j in range(0, min(k, b)+1):
        l = k-j
        if l > t: continue
        ways = comb(k, j)*comb(n-k, b-j)*comb(n-k-(b-j), t-l)
        v += ways*(-0.5)**j*4.0**l
    return v/tot

def feasible(n, mb, sigma, Kmax):
    gens = [(b, t) for b in range(0, mb+1) for t in range(0, n-b+1)]
    A = np.array([[f_gen(n, b, t, k) for (b, t) in gens] for k in range(min(Kmax,n)+1)])
    T = np.array([(-sigma)**k for k in range(min(Kmax,n)+1)])
    # A lam <= T  (remainder >= 0), lam >= 0; maximise sum lam*f(0)?  just feasibility with T(0)=1 forced: need A lam <= T
    # trivial lam=0 gives T(1) = -sigma < 0 violated? no: remainder T - A lam must be >= 0, so lam=0 fails at k odd.
    res = linprog(np.zeros(len(gens)), A_ub=A, b_ub=T, bounds=[(0, None)]*len(gens), method='highs')
    return res.status == 0

if __name__ == '__main__':
    sigma = float(sys.argv[1]) if len(sys.argv) > 1 else 0.2
    for Kmax in (1, 2, 3):
        for mb in (1, 2, 3, 4):
            last = None
            for n in range(max(mb, 1), 40):
                if feasible(n, mb, sigma, Kmax): last = n
            print(f"sigma={sigma} target BC_{Kmax} (patterns<= {Kmax}), blocks<= {mb}: largest feasible n = {last}; Prop3.1 bound mb/(2sigma) = {mb/(2*sigma):.2f}")
