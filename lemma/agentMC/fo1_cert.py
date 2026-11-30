"""Explicit certificate: FO1 on the no-click residual of a random alpha-fraction of sites gives, for every rank-2 C and n,
   sum_k P_k g_k >= 0,  g_0=2, g_1=-alpha, g_k=2 alpha^k (k>=2).
 Then r - mu >= lam * sum P_k g_k >= 0 whenever (-sig)^k - mu - lam g_k >= 0 for all k.  Maximise mu over (alpha, lam)."""
import numpy as np
from scipy.optimize import linprog
def best(sig, alpha, K=400):
    g=np.array([2.0, -alpha]+[2*alpha**k for k in range(2,K+1)])
    c=np.array([(-sig)**k for k in range(K+1)])
    # variables (mu, lam): maximise mu s.t. mu + lam g_k <= c_k, lam>=0
    res=linprog([-1,0],A_ub=np.column_stack([np.ones(K+1),g]),b_ub=c,bounds=[(None,None),(0,None)],method='highs')
    return -res.fun, res.x[1]
for sig in (0.2, 0.5):
    vals=[(best(sig,a),a) for a in np.linspace(0.01,1,991)]
    (mu,lam),a=max(vals,key=lambda z:z[0][0])
    print(f"sigma={sig}: FO1 => r >= {mu:+.6f}  (alpha={a:.3f}, lambda={lam:.4f}); trivial bound {-sig}")
