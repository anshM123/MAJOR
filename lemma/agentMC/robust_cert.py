"""Payoff of robust (slice-free) statements, used on no-click residuals of random alpha-fractions (valid for all C, n):
   E-identity: sum_k P_k alpha^k h(k) >= 0 for each alpha in (0,1], whenever  E[h(K)] >= 0 holds for all rank-2 C.
 Best bound: maximise mu s.t. (-sig)^k - mu - sum_alpha lam_alpha alpha^k h(k) >= 0 for all k (LP, k <= 300)."""
import numpy as np
from scipy.optimize import linprog
sig=0.2; K=300
def payoff(hs, label):
    al=np.linspace(0.02,1,50); cols=[]
    for h in hs:
        for a in al: cols.append(np.array([a**k*h(k) for k in range(K+1)]))
    A=np.column_stack([np.ones(K+1)]+cols); c=np.array([(-sig)**k for k in range(K+1)])
    res=linprog(np.r_[-1,np.zeros(len(cols))],A_ub=A,b_ub=c,bounds=[(None,None)]+[(0,None)]*len(cols),method='highs')
    print(f"{label:55s}: r >= {-res.fun:+.3e}")
TB=lambda M:(lambda k:(-sig)**k if k<=M else 0.0)
FO1=lambda k:2-3*(k==1)
TBC1=lambda c:(lambda k:(-sig)**k + (c*sig**2 if k>=2 else 0))
payoff([FO1],'FO1 (P1<=2/3, all rank 2)')
payoff([TBC1(1)],'TBC_1(1): r >= -sig^2 P(K>=2)')
payoff([TBC1(1),FO1],'TBC_1(1) + FO1')
for M in (2,4,6,8):
    payoff([TB(M)],f'TB_{M} (alone)            [compare -sig^{M+1}={-sig**(M+1):.3e}]')
    payoff([TB(M),FO1],f'TB_{M} + FO1')
