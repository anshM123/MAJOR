"""Diffuse-limit LP on V_2: min r_s = P0 - sig P1 + sig^2 P2 over symmetric diffuse laws (n -> infinity)
subject to FO1 applied to every click-diagonal separable residual (kept fraction alpha, Q+4Phi fraction beta).
In this limit EP_m (fixed m) blocks and SC blocks (residual never on V_1) are vacuous."""
import numpy as np
from scipy.optimize import linprog
for sig in (0.2, 0.5):
    rows=[]
    for al in np.linspace(0,1,201):
        for be in np.linspace(0,1-al,max(2,int(200*(1-al))+1)):
            # 2(P0+4b P1+16 b^2 P2 + a^2 P2) - a P1 - 8ab P2 >= 0  ->  -(..) <= 0
            rows.append([-2.0, -(8*be-al), -(32*be**2+2*al**2-8*al*be)])
    A=np.array(rows); b=np.zeros(len(rows))
    res=linprog([1,-sig,sig**2],A_ub=A,b_ub=b,A_eq=[[1,1,1]],b_eq=[1],bounds=[(0,None)]*3,method='highs')
    P=res.x; print(f"sigma={sig}: law-level inf r with FO1-residual constraints = {res.fun:+.5f} at P=({P[0]:.4f},{P[1]:.4f},{P[2]:.4f})")
    res=linprog([1,-sig,sig**2],A_ub=None,b_ub=None,A_eq=[[1,1,1]],b_eq=[1],bounds=[(0,None)]*3,method='highs')
    print(f"   without FO1 (only P>=0): {res.fun:+.5f}")
