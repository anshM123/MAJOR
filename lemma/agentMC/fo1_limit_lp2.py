"""Diffuse-limit LP, laws with K<=Kmax (off every slice V_M, M<Kmax, as soon as P_Kmax>0):
min r = sum P_k (-sig)^k s.t. FO1 on every click-diagonal separable residual (alpha kept, beta Q+4Phi),
optionally E K <= L (bounded density).  Exact slice statements BC_M (M<Kmax), SC and fixed-size EP_m are vacuous here."""
import numpy as np, sys
from math import comb
from scipy.optimize import linprog
sig=0.2
def run(Kmax, L=None, force_tail=0.0):
    rows=[]
    for al in np.linspace(0,1,101):
        for be in np.linspace(0,1-al,max(2,int(100*(1-al))+1)):
            tot=np.array([sum(comb(k,j)*al**j*(4*be)**(k-j) for j in range(k+1)) for k in range(Kmax+1)])
            sing=np.array([k*al*(4*be)**(k-1) if k>=1 else 0.0 for k in range(Kmax+1)])
            rows.append(3*sing-2*tot)       # <= 0
    A=np.array(rows); b=np.zeros(len(rows))
    if L is not None:
        A=np.vstack([A,np.arange(Kmax+1)]); b=np.append(b,L)
    c=np.array([(-sig)**k for k in range(Kmax+1)])
    bounds=[(0,None)]*(Kmax+1); bounds[Kmax]=(force_tail,None)
    res=linprog(c,A_ub=A,b_ub=b,A_eq=[np.ones(Kmax+1)],b_eq=[1],bounds=bounds,method='highs')
    return res.fun, res.x
for Kmax in (2,3,4,6):
    for L in (None, 3.5):
        v,x=run(Kmax,L,force_tail=1e-4)
        print(f"Kmax={Kmax} EK<= {L}: inf r = {v:+.5f}  law={np.round(x,4)}")
