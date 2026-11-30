"""Extract a dual certificate from the Kmax=2 diffuse LP and check it for ALL k (up to 200).
Valid for every law and n: assign each site independently to A (prob alpha), B4 (prob beta, contracted with Q+4Phi), rest Q;
E[residual weights] are exactly alpha^j (4beta)^l per pattern, so  E_A[ 2 tot - 3 sing ] = sum_k P_k (2 tot_k - 3 sing_k) >= 0 under FO1."""
import numpy as np
from math import comb
from scipy.optimize import linprog
sig=0.2
grid=[(al,be) for al in np.linspace(0,1,101) for be in np.linspace(0,1-al,max(2,int(100*(1-al))+1))]
def tot(k,al,be): return sum(comb(k,j)*al**j*(4*be)**(k-j) for j in range(k+1))
def sing(k,al,be): return k*al*(4*be)**(k-1) if k>=1 else 0.0
def solve(Kmax):
    A=np.array([[3*sing(k,a,b)-2*tot(k,a,b) for k in range(Kmax+1)] for a,b in grid])
    c=np.array([(-sig)**k for k in range(Kmax+1)])
    res=linprog(c,A_ub=A,b_ub=np.zeros(len(grid)),A_eq=[np.ones(Kmax+1)],b_eq=[1],bounds=[(0,None)]*(Kmax+1),method='highs')
    lam=-res.ineqlin.marginals; mu=res.eqlin.marginals[0]
    return res.fun, lam, mu
for Kmax in (2,8,16):
    v,lam,mu=solve(Kmax)
    act=[(grid[i],lam[i]) for i in np.argsort(-lam)[:4] if lam[i]>1e-9]
    # dual feasibility for all k: (-sig)^k - mu + sum lam (3 sing - 2 tot) >= 0 ?  (Lagrangian: c - mu*1 - A^T(-lam)...)
    worst=min((-sig)**k - mu - sum(l*(3*sing(k,a,b)-2*tot(k,a,b)) for (a,b),l in zip(grid,lam) if l>1e-12) for k in range(0,201))
    print(f"Kmax={Kmax}: LP value {v:+.6f}, dual mu={mu:+.6f}, active (alpha,beta),lambda: {[(tuple(np.round(g,3)),round(l,4)) for g,l in act]}, min_k<=200 reduced cost = {worst:+.2e}")
