"""Exact rational certificates: b_j^{(k)} = sum_i y_i row_i + sum_j u_j (2 - a_j),  y,u >= 0 rational.
Inputs: EP_m (2<=m<=k, at t=1/2) on grouped systems, I1 (2-a_j>=0 via |Tr X|^2<=2||X||^2), I2 (=EP2), I3.
Profile a_j = average over |J|=j of ||Tr_J C||^2/||C||^2."""
import numpy as np, sys, itertools, sympy as sp
from math import comb
from plp import rows, lp_min
from plp_cert import bern_obj
def EPm(m):
    def f(r):
        out=np.zeros(sum(r)+1)
        for J in itertools.product([0,1],repeat=m): out[sum(ri for ri,x in zip(r,J) if x)]+=(-0.5)**sum(J)
        return out
    return (f'EP{m}',m,f)
def cert(k,j,Rw,names):
    obj=bern_obj(k,j).copy(); obj[0]-=comb(k-1,j)*2.0**(-j)   # want obj.a >= 0
    v,res=lp_min(obj,k,Rw)
    lam=-res.ineqlin.marginals; up=-res.upper.marginals
    S=[i for i in range(len(lam)) if lam[i]>1e-10]; U=[q for q in range(k) if up[q]>1e-10]
    # exact solve: obj = sum_S y_i row_i + sum_U u_q (2 e0 - e_{q+1})
    cols=[[sp.Rational(x).limit_denominator(10**6) for x in Rw[i]] for i in S]
    for q in U:
        c=[sp.Integer(0)]*(k+1); c[0]=sp.Integer(2); c[q+1]=sp.Integer(-1); cols.append(c)
    A=sp.Matrix(cols).T; bvec=sp.Matrix([sp.Rational(x).limit_denominator(10**6) for x in obj])
    sol,params=A.gauss_jordan_solve(bvec)
    if params.shape[0]>0:
        sol=sol.subs({p:0 for p in params})   # (not expected)
    ok=all(x>=0 for x in sol) and (A*sol-bvec).is_zero_matrix
    desc=[(names[i],sol[n]) for n,i in enumerate(S)]+[(f'2-a_{q+1}',sol[len(S)+n]) for n,q in enumerate(U)]
    return v,ok,desc
if __name__=='__main__':
    k=int(sys.argv[1])
    Rw,names=rows(k,[0.0],[EPm(m) for m in range(4,k+1)])
    for j in range(1,k):
        v,ok,desc=cert(k,j,Rw,names)
        print(f'k={k} b_{j}: LP min {v:+.2e}  exact certificate valid: {ok}')
        for nm,y in desc: print('     ',y,nm)
