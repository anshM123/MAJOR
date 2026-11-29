"""LP relaxation of RCS_k in symmetrised swap-test variables tau_j = avg_{|V|=j} Tr(rho_X^V rho_Y^V), tau_0 = 1.
constraints: A_i = 2^-k sum_j tau_j C(k,j)... >= 0 (swap-sector weights), 0 <= tau_j <= 1.
find smallest c with min_tau [ sum_j C(k,j) ((-1/2)^{k-j} + c (-1/2)^j) tau_j ] >= 0."""
import numpy as np
from math import comb
from scipy.optimize import linprog
from fractions import Fraction
def kraw(k,j,i):  # sum over V,|V|=j of (-1)^{|V cap T|}, |T| = i
    return sum((-1)**l*comb(i,l)*comb(k-i,j-l) for l in range(0,j+1))
def lpmin(k,c):
    obj=np.array([comb(k,j)*((-0.5)**(k-j)+c*(-0.5)**j) for j in range(k+1)])
    A_ub=[]; b_ub=[]
    for i in range(k+1):
        A_ub.append([-kraw(k,j,i) for j in range(k+1)]); b_ub.append(0)
    bounds=[(1,1)]+[(0,1)]*k
    r=linprog(obj,A_ub=A_ub,b_ub=b_ub,bounds=bounds,method='highs')
    return r.fun, r.x
for k in range(1,11):
    lo,hi=0.0,1.0
    for it in range(50):
        mid=(lo+hi)/2
        if lpmin(k,mid)[0]< -1e-12: lo=mid
        else: hi=mid
    ck=(1-2.**-k-(-2.)**-k)/(1+2.**-k-(-2.)**-k)
    v,x=lpmin(k,hi)
    print(k,'LP c =',hi,' GHZ c_k =',ck, ' tau at opt', np.round(x,4))
