import numpy as np, sys
from math import comb
from plp import *
from scipy.optimize import linprog
def bern_obj(k,j):
    # sum_{|S|=j} R_S(1/2) in averaged profile: sum_i (-1/2)^i C(k-i,j-i) C(k,i) a_i
    return np.array([(-0.5)**i*comb(k-i,j-i)*comb(k,i) if i<=j else 0 for i in range(k+1)])
def certify(k,j,tg,label):
    Rw,names=rows(k,tg)
    obj=bern_obj(k,j); target=comb(k-1,j)*2.0**(-j)
    # dual: maximize y0 s.t. obj - y0 e0 = sum y_i row_i + sum_j (u_j e_j - w_j e_j)... use bounds a_j in [0,2]
    v,res=lp_min(obj,k,Rw)
    print(f'{label}: k={k} j={j}  LP min = {v:.12f}  target {target}  ok={v>=target-1e-12}')
    lam=-res.ineqlin.marginals  # multipliers for rows
    for i in np.argsort(-lam):
        if lam[i]>1e-9: print('    y=%.6f'%lam[i], names[i], np.round(Rw[i],5))
    print('    bound multipliers', np.round(res.upper.marginals,6), np.round(res.lower.marginals,6))
if __name__=='__main__':
  k=int(sys.argv[1])
  for j in range(1,k):
    certify(k,j,[0.0],'inputs I1,I2,I3,M2(0),EP3')
