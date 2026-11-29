# Induction test: rows = Bernstein coeffs b_j^{(m)} of M_m on groupings (m<k, all groupings, lifts allowed)
#                 + EP_k(1^k) + I1, I2.   Does the LP give b_j^{(k)} >= 0 ?
import numpy as np, sys, itertools
from math import comb
from numpy.polynomial import polynomial as P
from plp import rows, lp_min
from plp_cert import bern_obj
k=int(sys.argv[1]); mset=[int(x) for x in sys.argv[2].split(',')]; withEPk=int(sys.argv[3])
def Bm(m,j):
    def f(r):
        # coefficient of y^j in prod_i (1 + y(1 - S^{r_i}/2)) - (1+y/2)^{m-1}
        out=np.zeros(sum(r)+1)
        for Sset in itertools.combinations(range(m),j):
            poly=np.array([1.0])
            for i in Sset:
                f2=np.zeros(r[i]+1); f2[0]=1; f2[r[i]]-=0.5; poly=P.polymul(poly,f2)
            out[:len(poly)]+=poly
        out[0]-=comb(m-1,j)*2.0**(-j); return out
    return (f'B{m}_{j}',m,f)
def EPm(m):
    def f(r):
        out=np.zeros(sum(r)+1)
        for J in itertools.product([0,1],repeat=m): out[sum(ri for ri,x in zip(r,J) if x)]+=(-0.5)**sum(J)
        return out
    return (f'EP{m}',m,f)
extra=[Bm(m,j) for m in mset for j in range(1,m)]
if withEPk: extra.append(EPm(k))
Rw,names=rows(k,[],extra)
# drop EP3 rows from base inputs? base inputs = I1,I2,I3,EP3 (EP3 known).
for j in range(1,k):
    obj=bern_obj(k,j).copy(); obj[0]-=comb(k-1,j)*2.0**(-j)
    v,res=lp_min(obj,k,Rw)
    lam=-res.ineqlin.marginals
    used=sorted({names[i][0] for i in range(len(lam)) if lam[i]>1e-9})
    print(f'k={k} M-rows m in {mset} EPk={withEPk}: b_{j} LP min {v:+.3e}  uses {used}')
