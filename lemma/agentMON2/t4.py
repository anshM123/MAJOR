import sys; sys.path.insert(0,'.')
from olib import *
from cutlp import randvec, randprod
# G1 = sum_{i<j} P^a_i P^a_j F_L  -> in F_X basis: P^a_iP^a_j = (1-F_i)(1-F_j)/4, times F_L
# B(phi,chi) = 1/4 sum_{i<j} [T(L) - T(iL) - T(jL) + T(ijL)],  T(X)=Tr phi_X chi_X
def gG1(n):
    g=np.zeros((n+1,2))
    # coefficient per subset X (by (m,e)): X={L}: C(n,2)/4 ; X={i,L}: -(n-1)/4 ; X={i,j,L}: 1/4
    # gfun-format g[m,e] is coefficient of EACH subset with |X cap [n]|=m, e
    g[0,1]=math.comb(n,2)/4; g[1,1]=-(n-1)/4; g[2,1]=1/4
    return g
rng=np.random.default_rng(2)
for n,d in [(3,2),(3,3),(4,2),(4,3),(5,2)]:
    O=Op(n,d); g=gG1(n)
    best=min(O.seesaw(g,rng,start=(randvec(O,rng) if i%2 else randprod(O,rng)))[0] for i in range(16))
    # diagonal phi=chi pure check
    print(n,d,'block-pos min (seesaw)',best,flush=True)
