import sys; sys.path.insert(0,'.')
from olib import *
from cutlp import randvec, randprod
rng=np.random.default_rng(3)
def test(n,d,g,starts=12):
    O=Op(n,d); vals=[]
    for i in range(starts):
        v,phi,chi=O.seesaw(g,rng,start=(randvec(O,rng) if i%2 else randprod(O,rng)))
        vals.append(v)
    return min(vals)
n=4
# G_a: sum_pairs phi_pair  - 3 sum_i phi_iL + 6 phi_L
ga=np.zeros((n+1,2)); ga[2,0]=1; ga[1,1]=-3; ga[0,1]=6
# G_c: pure-equivalent rewriting with phi_iL -> phi_{jkl} (complement):  sum pairs phi_pair - 3 sum_i phi_{[n]\i} + 6 phi_L
gc=np.zeros((n+1,2)); gc[2,0]=1; gc[3,0]=-3; gc[0,1]=6
# G_d: phi_L -> phi_[n]
gd=np.zeros((n+1,2)); gd[2,0]=1; gd[1,1]=-3; gd[4,0]=6
for name,g in [('Ga',ga),('Gc',gc),('Gd',gd)]:
    for d in [2]:
        print(name,d,test(n,d,g),flush=True)
