"""Witnesses in the (d,beta) fibre of the rank-one product |0^n><0^n|  (d^2 = 1/2, all b_i = 0.6^{n-1}, beta = 1/3).
mode eq: all b_i equal (valid for max/mean/min simultaneously);  mode min: min_i b_i = 0.6^{n-1}."""
import sys; sys.path.insert(0,'.')
import numpy as np, time
from envn import *
n=int(sys.argv[1]); modes=sys.argv[2].split(','); NST=int(sys.argv[3])
D=0.5; B=0.6**(n-1)
P=np.zeros((3**n,3**n),complex); P[0,0]=1
W2=np.load('prodwit_n2.npy')
seeds=[x_of_C(P)]
Wn=W2
for k in range(n-2): Wn=np.kron(Wn,np.diag([1,0,0]))
seeds.append(x_of_C(Wn))
for mode in modes:
    t=time.time(); rng=np.random.default_rng(0); best=None
    for s in range(NST):
        base=seeds[s%2]; x0=base+0.3*rng.standard_normal(len(base))*np.linalg.norm(base)/np.sqrt(len(base))
        try: x=solve(n,D,B,mode,x0,seed=s,maxiter=400)
        except Exception as e: print(e); continue
        ok,rep=verify(n,x,D,B,mode)
        print('  start',s,ok,round(rep['Rmu'],5),np.round(rep['b'],5),round(rep['d2'],7),flush=True)
        if ok and (best is None or rep['Rmu']<best[1]['Rmu']): best=(x,rep)
    print('n=%d mode=%s  best R/mu_n in product fibre = %s  (product itself: 3)  %.0fs'%(n,mode,None if best is None else round(best[1]['Rmu'],6),time.time()-t),flush=True)
    if best is not None: np.save('prodwit_n%d_%s.npy'%(n,mode),best[0])
