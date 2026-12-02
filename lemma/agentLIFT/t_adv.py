import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, time
from aht import *
torch.set_num_threads(1)
rng=np.random.default_rng(int(sys.argv[2])); n=int(sys.argv[1]); D=3**n; starts=int(sys.argv[3])
def f(x):
    vs=[cvec(x[2*D*k:2*D*(k+1)]) for k in range(4)]
    return ah_slack(*vs,n)
best=9; t0=time.time()
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=400); best=min(best,val)
print(n,'AH min slack',best,'time',time.time()-t0)
