import numpy as np, time
from core import *
rng=np.random.default_rng(1)
ctx=Ctx(3,2); C=rand_rank2(9,rng)
print('r random k=2', ctx.r(C))
# identity check: compression with P=Q=I (not rank 2) should reproduce r(C)
Cc=ctx.build(C,(0,),np.zeros(12))   # zero vector -> proj_perp gives I (n=0 guard)
print('build with n=0 gives I:', np.allclose(Cc, C), ctx.r(Cc)-ctx.r(C))
C3=rand_rank2(27,rng); ctx3=Ctx(3,3)
print('r random k=3', ctx3.r(C3), 'local ranks', ctx3.local_support_ranks(C3))
t0=time.time(); v,s=ctx3.best_comp(C3,nstart=4); print('best_comp k=3', v, s, 'time', time.time()-t0, 'r(C)', ctx3.r(C3))
