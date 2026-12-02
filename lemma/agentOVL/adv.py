import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
torch.set_num_threads(1)
def run(fun, nA, g, th, starts, seed, iters=500, verbose=False, bld=None, x0s=None):
    rng=np.random.default_rng(seed); best=9; bx=None
    for st in range(starts):
        def f(x):
            al,be,u0,v0,u1,v1=(bld or build)(x,g,nA,th)
            return fun(al,be,u1,v1,g,nA)
        val,x=minimize(f,(x0s[st] if x0s is not None else rng.standard_normal(npar(nA))),iters=iters)
        if verbose: print(' start',st,'%.3e'%val,flush=True)
        if val<best: best=val; bx=x
    return best,bx
