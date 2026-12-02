# verify the general two-sided c-peeling sector formula and energy split
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
rng=np.random.default_rng(1)
def r(*s): return torch.tensor(rng.standard_normal(s)+1j*rng.standard_normal(s),dtype=CD)
for nA in [1,2]:
    DA=3**nA; n=nA+1; mx=0
    for tr in range(5):
        Al=r(3,DA); Be=r(3,DA); U=r(3,DA); V=r(3,DA)
        zs,e0,e1,_,_=ah_terms(Al.reshape(-1),U.reshape(-1),Be.reshape(-1),V.reshape(-1),n)
        m=2**nA
        X=zin(Al,U,Be,V,nA)
        Y=sum(zA(Al[j],U[k],Be[j],V[k],nA) for j in range(3) for k in range(3))
        err1=(zs[1:m]-X[1:]).abs().max().item(); err2=(zs[m:]-t*(X-Y)).abs().max().item()
        # antisym form
        def H2(P,Q):  # <P|H_A|Q> for two-copy vectors given as lists of (a,b) product terms with coeffs
            return sum(c1.conjugate()*c2*(torch.vdot(a1,a2)*torch.vdot(b1,b2)+formA(a1,b1,a2,b2,nA)) for (c1,a1,b1) in P for (c2,a2,b2) in Q)
        W0=sum(H2([(1,Al[j],Be[k]),(-1,Al[k],Be[j])],[(1,Al[j],Be[k]),(-1,Al[k],Be[j])]).real for j in range(3) for k in range(j+1,3))
        e0f=sum(eA(Al[j],Be[k],nA) for j in range(3) for k in range(3))+t*W0
        err3=abs(e0-e0f).item()
        mx=max(mx,err1,err2,err3)
    print('nA',nA,'max err',mx)
