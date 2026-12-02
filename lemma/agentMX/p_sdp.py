# general p, normal form U0=I, V0=Lam=diag(l0,l1), l0^2+l1^2=1, Om=adj Lam.
# single-W split: W=N+E, (a) Om N N^* Om <= 1/2 W^*W, (b) Tr(Om E)=0, minimize ||Om E||^2; compare D_V^2(adj W).
import numpy as np, cvxpy as cp, sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
from fp1_nf import adj
rng=np.random.default_rng(int(sys.argv[1]))
def DV2(V,Lam):
    Om=adj(Lam); return 0.5*(np.linalg.norm(Om@V)**2-abs(np.trace(V@Lam))**2+np.linalg.norm(V@Lam)**2)
def sdp(W,Lam,side='W'):
    Om=adj(Lam); E=cp.Variable((2,2),complex=True); N=W-E
    M=cp.bmat([[0.5*W.conj().T@W,Om@N],[N.H@Om,np.eye(2)]])
    pr=cp.Problem(cp.Minimize(cp.sum_squares(Om@E)),[M>>0,cp.trace(Om@E)==0]); pr.solve(solver=cp.SCS,eps=1e-10,max_iters=100000)
    return pr.value
for l0 in [0.7071,0.6,0.4,0.2,0.05]:
    Lam=np.diag([l0,np.sqrt(1-l0**2)]); worst=-9
    for t in range(40):
        W=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
        if t%4==1: W=np.outer(W[0],W[1].conj())
        v=sdp(W,Lam); d=DV2(adj(W),Lam)
        worst=max(worst,(v-d)/np.linalg.norm(W)**2 if v is not None else 99)
    print('l0',l0,'max (sdp - DV2)/|W|^2 =',worst)
