"""Effective kernels K_UV for block-orthogonal U ⊥ V (dims 3,3 and others) on m=2 sites at s=2/5:
min eigenvalue, and an inner separability certificate K = sum_k e_k e_k^* (x) Y_k, Y_k >= 0 (net on U)."""
import numpy as np, cvxpy as cp, sys
from diag import eff_kernel
from scipy.stats import unitary_group
s=0.4; m=2
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def sep_inner(K,dA,dB,net=150,seed=0):
    r=np.random.default_rng(seed)
    E=r.standard_normal((net,dA))+1j*r.standard_normal((net,dA)); E/=np.linalg.norm(E,axis=1,keepdims=True)
    Ys=[cp.Variable((dB,dB),hermitian=True) for _ in range(net)]
    t=cp.Variable()
    expr=sum(cp.kron(np.outer(E[k],E[k].conj()),Ys[k]) for k in range(net))
    cons=[Y>>t*np.eye(dB) for Y in Ys]+[expr==K]
    pr=cp.Problem(cp.Maximize(t),cons); pr.solve(solver='SCS',eps=1e-7,max_iters=20000)
    return t.value
for dA,dB in [(3,3),(2,4),(3,6),(4,4)]:
    lm=[]; seps=[]
    for trial in range(12):
        O=unitary_group.rvs(9,random_state=rng.integers(1<<30))
        A=O[:,:dA]; B=O[:,dA:dA+dB]
        K=eff_kernel(A,B,m,s); w=np.linalg.eigvalsh(K).min(); lm.append(w)
        if trial<3 and w>0 and dA*dB<=12: seps.append(sep_inner(K,dA,dB))
    print((dA,dB),'lmin min/median/max %.4f %.4f %.4f'%(min(lm),np.median(lm),max(lm)),'frac PSD',np.mean(np.array(lm)>0),'sep-inner margins',seps,flush=True)
# structured bad case: U=|0>⊗C^3, V=|1>⊗C^3
e=np.eye(3); A=np.kron(e[:,[0]],e); B=np.kron(e[:,[1]],e)
print('U=|0>C3,V=|1>C3 lmin',np.linalg.eigvalsh(eff_kernel(A,B,m,s)).min())
