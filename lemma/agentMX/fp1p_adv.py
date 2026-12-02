# Adversarial FP1 at general anchors, normal form U0=I, V0=Lam=diag(l0,l1), l0^2+l1^2=1, Om=adj Lam:
#  sum_k|<W_k, Om U_k>| <= sqrt(sum||U_k^0||^2) sqrt(sum||(W_k Lam)^0||^2) + sqrt(sum_kl ||W_l U_k||^2)
# usage: fp1p_adv.py l0 K starts seed
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2"); sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np, torch
from core import minimize
torch.set_default_dtype(torch.float64)
l0=float(sys.argv[1]); K=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
l1=np.sqrt(1-l0**2)
Lam=torch.diag(torch.tensor([l0,l1],dtype=torch.complex128)); Om=torch.diag(torch.tensor([l1,l0],dtype=torch.complex128))
I2=torch.eye(2,dtype=torch.complex128); tl=lambda X: X-torch.trace(X)/2*I2
def parts(Us,Ws):
    lhs=sum(torch.sqrt(torch.vdot(W.reshape(-1),(Om@U).reshape(-1)).abs()**2+1e-30) for U,W in zip(Us,Ws))
    DU=sum((tl(U).abs()**2).sum() for U in Us); DW=sum((tl(W@Lam).abs()**2).sum() for W in Ws)
    E1=sum(((W@U).abs()**2).sum() for U in Us for W in Ws)
    return lhs, torch.sqrt(DU*DW+1e-30), torch.sqrt(E1+1e-30)
def unpack(x):
    c=lambda o: torch.complex(x[o:o+4],x[o+4:o+8]).reshape(2,2)
    return [c(8*k) for k in range(K)],[c(8*K+8*k) for k in range(K)]
def f(x):
    l,d,e=parts(*unpack(x)); return (d+e-l)/(d+e)
if __name__=="__main__":
    # formula check against brute force
    from fp1_nf import fp1, adj
    Us=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    Ws=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    a,b,c,_=fp1(np.eye(2),np.diag([l0,l1]),Us,[adj(W) for W in Ws])
    l,d,e=parts([torch.tensor(U) for U in Us],[torch.tensor(W) for W in Ws])
    print('check',abs(a-l.item()),abs(b-d.item()),abs(c-e.item()))
    best=9; bx=None
    for s in range(starts):
        val,x=minimize(f,rng.standard_normal(16*K),iters=600)
        if val<best: best,bx=val,x
    print('FP1 l0 %.3f K %d min rel slack %.3e'%(l0,K,best),flush=True)
    np.save('fp1p_best_%.3f_%d.npy'%(l0,K),bx.numpy())
