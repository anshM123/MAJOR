"""Sufficient condition for operator star (Conj M) at d-dim sites:
 for the family m: axes a -> sites k(a) (a bijection), sum_a || X^a_{k(a)} - c r_a ||_op^2 <= 1/4 ?
 X^a_k = Tr_{L, \\k}[phi sigma_a^L],  r_a = Tr[phi sigma_a],  c = 3/2 - (3/d-... ) see notes; c=1/2 for d=3, 0 for d=2 (traceless part)."""
import sys; sys.path.insert(0,'.')
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
sig=[torch.tensor([[0,1],[1,0]],dtype=torch.complex128),torch.tensor([[0,-1j],[1j,0]],dtype=torch.complex128),torch.tensor([[1,0],[0,-1]],dtype=torch.complex128)]
def obj(x,d,c,assign):
    D=d**3*2; v=torch.complex(x[:D],x[D:]); v=v/torch.linalg.norm(v)
    P=v.reshape(d,d,d,2); tot=0
    for a,k in enumerate(assign):
        # X^a_k = sum over others of P[..k..,l] conj P[..k'..,l'] sigma_a[l',l]
        perm=[k]+[j for j in range(3) if j!=k]+[3]
        Q=P.permute(*perm).reshape(d,d*d,2)
        X=torch.einsum('imz,jmw,wz->ij',Q,Q.conj(),sig[a])
        r=torch.trace(X)
        if c=='tl': O=X-r/d*torch.eye(d)
        else: O=X-c*r*torch.eye(d)
        O=(O+O.conj().T)/2
        tot=tot+torch.linalg.eigvalsh(O).abs().max()**2
    return tot
def run(d,c,assign=(0,1,2),starts=30,seed=0):
    rng=np.random.default_rng(seed); best=0
    D=d**3*2
    for s in range(starts):
        x0=rng.standard_normal(2*D)
        def f(x):
            xt=torch.tensor(x,requires_grad=True); val=-obj(xt,d,c,assign); val.backward()
            return val.item(), xt.grad.numpy()
        res=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000})
        best=max(best,-res.fun)
    return best
if __name__=='__main__':
    print('d=2 traceless', run(2,'tl'))
    print('d=3 c=1/2', run(3,0.5))
    print('d=3 traceless', run(3,'tl'))
