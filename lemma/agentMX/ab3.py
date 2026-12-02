# d=3 family AB lemma test: is there a pairing of plane bases J_j=(alpha_j,beta_j) with
#   ||Z_AB||_1 <= sqrt(E0AB E1AB) + sum_j ||mu_{J_j}||_F ,   mu_J[k,l] = w_J(u0,v0)w_J(u^k,v^l)-w_J(u0,v^l)w_J(u^k,v0)
# w_J(x,y) = <eps eps| x_J (x) y_J>, x_J = Qa^* X Rb  (2x2 plane coordinates)
import numpy as np, torch, sys
torch.set_default_dtype(torch.float64)
rng=np.random.default_rng(int(sys.argv[1])); K=int(sys.argv[2]); trials=int(sys.argv[3])
eps=torch.tensor([[0.,1.],[-1.,0.]],dtype=torch.complex128)
def w(x,y): return torch.einsum('ab,cd,ac,bd->',x,y,eps,eps)
def unit(p):
    A=torch.complex(p[:9],p[9:]).reshape(3,3); A=A-A.conj().T; return torch.linalg.matrix_exp(A)
def planes(Q): return [Q[:,[1,2]],Q[:,[0,2]],Q[:,[0,1]]]
def stuff(u0,v0,Us,Vs,Q,R):
    tot=0; E0=0; E1=0; ZAB=torch.zeros(K,K,dtype=torch.complex128)
    PA=planes(Q); PB=planes(R)
    for i in range(3):
        for j in range(3):
            c=lambda X: PA[i].conj().T@X@PB[j]
            w00=w(c(u0),c(v0)); wk0=torch.stack([w(c(U),c(v0)) for U in Us]); w0l=torch.stack([w(c(u0),c(V)) for V in Vs])
            W1=torch.stack([torch.stack([w(c(U),c(V)) for V in Vs]) for U in Us])
            ZAB=ZAB+wk0[:,None]*w0l.conj()[None,:]; E0=E0+w00.abs()**2; E1=E1+(W1.abs()**2).sum()
            if i==j: tot=tot+torch.sqrt(((w00*W1-wk0[:,None]*w0l[None,:]).abs()**2).sum()+1e-30)
    return ZAB,E0,E1,tot
worst=-9
for t in range(trials):
    C=lambda: torch.tensor(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))
    u0,v0=C(),C(); Us=[C() for _ in range(K)]; Vs=[C() for _ in range(K)]
    I=torch.eye(3,dtype=torch.complex128)
    ZAB,E0,E1,_=stuff(u0,v0,Us,Vs,I,I); lhs=torch.linalg.svdvals(ZAB).sum().item(); base=torch.sqrt(E0*E1).item()
    best=9e9
    for s in range(4):
        p=torch.tensor(rng.standard_normal(36)*0.5,requires_grad=True)
        opt=torch.optim.LBFGS([p],lr=1,max_iter=300,line_search_fn='strong_wolfe')
        def cl():
            opt.zero_grad(); _,_,_,tt=stuff(u0,v0,Us,Vs,unit(p[:18]),unit(p[18:])); tt.backward(); return tt
        opt.step(cl)
        with torch.no_grad(): best=min(best,stuff(u0,v0,Us,Vs,unit(p[:18]),unit(p[18:]))[3].item())
    r=(lhs-base-best)/lhs; worst=max(worst,r)
    print('trial',t,'lhs %.4f base %.4f min corr %.4f  (lhs-base-corr)/lhs %.3e'%(lhs,base,best,r),flush=True)
print('K',K,'worst (need <=0):',worst)
