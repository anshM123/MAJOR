# basic invariants of the three n=5 s=1/2 zeros
import sys,itertools,torch,numpy as np; sys.path.insert(0,'.'); from plib import *
Z=torch.load('middle_qhalf_zeros_n5.pt',weights_only=False)
def ptrace(C,n,J):
    T=C.reshape([3]*(2*n))
    for i in sorted(J,reverse=True):
        m=T.dim()//2; T=torch.diagonal(T,dim1=i,dim2=m+i).sum(-1)
    return T
def local_spec(vecs,n,i):
    Ms=[v.reshape([3]*n).movedim(i,0).reshape(3,-1) for v in vecs]
    rho=sum(M@M.conj().T for M in Ms); return torch.linalg.eigvalsh(rho).real.flip(0)
for k,C in Z.items():
    n=5; U,S,Vh=torch.linalg.svd(C); s=S[:3]; nr=(S**2).sum()
    print('==',k.split(':')[1]); print(' sv',s.numpy().round(6))
    for t in (0.4,0.5): print(' q/|C|^2 s=%.1f'%t,(q(C,n,t)/nr).item())
    for m in range(1,n+1):
        v=sum(torch.sum(abs(ptrace(C,n,J))**2).item() for J in itertools.combinations(range(n),m))
        print('  sum_|J|=%d |Tr_J C|^2/|C|^2 = %.3e'%(m,v/nr))
    X=[U[:,0],U[:,1]]; Y=[Vh[0].conj(),Vh[1].conj()]
    print(' range local spectra',[local_spec(X,n,i).numpy().round(5).tolist() for i in range(n)])
    print(' corange local spectra',[local_spec(Y,n,i).numpy().round(5).tolist() for i in range(n)])
    print(' <ranC,ranC*> overlaps',(torch.stack(X)@torch.stack(Y).conj().T).abs().numpy().round(4).tolist())
