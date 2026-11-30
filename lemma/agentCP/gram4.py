# corner-space form: G_{(kl),(k'l')} = sum_J (-1)^|J| <Tr_J x_k y_l^dag, Tr_J x_k' y_l'^dag> + <x_k y_l^dag, x_k' y_l'^dag>
# (x,y orthonormal SVD vectors of C).  Conjecture PPT-Omega <=> G >= 0.  mode min: minimise lambda_min(G)/Tr G on slice.
import sys, torch, itertools
from s22lib import *
n=int(sys.argv[1]); mode=sys.argv[2]; d=3; D=d**n
allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
def ptrace(T,J):
    cur=list(range(n))
    for s in sorted(J,reverse=True):
        m=len(cur); p=cur.index(s); T=torch.diagonal(T,dim1=p,dim2=m+p).sum(-1); cur.pop(p)
    return T
def Gmat(x,y):
    ops=[(x[:,k:k+1]@y[:,l:l+1].conj().T).reshape((3,)*(2*n)) for k in range(2) for l in range(2)]
    G=torch.zeros(4,4,dtype=torch.complex128)
    for J in allJ:
        T=torch.stack([ptrace(o,J).reshape(-1) for o in ops])
        G=G+(-1)**len(J)*(T.conj()@T.T)
    return G+ (torch.stack([o.reshape(-1) for o in ops]).conj()@torch.stack([o.reshape(-1) for o in ops]).T)
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
if mode=='chk':
    for f in sys.argv[3:]:
        p=torch.load(f); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); x,y,s=svdvec(X,Y)
        print(f,'eig G:',torch.linalg.eigvalsh(Gmat(x,y)).tolist(),'s ratio',(s[1]/s[0]).item())
else:
    nstart=int(sys.argv[3]); seed=int(sys.argv[4]); torch.manual_seed(seed)
    for st in range(nstart):
        p=torch.randn(4,D,2); p.requires_grad_(True)
        for lam in [None,30.,300.,3000.,3e4,3e5,3e6]:
            opt=torch.optim.LBFGS([p],max_iter=200,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
            def closure():
                opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
                f0,s1,s2,_=stats(X,Y,n,d)
                if lam is None: loss=s2/f0
                else:
                    x,y,s=svdvec(X,Y); G=Gmat(x,y); loss=torch.linalg.eigvalsh(G)[0]/torch.trace(G).real+lam*s2/f0
                loss.backward(); return loss
            opt.step(closure)
        with torch.no_grad():
            X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0,s1,s2,_=stats(X,Y,n,d); x,y,s=svdvec(X,Y); G=Gmat(x,y)
            print(st,'S2/S=%.1e S1/S=%.5f s2/s1=%.4f eigG/TrG='%((s2/f0).item(),(s1/f0).item(),(s[1]/s[0]).item()),(torch.linalg.eigvalsh(G)/torch.trace(G).real).tolist(),flush=True)
            torch.save(p.detach(),f'g4_{n}_{seed}_{st}.pt')
