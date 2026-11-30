# ancilla version of Lemma L: x,y on m sites (x) ancilla (dim 3^(n-m)); slice only on pairs inside the first m sites;
# maximise ||W_[m](xy^dag)||_op where W acts on the first m sites only.  usage: wanc.py n m ns seed
import torch,sys,itertools,time
from g1lib import *
n=int(sys.argv[1]); m=int(sys.argv[2]); ns=int(sys.argv[3]); torch.manual_seed(int(sys.argv[4])); Dm=3**n
def Wm(Y):
    T=Y.reshape((3,)*(2*n)); I3=torch.eye(3,dtype=Y.dtype)
    for i in range(m):
        tr=torch.diagonal(T,dim1=i,dim2=n+i).sum(-1)
        T=T-torch.movedim(torch.einsum('...,ab->...ab',tr,I3),(-2,-1),(i,n+i))
    return T.reshape(Dm,Dm)
pairs=list(itertools.combinations(range(m),2))
for k in range(ns):
    P=torch.randn(4,Dm).requires_grad_(True); t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6]:
        opt=torch.optim.LBFGS([P],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm(); D=torch.outer(x,y.conj())
            pen=sum((ptr(D,J,n).abs()**2).sum() for J in pairs)
            loss=-torch.linalg.matrix_norm(Wm(D),2)+lam*pen; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm(); D=torch.outer(x,y.conj())
        pen=sum((ptr(D,J,n).abs()**2).sum() for J in pairs).item()
    print(k,'n',n,'m',m,'||W_m(D)|| %.6f slres %.1e (%.0fs)'%(torch.linalg.matrix_norm(Wm(D),2),pen,time.time()-t0),flush=True)
    torch.save(dict(x=x,y=y),'pts/wanc_n%d_m%d_%d.pt'%(n,m,k))
