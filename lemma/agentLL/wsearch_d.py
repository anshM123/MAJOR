# Lemma L for local dimension d: max ||D - sum_i I_i (x) Tr_i D|| over slice dyads (pair-trace penalty). usage: n d ns seed
import torch, sys, time, itertools
torch.set_default_dtype(torch.float64)
n,d,ns,seed=map(int,sys.argv[1:5]); torch.manual_seed(seed); Dm=d**n
def ptr(C,J):
    T=C.reshape((d,)*(2*n)); cur=list(range(n))
    for s in sorted(J,reverse=True):
        m=len(cur); p=cur.index(s); T=torch.diagonal(T,dim1=p,dim2=m+p).sum(-1); cur.pop(p)
    return T
def pen(C): return sum((ptr(C,J).abs()**2).sum() for J in itertools.combinations(range(n),2))
def W1(Y):
    T=Y.reshape((d,)*(2*n)); I=torch.eye(d,dtype=Y.dtype); out=T.clone()
    for i in range(n):
        tr=torch.diagonal(T,dim1=i,dim2=n+i).sum(-1)
        out=out-torch.movedim(torch.einsum('...,ab->...ab',tr,I),(-2,-1),(i,n+i))
    return out.reshape(Dm,Dm)
for k in range(ns):
    P=torch.randn(4,Dm).requires_grad_(True); t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7]:
        opt=torch.optim.LBFGS([P],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            opt.zero_grad(); x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm()
            D=torch.outer(x,y.conj()); l=-torch.linalg.matrix_norm(W1(D),2)+lam*pen(D); l.backward(); return l
        opt.step(cl)
    with torch.no_grad():
        x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm(); D=torch.outer(x,y.conj())
        print('n',n,'d',d,k,'||W1(D)|| %.6f slres %.1e (%.0fs)'%(torch.linalg.matrix_norm(W1(D),2),pen(D),time.time()-t0),flush=True)
