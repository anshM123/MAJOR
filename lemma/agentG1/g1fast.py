# fast G1 search (vector-level): gamma = <B(x1,y2),B(x2,y1)> via cross-product contraction; slice via pair traces of
# each dyad computed from vectors; Gram-determinant penalty for linear dependence of (Tr_ij D1)_ij and (Tr_ij D2)_ij.
# usage: g1fast.py n ns seed [init=rand|file.pt] [noise] [maxit]
import torch, sys, time, itertools
from g1lib import frame, CD
from cplib import eps
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); init=sys.argv[4] if len(sys.argv)>4 else 'rand'
noise=float(sys.argv[5]) if len(sys.argv)>5 else 0.3; maxit=int(sys.argv[6]) if len(sys.argv)>6 else 400
import os; UMIN=float(os.environ.get('UMIN','0'))  # optional: force ||u_k||^2 >= UMIN (exclude the degenerate both-on-slice region)
torch.manual_seed(seed); D=3**n; pairs=list(itertools.combinations(range(n),2))
def Bvec(x,y):
    T=torch.einsum('a,b->ab',x,y).reshape((3,)*(2*n))
    for s in range(n):
        m=n-s; T=torch.movedim(torch.tensordot(eps,T,dims=([1,2],[s,s+m])),0,s)
    return T.reshape(-1)
def ptr_xy(x,y,J):
    X=torch.movedim(x.reshape((3,)*n),J,list(range(len(J)))).reshape(3**len(J),-1)
    Y=torch.movedim(y.reshape((3,)*n),J,list(range(len(J)))).reshape(3**len(J),-1)
    return X.T@Y.conj()
def uvec(x,y): return torch.cat([ptr_xy(x,y,list(J)).reshape(-1) for J in pairs])
def gam(x,y): return torch.vdot(Bvec(x[:,0],y[:,1]),Bvec(x[:,1],y[:,0]))
def start():
    if init=='rand': return torch.randn(4,D,2)
    d=torch.load(init); x,y=d['x'],d['y']; return torch.stack([x.real,x.imag,y.real,y.imag])+noise*torch.randn(4,D,2)/D**.5
for k in range(ns):
    P=start().requires_grad_(True); t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7,1e8]:
        opt=torch.optim.LBFGS([P],max_iter=maxit,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); x,y=frame(P,n); u1=uvec(x[:,0],y[:,0]); u2=uvec(x[:,1],y[:,1])
            gp=u1.norm()**2*u2.norm()**2-torch.vdot(u1,u2).abs()**2
            loss=-gam(x,y).abs()+lam*(gp+torch.relu(UMIN-u1.norm()**2)**2+torch.relu(UMIN-u2.norm()**2)**2); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x,y=frame(P,n); g=gam(x,y); u1=uvec(x[:,0],y[:,0]); u2=uvec(x[:,1],y[:,1])
        gp=(u1.norm()**2*u2.norm()**2-torch.vdot(u1,u2).abs()**2).item()
        b1=Bvec(x[:,0],y[:,0]).norm().item()**2; b2=Bvec(x[:,1],y[:,1]).norm().item()**2
        c=-torch.vdot(u2,u1)/torch.vdot(u2,u2); res=((u1+c*u2).norm()/u1.norm()).item()
    print(k,'n',n,init.split('/')[-1],'|g| %.7f b1 %.4f b2 %.4f rho %.4f relres %.1e |u1| %.2e |u2| %.2e gram %.1e (%.0fs)'%(g.abs(),b1,b2,abs(c.item()),res,u1.norm(),u2.norm(),gp,time.time()-t0),flush=True)
    torch.save(dict(x=x,y=y),'pts/gf_n%d_%s%s_%d_%d.pt'%(n,'u%g_'%UMIN if UMIN else '',init.split('/')[-1].replace('.pt',''),seed,k))
