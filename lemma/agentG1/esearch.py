# search restricted to the EVEN case H1 <= -delta (the case not covered by the odd-case theorem).
# usage: esearch.py n ns seed mode rlo rhi delta [seedname noise]
#   mode dcp : min lambda_min/tr of DCP block;  fo1 : max lambda_max of P1-Gram on span{D1,D2};  ma : min lambda_min(M_A)
import torch,sys,time
from dlib import *
from examples import EXAMPLES, svdvec
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); mode=sys.argv[4]; rlo=float(sys.argv[5]); rhi=float(sys.argv[6]); delta=float(sys.argv[7])
seedname=sys.argv[8] if len(sys.argv)>8 else 'rand'; noise=float(sys.argv[9]) if len(sys.argv)>9 else 1.
torch.manual_seed(seed); D=3**n
def seedXY():
    if seedname=='rand': return torch.randn(D,2,dtype=CD),torch.randn(D,2,dtype=CD)
    f=[e for e in EXAMPLES if e[0]==seedname][0]; X,Y=f[1](); sc=X.abs().max()
    return X+noise*sc*torch.randn(D,2,dtype=CD)/D**.5, Y+noise*torch.randn(D,2,dtype=CD)/D**.5
def quantities(x,y):
    M=dcp_block(x,y,n); h,g,m1,H1=pencil_data(x,y,n)
    P=torch.stack([torch.stack([h[1]+0j,m1]),torch.stack([m1.conj(),g[1]+0j])])
    return M,P,H1
for k in range(ns):
    X0,Y0=seedXY(); p=torch.stack([X0.real,X0.imag,Y0.real,Y0.imag]).clone().requires_grad_(True); t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7]:
        opt=torch.optim.LBFGS([p],max_iter=1000,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); x,y,s=svdvec(X,Y); S=(s**2).sum(); r=s[1]/s[0]
            M,P,H1=quantities(x,y)
            o={'dcp':torch.linalg.eigvalsh(M)[0]/torch.trace(M).real,'fo1':-torch.linalg.eigvalsh(P)[1],
               'ma':torch.linalg.eigvalsh(torch.tensor([[2.,0],[0,2.]],dtype=CD)-3*(P*torch.tensor([[1,-1],[-1,1]],dtype=CD)))[0]}[mode]
            pen=S2(X,Y,n)/S/r**2+torch.relu(r-rhi)**2+torch.relu(rlo-r)**2+torch.relu(H1/r**2+delta)**2*max(1.,1e4/lam)
            loss=o+lam*pen; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); x,y,s=svdvec(X,Y); M,P,H1=quantities(x,y); C=X@Y.conj().T
        e=torch.linalg.eigvalsh(M); eP=torch.linalg.eigvalsh(P); sl=(S2(X,Y,n)/(s**2).sum()).item(); r=(s[1]/s[0]).item()
        S1v=(S1(X,Y,n)/(s**2).sum()).item()
    print(k,mode,seedname,'rho %.4f slice/s2^2 %.1e H2 %+.5f eigM/tr %.6f %.6f |g| %.5f beta %.5f %.5f lmaxP1 %.5f S1/S %.5f (%.0fs)'%(
        r,sl/r**2,H1.item()/r**2,e[0]/e.sum(),e[1]/e.sum(),M[0,1].abs(),M[0,0].real-1,M[1,1].real-1,eP[1],S1v,time.time()-t0),flush=True)
    torch.save(C,'pts/es_%s_%s_n%d_%g_%g_%g_%d_%d.pt'%(mode,seedname.replace(' ','_'),n,rlo,rhi,delta,seed,k))
