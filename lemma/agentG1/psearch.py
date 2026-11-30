# penalty search (free frames, C = X Y^dag), optional ratio window [rlo, rhi] for s2/s1, structured seeds.
# usage: psearch.py n ns seed mode rlo rhi seedname noise
#   mode: dcp (min lambda_min/tr of DCP block) | absg (max |gamma|) | negg (min Re gamma)
import torch,sys,time
from dlib import *
from examples import EXAMPLES
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); mode=sys.argv[4]; rlo=float(sys.argv[5]); rhi=float(sys.argv[6])
seedname=sys.argv[7] if len(sys.argv)>7 else 'rand'; noise=float(sys.argv[8]) if len(sys.argv)>8 else 1.
torch.manual_seed(seed); D=3**n
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
def obj(M):
    if mode=='dcp': return torch.linalg.eigvalsh(M)[0]/torch.trace(M).real
    g=M[0,1]; return {'absg':-g.abs(),'negg':g.real}[mode]
def seedXY():
    if seedname=='rand': return torch.randn(D,2,dtype=CD),torch.randn(D,2,dtype=CD)
    f=[e for e in EXAMPLES if e[0]==seedname][0]; X,Y=f[1]()
    sc=X.abs().max()
    return X+noise*sc*torch.randn(D,2,dtype=CD)/D**.5, Y+noise*torch.randn(D,2,dtype=CD)/D**.5
for k in range(ns):
    X0,Y0=seedXY(); p=torch.stack([X0.real,X0.imag,Y0.real,Y0.imag]).clone().requires_grad_(True)
    t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7,1e8]:
        opt=torch.optim.LBFGS([p],max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            x,y,s=svdvec(X,Y); S=(s**2).sum(); r=s[1]/s[0]
            pen=S2(X,Y,n)/S/(r**2)+(torch.relu(r-rhi)**2+torch.relu(rlo-r)**2)
            loss=obj(dcp_block(x,y,n))+lam*pen; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); C=X@Y.conj().T
        st=dcp_stats(C,n); M=st['M']; e=st['eig']; x,y,s=svdframe(C); s1=(S1(x*s.to(CD),y,n)/(s**2).sum()).item(); sd=sector_data(C,n)
    print(k,mode,seedname,'rho %.4f slice/s2^2 %.1e eig/tr %.6f %.6f gamma %.5f%+.5fi |g| %.5f beta %.5f %.5f S1/S %.5f H1 %+.4f lmaxP1 %.4f (%.0fs)'%(
        st['ratio'],st['slice']/st['ratio']**2,e[0]/sum(e),e[1]/sum(e),M[0,1].real,M[0,1].imag,M[0,1].abs(),M[0,0].real-1,M[1,1].real-1,s1,sd['H1'],sd['FO1'],time.time()-t0),flush=True)
    torch.save(C,'pts/ps_%s_%s_n%d_%g_%g_%d_%d.pt'%(mode,seedname.replace(' ','_'),n,rlo,rhi,seed,k))
