# maximise S1/S on rank-2 slice (S2 penalty) or minimise lambda_min(Omega^Gamma)/TrOmega on slice;
# report absorption components (4t, 2S_B, Delta) and Omega PPT / singlet fraction
import sys, torch, itertools
from s22lib import *
from omega import omega, PT, F
n=int(sys.argv[1]); nstart=int(sys.argv[2]); seed=int(sys.argv[3]); mode=sys.argv[4]
d=3; D=d**n; torch.manual_seed(seed)
allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
P1=[(i,) for i in range(n)]
def report(X,Y):
    with torch.no_grad():
        QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
        x=QX@U; y=QY@Vh.conj().T; S=(s**2).sum()
        f=[fvals(x[:,k:k+1],y[:,k:k+1],n,d,allJ) for k in range(2)]
        B=[sum((-1)**len(J)*fv for J,fv in zip(allJ,f[k])) for k in range(2)]
        t=s[0]**2*sum((-1)**len(J)*fv for J,fv in zip(allJ,f[0]) if len(J)>=2)
        SB=s[0]**2*B[0]+s[1]**2*B[1]
        E=s[0]*x[:,0:1]@y[:,0:1].conj().T - s[1]*x[:,1:2]@y[:,1:2].conj().T
        Ex=torch.cat([s[0]*x[:,0:1],-s[1]*x[:,1:2]],1)
        Delta=sum(fvals(Ex,y,n,d,P1))
        f0,s1,s2,_=stats(X,Y,n,d)
        Xi,Om=omega(X,Y,n); ev=torch.linalg.eigvalsh(PT(Om)); trO=torch.trace(Om).real
        sing=(torch.trace(Om).real-torch.trace(Om@F).real)/2/trO
        print('  S1/S=%.6f S2/S=%.1e | 4t/S=%.4f 2SB/S=%.4f Delta/S=%.4f id-err=%.1e | min eig Om^G/TrOm=%.4f singlet frac=%.4f sv=%s'%(
          (s1/f0).item(),(s2/f0).item(),(4*t/S).item(),(2*SB/S).item(),(Delta/S).item(),(s1-(2*S+4*t-2*SB-Delta)).abs().item()/S.item(),
          (ev[0]/trO).item(),sing.item(),(s/s[0]).tolist()),flush=True)
for st in range(nstart):
    p=torch.randn(4,D,2); p.requires_grad_(True)
    for lam in [3.,30.,300.,3000.,3e4,3e5]:
        opt=torch.optim.LBFGS([p],max_iter=250,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0,s1,s2,_=stats(X,Y,n,d)
            if mode=='sc': o=s1/f0
            else:
                Xi,Om=omega(X,Y,n); o=-torch.linalg.eigvalsh(PT(Om))[0]/torch.trace(Om).real
            loss=-(o-lam*s2/f0); loss.backward(); return loss
        opt.step(closure)
    X=torch.complex(p[0],p[1]).detach();Y=torch.complex(p[2],p[3]).detach()
    print(st,mode); report(X,Y)
    torch.save(p.detach(),f'cp_{mode}_{n}_{seed}_{st}.pt')
