import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from scipy.optimize import minimize
dA,dB=int(sys.argv[1]),int(sys.argv[2]); t=float(sys.argv[3]); starts=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
m=dA*dB
def sl(p):
    q=p[:4*m]+1j*p[4*m:]; U0,U1,V0,V1=[q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
    f=fsg(U0,V1,U1,V0); z1,z2,z12=f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1]
    g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
    E1=[(x@[1,-1,0,0]).real for x in g]; E2=[(x@[1,0,-1,0]).real for x in g]; E12=[(x@[1,-1,-1,1]).real for x in g]
    d1=D1(U0,U1)*D1(V0,V1); d2=D2(U0,U1)*D2(V0,V1)
    s1=d1+np.sqrt(max((E1[0]+t*E12[0])*(E1[1]+t*E12[1]),0))-abs(z1)-t*abs(z12)
    s2=d2+np.sqrt(max((E2[0]+t*E12[0])*(E2[1]+t*E12[1]),0))-abs(z2)-t*abs(z12)
    N=np.prod([np.linalg.norm(X) for X in (U0,U1,V0,V1)])
    return max(s1,s2)/N
best=9
for s in range(starts):
    r=minimize(sl,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
    if r.fun<-0.4:
        q=r.x[:4*m]+1j*r.x[4*m:]; Ms=[q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
        Ms=[X/np.linalg.norm(X) for X in Ms]
        for nm,X in zip(['U0','U1','V0','V1'],Ms):
            u,sv,vh=np.linalg.svd(X); print(nm,'sv',np.round(sv,3))
        U0,U1,V0,V1=Ms; f=fsg(U0,V1,U1,V0); print('zeta1,2,12',np.round([f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1]],3))
        g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
        print('E1',[round((x@[1,-1,0,0]).real,3) for x in g],'E2',[round((x@[1,0,-1,0]).real,3) for x in g],'E12',[round((x@[1,-1,-1,1]).real,3) for x in g])
        print('D1 D2 prods',D1(U0,U1)*D1(V0,V1),D2(U0,U1)*D2(V0,V1),'D',wedge(U0,U1)*wedge(V0,V1))
        break
print('CG-either',best)
