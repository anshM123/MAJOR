import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from scipy.optimize import minimize
dA=dB=int(sys.argv[1]) if __name__=='__main__' else 3; m=dA*dB; rng=np.random.default_rng(int(sys.argv[2]) if __name__=='__main__' else 0)
def parts(U0,U1,V0,V1):
    f=fsg(U0,V1,U1,V0); z=dict(A=f@[1,-1,0,0],B=f@[1,0,-1,0],AB=f@[1,-1,-1,1],L=f@[1,0,0,-1])
    g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
    E={k:[(x@w).real for x in g] for k,w in dict(A=[1,-1,0,0],B=[1,0,-1,0],AB=[1,-1,-1,1],L=[1,0,0,-1]).items()}
    dA_=D1(U0,U1)*D1(V0,V1); dB_=D2(U0,U1)*D2(V0,V1); D=wedge(U0,U1)*wedge(V0,V1)
    r=lambda k: np.sqrt(max(E[k][0]*E[k][1],0))
    sA=dA_+r('A')-abs(z['A']); sB=dB_+r('B')-abs(z['B']); sL=D+r('L')-abs(z['L'])
    need=abs(z['AB'])-r('AB')
    return sA,sB,sL,need
def unpack(p):
    q=p[:4*m]+1j*p[4*m:]; return [q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
def obj(p):
    sA,sB,sL,need=parts(*unpack(p)); N=np.prod([np.linalg.norm(X) for X in unpack(p)]); return (sA+sB-need)/N
if __name__=="__main__":
  for k in range(6):
    r=minimize(obj,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':3000})
    M=unpack(r.x); M=[X/np.linalg.norm(X) for X in M]
    print('IIprime slack %.2e'%r.fun,'sA sB sL need',np.round(parts(*M),4))
