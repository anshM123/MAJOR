import numpy as np,sys
from scipy.optimize import minimize
from scipy.linalg import expm
dA,dB=int(sys.argv[1]),int(sys.argv[2]); trials=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
def wedge(x,y): return np.sqrt(max(np.vdot(x,x).real*np.vdot(y,y).real-abs(np.vdot(x,y))**2,0))
def kappaA(E1,E2):
    # kappa_A^2 = 1/2 (1 - alpha + beta), alpha=||E1^dag E2||^2 (Tr_A), beta=||E1 E2^dag||^2 (Tr_B)
    al=np.linalg.norm(E1.conj().T@E2)**2; be=np.linalg.norm(E1@E2.conj().T)**2
    return np.sqrt(max(0.5*(1-al+be),0))
worst=-9
for tr in range(trials):
    x=rng.standard_normal((2,dA,dB))+1j*rng.standard_normal((2,dA,dB))
    E1=x[0]/np.linalg.norm(x[0]); E2=x[1]-np.vdot(E1,x[1])*E1; E2/=np.linalg.norm(E2)
    # random structured: sometimes low Schmidt rank
    def obj(p):
        H=(p[:dB*dB]+1j*p[dB*dB:]).reshape(dB,dB); H=H-H.conj().T; V=expm(H)
        A=E1@V; B=E2@V
        return sum(wedge(A[:,b],B[:,b]) for b in range(dB))
    best=min(minimize(obj,rng.standard_normal(2*dB*dB)*s,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-9,'fatol':1e-12}).fun for s in [0.01,1,1,1])
    k=kappaA(E1,E2); worst=max(worst,best-k)
    if tr<5: print('minsum %.4f kappaA %.4f'%(best,k))
print('worst (minsum-kappa):',worst)
