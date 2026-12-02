import numpy as np, sys
from scipy.optimize import minimize
exec(open('sv.py').read().split("if __name__")[0])
n=int(sys.argv[1]); d=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); tmin=float(sys.argv[5]); D=d**n
def unpack(p):
    a=p[:4*D]; b=p[4*D:8*D]
    U,_=np.linalg.qr((a[:2*D]+1j*a[2*D:]).reshape(D,2)); V,_=np.linalg.qr((b[:2*D]+1j*b[2*D:]).reshape(D,2))
    t=tmin+(1-tmin)/(1+np.exp(-p[-1]))
    return U@np.diag([1,t])@V.conj().T
worst=9
for k in range(starts):
    res=minimize(lambda p: svslack(unpack(p),n,d)[0],rng.standard_normal(8*D+1),method='L-BFGS-B',options={'maxiter':2500})
    C=unpack(res.x); v,R=svslack(C,n,d); sv=np.linalg.svd(C,compute_uv=False)
    worst=min(worst,v); print('n=%d d=%d start %d SVslack=%.7f R/mu=%.4f sv-ratio=%.3f'%(n,d,k,v,R,sv[1]/sv[0]),flush=True)
print('WORST',worst)
