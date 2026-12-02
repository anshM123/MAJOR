# variants at (dA=2,dB=3): W2-type (Takagi pairing) + B-pair S-sum
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
import p1x23 as m
m.dB=3; dB=3
def W2t(p):
    n=8*dB; q=p[:n]+1j*p[n:]; X=q[:n//2].reshape(2*dB,2); Y=q[n//2:].reshape(2*dB,2)
    l=np.linalg.svd(m.Tm(X)/2,compute_uv=False); mu=np.linalg.svd(m.Tm(Y)/2,compute_uv=False)
    s=m.ellA(X,Y)+2*l@mu-m.corr(X,Y)
    return s/(np.linalg.norm(X)**2*np.linalg.norm(Y)**2)
def W3t(p):
    n=8*dB; q=p[:n]+1j*p[n:]; X=q[:n//2].reshape(2*dB,2); Y=q[n//2:].reshape(2*dB,2)
    l=np.linalg.svd(m.Tm(X)/2,compute_uv=False); mu=np.linalg.svd(m.Tm(Y)/2,compute_uv=False)
    return (m.ellA(X,Y)+2*l@mu)/(np.linalg.norm(X)**2*np.linalg.norm(Y)**2)
rng=np.random.default_rng(int(sys.argv[1]))
for nm,f in [('W3 (2,3)',W3t),('W2 (2,3)',W2t)]:
    best=[]
    for s in range(int(sys.argv[2])):
        r=minimize(f,rng.standard_normal(16*dB),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
    print(nm,sorted(best)[:5],flush=True)
