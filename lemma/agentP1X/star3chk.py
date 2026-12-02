import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
import star3, magic
import p1x23 as m; m.dB=3
d=3; rng=np.random.default_rng(0)
best=None
for s in range(10):
    r=minimize(star3.obj,rng.standard_normal(d+8*d),args=(d,'W2'),method='L-BFGS-B',options={'maxiter':6000})
    if best is None or r.fun<best.fun: best=r
lam,r=star3.unpack(best.x,d); print('normal-form slack',best.fun)
X,Y=magic.build(lam,r)
l=np.linalg.svd(m.Tm(X)/2,compute_uv=False); mu=np.linalg.svd(m.Tm(Y)/2,compute_uv=False)
e=m.ellA(X,Y); c=m.corr(X,Y); P1=0.5*np.linalg.norm(m.Tm(X))*np.linalg.norm(m.Tm(Y))
print('direct: ellA %.6f  2 l.mu %.6f  corr %.6f  -> W2 slack %.3e ; P1x slack %.3e'%(e,2*l@mu,c,e+2*l@mu-c,e+P1-c))
el,p1,cc,parts=star3.terms(lam,r); print('normal-form terms: ell %.6f p1 %.6f corr %.6f'%(el,p1,cc))
