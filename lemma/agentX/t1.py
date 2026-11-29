import numpy as np, time, xlib as X
JL,JM = X.covariant(-0.5452,1.2415)
t0=time.time(); t,Q,st = X.margin2(JL,JM,3,3,cplx=False); print("margin real",t,st,time.time()-t0,flush=True)
W = X.ptB(np.outer(np.eye(3).reshape(-1),np.eye(3).reshape(-1))/3)
for cp in (False,True):
  t0=time.time(); Xv,Q,st,ob = X.step2(JM,'L',W,3,3,cplx=cp); s=X.sigma_of(Xv,JM,3,3); print(cp,st, ob, X.lmin_pt(s)[0], np.trace(X.F3()@s).real, time.time()-t0,flush=True)
