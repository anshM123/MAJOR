import numpy as np, time, xlib as X
JL,JM = X.covariant(-0.5452,1.2415)
s = X.sigma_of(JL,JM,3,3); s/=np.trace(s)
print("lmin", X.lmin_pt(s)[0], "TrF", np.trace(X.F3()@s))
t0=time.time(); t,Q,st = X.feas_margin(JL,JM,3,3,cplx=False); print("margin real",t,st,time.time()-t0)
W = X.ptB(np.outer(np.eye(3).reshape(-1),np.eye(3).reshape(-1))/3)
t0=time.time(); Xv,Q,st = X.step(JM,'L',W,3,3); s=X.sigma_of(Xv,JM,3,3); print(st, X.lmin_pt(s)[0], np.trace(X.F3()@s), time.time()-t0)
t0=time.time(); Xv,Q,st = X.step(JM,'L',W,3,3,cplx=True); s=X.sigma_of(Xv,JM,3,3); print(st, X.lmin_pt(s)[0], np.trace(X.F3()@s), time.time()-t0)
