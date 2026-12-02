# (C1) single matrix: min ||E||^2 s.t. (W-E)(W-E)^* <= W^*W, TrE=0 ; compare ||W^0||^2.
# W = Om diag(s1,s2), Om=[[a,-b],[b,conj a]] in SU(2), a=cos(th)e^{i chi}, b=sin(th).
import numpy as np, cvxpy as cp
def sdp(W):
    B=W.conj().T@W; E=cp.Variable((2,2),complex=True); X=W-E
    M=cp.bmat([[B,X],[X.H,np.eye(2)]])
    pr=cp.Problem(cp.Minimize(cp.sum_squares(E)),[M>>0,cp.trace(E)==0]); pr.solve(solver=cp.SCS,eps=1e-10,max_iters=50000)
    return pr.value
res=[]
for r in np.linspace(0,1,6):
  for th in np.linspace(0,np.pi/2,7):
    for chi in np.linspace(0,np.pi,7):
      a=np.cos(th)*np.exp(1j*chi); b=np.sin(th)
      Om=np.array([[a,-b],[b,np.conj(a)]]); W=Om@np.diag([1,r])
      W0=np.linalg.norm(W-np.trace(W)/2*np.eye(2))**2
      if W0<1e-9: continue
      v=sdp(W); res.append((v/W0,r,th,chi))
res.sort(reverse=True)
for x in res[:12]: print('ratio %.5f r %.2f th %.3f chi %.3f'%x)
