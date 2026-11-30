import numpy as np, sys, time, mpmath as mp
from ss_block import *
s=sys.argv[1]; n=int(sys.argv[2])
t=time.time()
T=tensors(n,mp.mpf(s) if False else s,prec=40)
MS,RS,F=ss_pencil(n,s,dicke_coeffs(n,n//2),prec=40,T=T)
tofl=lambda M: np.array([[float(M[i,j]) for j in range(M.cols)] for i in range(M.rows)])
MSf=tofl(MS); RSf=tofl(RS); Ff=tofl(F)
MSf=0.5*(MSf+MSf.T); RSf=0.5*(RSf+RSf.T)
ev,evd=ritz(MSf,RSf,Ff)
Tf=tensors(n,float(s)); MS2,RS2,F2=ss_pencil(n,float(s),dicke_coeffs(n,n//2),T=Tf)
print(f"n={n} s={s} mp40: top(defl) {evd.max():.8f} min {ev.min():.8f} | float64 vs mp: max|dM|={np.abs(MS2-MSf).max():.1e} max|dR|={np.abs(RS2-RSf).max():.1e} |M|max={np.abs(MSf).max():.1e} [{time.time()-t:.0f}s]",flush=True)
