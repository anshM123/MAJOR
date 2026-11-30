import numpy as np, sys, time
from loclib import *
n=int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
X0,Y0=onex(Q[:,0],Q[:,1])
t=time.time()
pt=Point(X0,Y0,n); print('slice res',pt.slice_res,'f0',pt.f0, 's',pt.s)
pt.build_A(); pt.analyse()
print('rank A',pt.rank,'npar',pt.npar,'k',pt.k,'stat res',pt.stat_res,'gnorm',pt.gnorm,'W tan',pt.W_tan, 'time',time.time()-t)
print('sv tail', pt.sv[pt.rank-3:pt.rank+3] if pt.rank+3<=len(pt.sv) else pt.sv[-6:])
ob=pt.obstruction(); print('obstruction max',ob)
S=span_coords(pt,pt.sym_dirs())
ev,_,_=gen_eig(pt.H,pt.G)
print('H eig (all)',np.round(ev,5))
ev2,_,_=gen_eig(pt.H,pt.G,S)
print('sym span rank', np.linalg.matrix_rank(S,1e-8))
print('H eig mod sym',np.round(ev2,5))
