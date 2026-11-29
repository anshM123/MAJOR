import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import MinMax
rng=np.random.default_rng(92)
for f in ['counterexample_fullsupport_k2_d0.1.npz','counterexample_fullsupport_k2_d0.1_gapped.npz']:
    d=np.load('/home/user/MAJOR/lemma/ideaW/'+f); C=d['F']@d['A'].conj().T; C/=np.linalg.norm(C); k=2; r0=r(C,k)
    vals=[]
    for X in (C, C.conj().T):
        mm=MinMax(k,rng,pqeq='one',nrand=10); vals.append(min(v for v,_ in mm.value(X,nrand=10)))
    print(f, 'one-sided left', vals[0]-r0, 'right', vals[1]-r0)
