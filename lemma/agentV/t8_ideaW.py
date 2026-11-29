# T8: run adapted / optimised (P!=Q, P=Q, one-sided) compressions on ideaW's saved adapted-counterexamples.
import numpy as np, sys, glob
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import MinMax
rng=np.random.default_rng(91)
for f in sorted(glob.glob('/home/user/MAJOR/lemma/ideaW/counterexample_*.npz')):
    d=np.load(f, allow_pickle=False); F=d['F']; A=d['A']; C=F@A.conj().T; N=C.shape[0]; k=int(round(np.log(N)/np.log(3)))
    C=C/np.linalg.norm(C); r0=r(C,k); ad=np.array(adapted_r(C,k))
    res={}
    for name,pq in (('PQ',False),('P=Q',True),('one',"one")):
        mm=MinMax(k,rng,pqeq=pq,nrand=6); res[name]=min(v for v,_ in mm.value(C,nrand=6))
    print(f"{f.split('/')[-1]}: k={k} r={r0:.4e} D_file={float(d['D']):+.4f} adapted min_i r-r={ad.min()-r0:+.4f} | "
          f"optimised: P!=Q {res['PQ']-r0:+.4e} (ratio {res['PQ']/r0:.3f}), P=Q {res['P=Q']-r0:+.4e}, one-sided(L) {res['one']-r0:+.4e}",flush=True)
