import numpy as np, sys, glob
sys.path.insert(0,'.')
from vlib import *
for k,files in ((2,['zeros_k2_s0.npy']),(3,['zeros_k3_s1.npy']),(4,sorted(glob.glob('zero_k4_*.npy')))):
    N=3**k
    xs=[]
    for f in files:
        a=np.load(f); xs+= list(a) if a.ndim==2 else [a]
    for x in xs:
        U,V=unpackUV(x,N); C=U@V.conj().T; C/=np.linalg.norm(C)
        out=[]
        for i in range(k):
            P,Q=adapted_PQ(C,i,k); sp=local_spectra(C,k)[i]
            out.append(f"nu3=({sp[0][2]:.0e},{sp[1][2]:.0e}) tau={np.trace(P@Q).real:.6f}")
        print(k,' | '.join(out))
