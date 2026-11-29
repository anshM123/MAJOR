"""collect local minima of q_k(t,C)/|C|^2 over complex rank-2 C at d=3; report value and local-support data."""
import numpy as np, sys, mc_lib
k=int(sys.argv[1]); t=float(sys.argv[2]); st=int(sys.argv[3])
rng=np.random.default_rng(int(1000*t)+k)
dims=[3]*k
best,res,unpack=mc_lib.minimise(dims,t,rng,starts=st)
rows=[]
for v,p in res:
    U,V=unpack(p); C=U@V.conj().T
    sv,sp=mc_lib.local_spectra(C,dims)
    nu=[np.round(min(x[2] for x in sp[j]),4) for j in (0,1)]
    nu_each=[np.round(x[2],3) for x in sp[1]]
    rows.append((v,nu,nu_each))
rows.sort(key=lambda r:r[0])
print(f'k={k} t={t} (1-2t)^k={(1-2*t)**k:.3e}')
for r in rows: print(f'  val={r[0]:.6e}  min nu3 ran/coran={r[1]}  coran nu3 per copy={r[2]}')
