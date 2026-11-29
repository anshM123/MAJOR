import numpy as np, sys, mc_lib
k=int(sys.argv[1]); ts=[float(x) for x in sys.argv[2].split(',')]; st=int(sys.argv[3])
rng=np.random.default_rng(k)
dims=[3]*k
for t in ts:
    best,res,unpack=mc_lib.minimise(dims,t,rng,starts=st)
    vals=sorted(r[0] for r in res)
    U,V=unpack(best[1]); C=U@V.conj().T
    sv,sp=mc_lib.local_spectra(C,dims)
    nu3=[min(x[2] for x in sp[0]), min(x[2] for x in sp[1])]
    print(f'k={k} t={t}: mu={best[0]:.6e}  (1-2t)^k={(1-2*t)**k:.3e}  runs={np.round(vals[:6],6)}  min nu3 (ran,coran)={np.round(nu3,4)}',flush=True)
