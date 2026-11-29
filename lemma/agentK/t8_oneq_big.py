import numpy as np, klib, sys
n=int(sys.argv[1]); g0=float(sys.argv[2]); st=int(sys.argv[3])
rng=np.random.default_rng(n*11)
dims=[3]+[2]*(n-1)
g,p=klib.dinkel_mix(dims,g0,rng,its=40,starts=st,verbose=True)
print(n,'one-qutrit class g* <=',g,flush=True)
np.save(f'oneq_n{n}.npy',p)
