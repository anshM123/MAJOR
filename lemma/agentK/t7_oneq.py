"""g* in the class: site 0 qutrit, sites 1..n-1 qubits."""
import numpy as np, klib, sys
rng=np.random.default_rng(7)
for n in range(2,int(sys.argv[1])+1):
    dims=[3]+[2]*(n-1)
    # first find a violating point at g=4.5 then dinkelbach
    g,p=klib.dinkel_mix(dims,4.5,rng,its=40,starts=6,verbose=False)
    print(n,'one-qutrit class g* <=',g,flush=True)
    np.save(f'oneq_n{n}.npy',p)
