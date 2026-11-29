"""tangent g* at a = v (x) GHZ (qubit subspaces) but perturbations in the FULL qutrit space."""
import numpy as np, sys
from t11_tangent2 import forms, gstar_bisect
v=np.array([1,1j,0])/np.sqrt(2)
for n in range(2,int(sys.argv[1])+1):
    k=n-1; e0=np.array([1.,0,0]); e1=np.array([0,1.,0])
    g0=e0; g1=e1
    for s in range(k-1): g0=np.kron(g0,e0); g1=np.kron(g1,e1)
    ghz=(g0+g1)/np.sqrt(2); a=np.kron(v,ghz); dims=[3]*n
    NN,DD,first=forms(dims,a); lo,hi=gstar_bisect(NN,DD)
    print(n,'full-qutrit tangent at v x GHZ: g* =',lo,' first-order',np.abs(first).max(),flush=True)
