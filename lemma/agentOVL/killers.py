import numpy as np, torch
from aht import CD, ket
def nrm(v): return v/torch.linalg.vector_norm(v)
def anchors(name):
    s2=np.sqrt(2)
    if name=='bell':   # n=2: u0=phi+, v0=psi+
        return 2, nrm(ket([0,0])+ket([1,1])), nrm(ket([0,1])+ket([1,0]))
    if name=='bell2':  # u0=v0=phi+
        return 2, nrm(ket([0,0])+ket([1,1])), nrm(ket([0,0])+ket([1,1]))
    if name=='ghz':    # n=3: u0=GHZ+, v0=GHZ-
        return 3, nrm(ket([0,0,0])+ket([1,1,1])), nrm(ket([0,0,0])-ket([1,1,1]))
    if name=='ghz3':   # qutrit GHZ vs shifted
        return 3, nrm(ket([0,0,0])+ket([1,1,1])+ket([2,2,2])), nrm(ket([0,1,2])+ket([1,2,0])+ket([2,0,1]))
    if name=='block3':
        return 3, ket([0,0,0]), ket([1,1,0])
    if name=='ck':     # C_k anchors x,y with k=2
        k=2.0; x=k*ket([0,0,0])-ket([1,1,0]); y=k*ket([1,0,0])-ket([0,0,2])-ket([2,1,1])
        return 3, nrm(x), nrm(y)
    if name=='ckx':
        k=2.0; x=k*ket([0,0,0])-ket([1,1,0]); return 3, nrm(x), nrm(x)
    if name=='gsci':   # generic singlet-like: antisym 3-qutrit (Levi-Civita) vs GHZ
        v=sum(np.sign(np.linalg.det(np.eye(3)[list(p)]))*ket(list(p)) for p in __import__('itertools').permutations(range(3)))
        return 3, nrm(v), nrm(ket([0,0,0])+ket([1,1,1])+ket([2,2,2]))
    raise ValueError(name)
