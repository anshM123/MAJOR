import torch, numpy as np, itertools
from s22lib import *
EPS = torch.zeros(3,3,3, dtype=CD)
for (i,j,k),s in {(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}.items(): EPS[i,j,k]=s
def cross(a, b, n):
    # sitewise cross product of n-qutrit vectors a,b (shape 3^n) -> 3^n
    T = torch.einsum('i,j->ij', a, b).reshape((3,)*n + (3,)*n)
    for s in range(n):
        # contract axis 0 (a-site s) and axis n-s (b-site s) with eps -> new axis at end
        T = torch.tensordot(T, EPS, dims=([0, n - s], [0, 1]))
    return T.reshape(-1)
def svd_gauge(X, Y):
    C = X @ Y.conj().T
    U, s, Vh = torch.linalg.svd(C)
    return C, U[:, :2], s[:2], Vh[:2].conj().T
