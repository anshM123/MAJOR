"""torch Pauli-form T matrix and PIN functional."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlib import *
import pauli
SIGT = torch.tensor(np.array([pauli.SIG[b] for b in pauli.BETAS]), dtype=CT)   # 64 x 8 x 8
EX = {T: [i for i, b in enumerate(pauli.BETAS) if all((b[j]==2) == (j in T) for j in range(3))] for T in SUBS}
IDX = pauli.IDX
Et = torch.tensor(np.array([[0,1],[-1,0.]]), dtype=CT)
def Tmat(U, V):
    K = torch.einsum('ka,bab,lb->bkl', U, SIGT, V) if False else torch.einsum('ka,nab,lb->nkl', U, SIGT, V)  # n x 2 x 2
    # 2det(A,B) = Tr A Tr B - Tr(AB)
    tr = K[:,0,0] + K[:,1,1]
    AB = torch.einsum('nij,mji->nm', K, K)
    return (tr[:,None]*tr[None,:] - AB)/8
def svals(X):
    return torch.linalg.svdvals(X)
def pin(U, V):
    T = Tmat(U, V)
    pos = sum(3**len(S)*svals(T[EX[S]][:,EX[S]]).sum() for S in SUBS)
    neg = sum(2**len(S)*svals(T[IDX[S]][:,IDX[S]])[0] for S in SUBS)
    return pos - 2*neg
def g3(U, V):
    T = Tmat(U, V); tot = 0
    for S in SUBS:
        s = svals(T[IDX[S]][:,IDX[S]]); tot = tot + 2**len(S)*(s.sum() - 2*s[0])
    return tot
