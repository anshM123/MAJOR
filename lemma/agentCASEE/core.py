"""agentCASEE core: AH quantities, inert ancillas, c-peeling formulas.
Conventions (agentLIFT/OVL): site c = site 0 (most significant), A = remaining nA sites, d = 3.
z^A_S(a0,a1,b0,b1) = t^|S| <a0 (x) b1 | L_S | a1 (x) b0>,  e_A(x,y) = <xy|Et_A|xy>.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from aht import *
torch.set_num_threads(1)

def zA(a0, a1, b0, b1, nA, tt=t):
    """sector vector (index 0 = empty set) of z^A_S(a0,a1,b0,b1); nA=0 -> only empty sector"""
    if nA == 0:
        return (torch.vdot(a0, a1)*torch.vdot(b1, b0)).reshape(1)
    return sectors(Fvals(a0, b1, a1, b0, nA), nA, tt=tt)

def eA(x, y, nA, tt=t):
    if nA == 0:
        return torch.zeros((), dtype=torch.float64)
    return sectors(Fvals(x, y, x, y, nA), nA, tt=tt)[1:].sum().real

def formA(a, b, c, d, nA, tt=t):
    """<a b|Et_A|c d>"""
    if nA == 0:
        return torch.zeros((), dtype=CD)
    return sectors(Fvals(a, b, c, d, nA), nA, tt=tt)[1:].sum()

def zin(A0, A1, B0, B1, nA, tt=t):
    """inert-ancilla sectors: A0,A1 shape (K,DA), B0,B1 shape (L,DA): sum_{k,l} z^A(A0[k],A1[k],B0[l],B1[l])"""
    out = 0
    for k in range(A0.shape[0]):
        for l in range(B0.shape[0]):
            out = out + zA(A0[k], A1[k], B0[l], B1[l], nA, tt)
    return out

def ein(X, Y, nA, tt=t):
    """e_A(Tr_anc XX*, Tr_anc YY*) for X (K,DA), Y (L,DA)"""
    return sum(eA(X[k], Y[l], nA, tt) for k in range(X.shape[0]) for l in range(Y.shape[0]))

def nrm2(a):
    return torch.vdot(a, a).real

def wed2(a, b):
    return torch.clamp(nrm2(a)*nrm2(b) - torch.vdot(a, b).abs()**2, min=0)

def ah_terms(u0, u1, v0, v1, n, tt=t):
    zs = sectors(Fvals(u0, v1, u1, v0, n), n, tt=tt)
    e0 = sectors(Fvals(u0, v0, u0, v0, n), n, tt=tt)[1:].sum().real
    e1 = sectors(Fvals(u1, v1, u1, v1, n), n, tt=tt)[1:].sum().real
    return zs, e0, e1, wed2(u0, u1), wed2(v0, v1)

def ah_rhs(u0, u1, v0, v1, n, tt=t):
    zs, e0, e1, a, b = ah_terms(u0, u1, v0, v1, n, tt)
    return tt*torch.sqrt(a*b + 1e-30) + torch.sqrt(torch.clamp(e0*e1, min=0) + 1e-30), zs

def amah_lhs(u0, v0, U, V, n, tt=t):
    """U,V shape (K,D): family; sum_k sum_{S!=0} |z_S|"""
    return sum(sabs(sectors(Fvals(u0, V[k], U[k], v0, n), n, tt=tt)[1:]).sum() for k in range(U.shape[0]))

def amah_rhs(u0, v0, U, V, n, tt=t):
    a = sum(wed2(u0, U[k]) for k in range(U.shape[0]))
    b = sum(wed2(v0, V[k]) for k in range(V.shape[0]))
    e0 = sectors(Fvals(u0, v0, u0, v0, n), n, tt=tt)[1:].sum().real
    e1 = sum(sectors(Fvals(U[k], V[l], U[k], V[l], n), n, tt=tt)[1:].sum().real
             for k in range(U.shape[0]) for l in range(V.shape[0]))
    return tt*torch.sqrt(a*b + 1e-30) + torch.sqrt(torch.clamp(e0*e1, min=0) + 1e-30)

def cmat(x, shape):
    m = int(np.prod(shape))
    return torch.complex(x[:m], x[m:2*m]).reshape(shape)

def unit(v):
    return v/torch.linalg.vector_norm(v)

def peel(u, nA, d=3):
    """vector on c(x)A -> (d, DA) slices"""
    return u.reshape(d, 3**nA)
