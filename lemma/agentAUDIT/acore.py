"""Independent audit core: everything built from the DEFINITIONS in SUPER_PROMPT_SV.md.
Two sites A,B (dims dA,dB). Vector u in C^{dA*dB}, index (a,b), a major.
Two copies: tensor index order (a1,b1,a2,b2)."""
import numpy as np
from itertools import product

def swap_ops(dA, dB):
    D = dA*dB
    I = np.eye(D*D)
    def perm_matrix(perm):
        T = I.reshape(dA, dB, dA, dB, D*D)
        return T.transpose(*perm, 4).reshape(D*D, D*D)
    FA = perm_matrix((2, 1, 0, 3))
    FB = perm_matrix((0, 3, 2, 1))
    return FA, FB

_cache = {}
def ops(dA, dB):
    if (dA, dB) not in _cache:
        FA, FB = swap_ops(dA, dB)
        I = np.eye(FA.shape[0])
        LA, LB = I-FA, I-FB
        _cache[(dA, dB)] = dict(FA=FA, FB=FB, I=I, LA=LA, LB=LB, LAB=LA@LB)
    return _cache[(dA, dB)]

def Etilde(dA, dB, t):
    o = ops(dA, dB)
    return (o['I']+t*o['LA'])@(o['I']+t*o['LB']) - o['I']

def kron(x, y):
    return np.kron(x, y)

def quantities(u0, u1, v0, v1, dA, dB, t):
    o = ops(dA, dB)
    Et = Etilde(dA, dB, t)
    x = kron(u0, v1); y = kron(u1, v0)
    zS = {S: t**len(S)*np.vdot(x, o['L'+S] @ y) for S in ('A', 'B', 'AB')}
    e0 = np.vdot(kron(u0, v0), Et@kron(u0, v0)).real
    e1 = np.vdot(kron(u1, v1), Et@kron(u1, v1)).real
    DU = np.sqrt(max(np.vdot(u0,u0).real*np.vdot(u1,u1).real-abs(np.vdot(u0,u1))**2, 0))
    DV = np.sqrt(max(np.vdot(v0,v0).real*np.vdot(v1,v1).real-abs(np.vdot(v0,v1))**2, 0))
    return zS, e0, e1, DU, DV

def ah_slack(u0, u1, v0, v1, dA=3, dB=3, t=2/3):
    zS, e0, e1, DU, DV = quantities(u0, u1, v0, v1, dA, dB, t)
    rhs = t*DU*DV + np.sqrt(max(e0, 0)*max(e1, 0))
    lhs = sum(abs(z) for z in zS.values())
    return rhs-lhs, lhs, rhs

def h_slack(u0, u1, v0, v1, dA=3, dB=3, t=2/3):
    zS, e0, e1, DU, DV = quantities(u0, u1, v0, v1, dA, dB, t)
    rhs = t*DU*DV + np.sqrt(max(e0, 0)*max(e1, 0))
    return rhs-abs(sum(zS.values()))

# ---- partial traces / ell_S from the operator side (independent route) ----
def ptr(C, dA, dB, which):
    T = C.reshape(dA, dB, dA, dB)
    if which == 'A':
        return np.einsum('abac->bc', T)
    if which == 'B':
        return np.einsum('abcb->ac', T)
    if which == 'AB':
        return np.array([[np.trace(C)]])
    return C

def nrm2(M):
    return float(np.sum(abs(M)**2))

def ell(C, dA, dB, S):
    if S == 'A':
        return nrm2(C)-nrm2(ptr(C, dA, dB, 'A'))
    if S == 'B':
        return nrm2(C)-nrm2(ptr(C, dA, dB, 'B'))
    if S == 'AB':
        return nrm2(C)-nrm2(ptr(C, dA, dB, 'A'))-nrm2(ptr(C, dA, dB, 'B'))+abs(np.trace(C))**2

def rc(*shape, rng):
    return rng.standard_normal(shape)+1j*rng.standard_normal(shape)
