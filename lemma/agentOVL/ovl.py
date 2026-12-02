"""Overlap-site core (agentOVL).
Site c = site 0 (most significant), A = remaining nA sites.
Anchors u0 = a(x)alpha, v0 = b(x)beta, a=|0>, b = g|0> + s|1>, e=|1> (a-perp in span{a,b}), q = s|0> - g|1> (b-perp).
u1 = sum_k |k> u_k, v1 = sum_k |k> v_k  (k in {0,1,2} = {a,e,r}).
w_kl(S') := z^A_{S'}(alpha,u_k,beta,v_l).
Sectors:  z_{S'}   = g w_00 + s w_01                (S' != empty)
          z_{S'c}  = t[ s w_01 - g (w_11 + w_22) ]  (all S')
"""
import sys
sys.path.insert(0, "/home/user/MAJOR/lemma/agentOVL")
import numpy as np, torch
from aht import *

def zA(al, x, be, y, nA, tt=t):
    """sector vector of z^A_{S'}(al,x,be,y) over S' (index 0 = empty set)"""
    if nA == 0:
        return (torch.vdot(al, x) * torch.vdot(y, be)).reshape(1)
    return sectors(Fvals(al, y, x, be, nA), nA, tt=tt)

def eA(x, y, nA, tt=t):
    if nA == 0:
        return torch.zeros((), dtype=torch.float64)
    return sectors(Fvals(x, y, x, y, nA), nA, tt=tt)[1:].sum().real

def eR(R, S, nA, tt=t):
    """bilinear energy e_A(R,S)=Tr[Etilde_A (R(x)S)] for PSD R,S given as lists of vectors"""
    return sum(eA(x, y, nA, tt) for x in R for y in S)

def wed2(a, b):
    return torch.clamp(torch.vdot(a, a).real*torch.vdot(b, b).real - torch.vdot(a, b).abs()**2, min=0)

def nrm2(a):
    return torch.vdot(a, a).real

def frame(al, be, u1, v1, g, nA):
    """returns dict of all overlap-site quantities"""
    s = np.sqrt(max(1-g*g, 0.0))
    DA = 3**nA
    U = u1.reshape(3, DA); V = v1.reshape(3, DA)
    w = {(k, l): zA(al, U[k], be, V[l], nA) for k in range(3) for l in range(3)}
    zN = g*w[0, 0][1:] + s*w[0, 1][1:]
    zC = t*(s*w[0, 1] - g*(w[1, 1] + w[2, 2]))
    lhs = sabs(zN).sum() + sabs(zC).sum()
    eps = eA(al, be, nA)
    e0 = (1+t*s*s)*eps + t*s*s
    # e1 via one-site split
    diag = sum(eA(U[k], V[l], nA) for k in range(3) for l in range(3))
    pairH = 0
    for k in range(3):
        for l in range(k+1, 3):
            X = torch.kron(U[k], V[l]) - torch.kron(U[l], V[k])
            pairH = pairH + nrm2(X) + (eA2(U[k], V[l], U[l], V[k], nA) if nA > 0 else 0)
    e1 = diag + t*pairH
    ua = U[0]; ue = U[1]; ur = U[2]
    vb = g*V[0] + s*V[1]; vq = s*V[0] - g*V[1]; vr = V[2]
    DU2 = wed2(al, ua) + nrm2(ue) + nrm2(ur)
    DV2 = wed2(be, vb) + nrm2(vq) + nrm2(vr)
    rhs = t*torch.sqrt(DU2*DV2 + 1e-30) + torch.sqrt(torch.clamp(e0*e1, min=0) + 1e-30)
    return dict(w=w, zN=zN, zC=zC, lhs=lhs, eps=eps, e0=e0, e1=e1, diag=diag, pairH=pairH,
                DU2=DU2, DV2=DV2, rhs=rhs, U=U, V=V, s=s)

def eA2(x1, y1, x2, y2, nA, tt=t):
    """||x1 y1 - x2 y2||_Etilde^2 = <(x1y1-x2y2)|Etilde_A|(x1y1-x2y2)>"""
    # Etilde form: <a b|E|c d> with sectors of <a b|F_K|c d>
    def form(a, b, c, d):
        return sectors(Fvals(a, b, c, d, nA), nA, tt=tt)[1:].sum()
    return (form(x1, y1, x1, y1) + form(x2, y2, x2, y2) - 2*form(x1, y1, x2, y2).real).real

def build(x, g, nA, th=None):
    """parameter vector -> (al, be, u1, v1). If th given: |<u0,u1>|=cos th, |<v0,v1>|=cos th."""
    DA = 3**nA; D = 3*DA
    al = cvec(x[:2*DA]); be = cvec(x[2*DA:4*DA])
    s = np.sqrt(max(1-g*g, 0.0))
    a = torch.tensor([1, 0, 0], dtype=CD); b = torch.tensor([g, s, 0], dtype=CD)
    u0 = torch.kron(a, al); v0 = torch.kron(b, be)
    p = x[4*DA:4*DA+2*D]; q = x[4*DA+2*D:4*DA+4*D]
    if th is None:
        u1 = cvec(p); v1 = cvec(q)
    else:
        gg = cvec(p); gg = gg - torch.vdot(u0, gg)*u0; gg = gg/torch.linalg.vector_norm(gg)
        hh = cvec(q); hh = hh - torch.vdot(v0, hh)*v0; hh = hh/torch.linalg.vector_norm(hh)
        u1 = np.cos(th)*u0 + np.sin(th)*gg; v1 = np.cos(th)*v0 + np.sin(th)*hh
    return al, be, u0, v0, u1, v1

def npar(nA):
    DA = 3**nA
    return 4*DA + 12*DA

def build2(x, g, nA, th=None):
    """like build but u1,v1 have zero r-letter (2-letter case at c)"""
    al, be, u0, v0, u1, v1 = build(x, g, nA, None)
    DA = 3**nA
    m = torch.ones(3*DA, dtype=torch.float64); m[2*DA:] = 0
    u1 = u1*m; v1 = v1*m
    if th is not None:
        gg = u1 - torch.vdot(u0, u1)*u0; gg = gg/torch.linalg.vector_norm(gg)
        hh = v1 - torch.vdot(v0, v1)*v0; hh = hh/torch.linalg.vector_norm(hh)
        u1 = np.cos(th)*u0 + np.sin(th)*gg; v1 = np.cos(th)*v0 + np.sin(th)*hh
    else:
        u1 = u1/torch.linalg.vector_norm(u1); v1 = v1/torch.linalg.vector_norm(v1)
    return al, be, u0, v0, u1, v1
