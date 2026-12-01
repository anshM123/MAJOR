"""Killer families at n = 2, 3, 4 (C as 3^n x 3^n matrices)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from scout import *

e = np.eye(3, dtype=complex)
def ghz(n, a=1.0, b=1.0):
    return a*np.outer(ket('0'*n), ket('0'*n)) + b*np.outer(ket('1'*n), ket('1'*n))
def gsci(n):
    a = e[0]; b = 0.5*e[0]+np.sqrt(3)/2*e[1]
    an = kron_all([a]*n); bn = kron_all([b]*n)
    return np.outer(an, an.conj())+np.outer(bn, bn.conj())
def ck(k, n=3):
    x = k*ket('000')-ket('110'); y = k*ket('100')-ket('002')-ket('211')
    C = np.outer(x, x.conj())+np.outer(y, y.conj())
    return pad(C, n-3)
def killer(n=3):
    u=25*ket('000')+ket('200')+ket('020')+5*ket('012'); v=25*ket('111')+5*ket('201')+5*ket('021')+ket('112')
    aa=5*ket('000')+ket('011'); bb=5*ket('111')+ket('001')
    return pad(np.outer(u,aa.conj())+np.outer(v,bb.conj()), n-3)
def dicke(m, k):
    """qubit Dicke state D_{m,k} inside (C^3)^m."""
    import itertools
    v = np.zeros(3**m, complex); cnt = 0
    for pos in itertools.combinations(range(m), k):
        st = ['0']*m
        for p in pos: st[p] = '1'
        v[int(''.join(st), 3)] += 1; cnt += 1
    return v/np.sqrt(cnt)
def dicke_flip(n, f):
    m = n-1; f = np.array(f, float); f = f/np.linalg.norm(f)
    p = sum(f[k]*dicke(m, k) for k in range(len(f)))
    q = sum((-1)**k*f[k]*dicke(m, k) for k in range(len(f)))
    P = np.diag([1, 1, 0]).astype(complex)
    return np.kron(P/np.sqrt(2), np.outer(p, q.conj()))
def equality(n):
    P = np.diag([1, 1, 0]).astype(complex); return pad(P, n-1)
def tilted(n, th):
    P = np.diag([1, 1, 0]).astype(complex); bt = np.cos(th)*e[0]+np.sin(th)*e[1]
    return pad(np.kron(P, np.outer(e[0], bt.conj())), n-2)
def branches(n):
    """three-branch B3_2-type vectors: alpha_0=|00>a0^{n-2}, alpha_+=|01>a+^{n-2}, alpha_-=|10>a-^{n-2}."""
    a0 = e[0]; ap = (e[0]+2*e[1])/np.sqrt(5); am = (e[0]-2*e[1])/np.sqrt(5)
    m = n-2
    al = [kron_all([e[0], e[0]]+[a0]*m), kron_all([e[0], e[1]]+[ap]*m), kron_all([e[1], e[0]]+[am]*m)]
    be = [kron_all([e[2], e[2]]+[a]*m) for a in (a0, ap, am)]
    return al, be
def b3_family(n):
    al, be = branches(n)
    p = sum(al)/np.sqrt(3)
    out = {}
    # PSD planes inside the branch span
    out['B3 span(p, a0-a+)'] = (lambda x,y: np.outer(x,x.conj())+np.outer(y,y.conj()))(p, al[0]-al[1])
    out['B3 span(a0,a+)'] = np.outer(al[0],al[0].conj())+np.outer(al[1],al[1].conj())
    out['B3 p p^ + (a0)(b0)^'] = np.outer(p,p.conj())+np.outer(al[0]-p*np.vdot(p,al[0]), be[0].conj())
    out['B3 a0 b0^ + a+ b+^'] = np.outer(al[0],be[0].conj())+np.outer(al[1],be[1].conj())
    out['B3 a0 a+^ + a+ a-^'] = np.outer(al[0],al[1].conj())+np.outer(al[1],al[2].conj())
    return out

def families(n, rng=None):
    if rng is None: rng = np.random.default_rng(1)
    F = {}
    F['equality'] = equality(n)
    F['tilted pi/2'] = tilted(n, np.pi/2)
    F['GHZ+'] = ghz(n); F['GHZ-'] = ghz(n, 1, -1); F['GHZ(1,.5)'] = ghz(n, 1, .5)
    F['GSCI'] = gsci(n)
    if n >= 3:
        for k in (2, 5, 10): F[f'C_k k={k}'] = ck(k, n)
        F['ua+vb killer'] = killer(n)
        F.update(b3_family(n))
    for f in ([1, .4, .08], [1, 1, 1], [1, .2]):
        if len(f)-1 <= n-1: F[f'Dicke flip f={f}'] = dicke_flip(n, f)
    for j in range(3):
        D = 3**n
        U = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); V = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))
        F[f'random {j}'] = U@V.conj().T
    # near-equality perturbation
    D = 3**n; P = equality(n); X, Y = balanced(P)
    for eps in (0.05, 0.3):
        dX = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); dY = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))
        F[f'near-eq eps={eps}'] = (X+eps*dX/np.sqrt(D))@(Y+eps*dY/np.sqrt(D)).conj().T
    return F
