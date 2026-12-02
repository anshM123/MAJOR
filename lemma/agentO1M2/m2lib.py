"""agentO1M2 library: (O1) quantities, self-contained (numpy + torch), any m, d.
Vectors: flat arrays of length d^m (site 0 most significant).
 x_R(a,b) = Tr rho^a_R rho^b_R ; pattern law_E(a,b) = <ab|Pi_E|ab> = Walsh transform of x
 G = sum_R c_R F_R , c_R = (1+t)^{m-|R|}(-t)^{|R|}
 Z = <phi0 chi1|G|phi1 chi0>,  e(a,b) = <ab|G-1|ab>,  B_t = sum_E w_E sqrt(piU_E piV_E)
 gap(O1) = t|Z| - t B_t - sqrt(e00 e11)   (<= 0 required)
"""
import numpy as np, itertools
import torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)

def isT(x): return isinstance(x, torch.Tensor)
def popc(m): return np.array([bin(R).count('1') for R in range(1 << m)])

def mats(X, m, d):
    out = []
    for R in range(1 << m):
        inR = [j for j in range(m) if R >> (m-1-j) & 1]; outR = [j for j in range(m) if not R >> (m-1-j) & 1]
        r = len(inR)
        Xr = X.reshape((d,)*m)
        if isT(X): out.append(Xr.permute(*(inR+outR)).reshape(d**r, -1))
        else: out.append(np.transpose(Xr, inR+outR).reshape(d**r, -1))
    return out
# bit convention: R bit (m-1-j) <-> site j ; so R as integer with site 0 = MSB, consistent with E ordering below

def walsh(v, m):
    """out_E = 2^-m sum_R (-1)^{|R&E|} v_R"""
    if isT(v):
        Hm = torch.tensor([[1.,1.],[1.,-1.]], dtype=v.dtype)/2; w = v.reshape((2,)*m)
        for j in range(m): w = torch.tensordot(Hm, w, dims=([1],[j])).movedim(0, j)
        return w.reshape(-1)
    Hm = np.array([[1.,1.],[1.,-1.]])/2; w = v.reshape((2,)*m)
    for j in range(m): w = np.moveaxis(np.tensordot(Hm, w, axes=([1],[j])), 0, j)
    return w.reshape(-1)

def xR(MA, MB):
    if isT(MA[0]): return torch.stack([((A.conj().T @ B).abs()**2).sum() for A, B in zip(MA, MB)])
    return np.array([np.sum(np.abs(A.conj().T @ B)**2) for A, B in zip(MA, MB)])

def crossR(MA0, MA1, MB0, MB1):
    out = []
    for a0, a1, b0, b1 in zip(MA0, MA1, MB0, MB1):
        X = a1 @ a0.conj().T; Y = b1 @ b0.conj().T
        out.append((X * Y.conj()).sum())
    return torch.stack(out) if isT(MA0[0]) else np.array(out)

def coeffs(m, t):
    pc = popc(m)
    c = np.array([(1+t)**(m-k)*(-t)**k for k in pc])
    w = np.array([t**k if k % 2 == 0 else t**(k-1) for k in pc])
    beta = max(2*t-1, 0.0)
    wb = np.array([beta**k for k in pc])
    return pc, c, w, wb

def sq(a, b):
    if isT(a): return torch.sqrt(torch.clamp(a, min=0)*torch.clamp(b, min=0) + 1e-300)
    return np.sqrt(np.clip(a, 0, None)*np.clip(b, 0, None))

def Q(p0, p1, c0, c1, m, d, t):
    M = [mats(v, m, d) for v in (p0, p1, c0, c1)]
    pc, cR, wE, wB = coeffs(m, t)
    T = isT(p0)
    cv = torch.tensor(cR) if T else cR; wv = torch.tensor(wE) if T else wE; bv = torch.tensor(wB) if T else wB
    x = {k: xR(M[k[0]], M[k[1]]) for k in [(0,1),(2,3),(0,2),(1,3),(0,3),(1,2),(0,0),(1,1),(2,2),(3,3)]}
    en = lambda k: (cv*x[k]).sum() - 1
    cr = crossR(M[0], M[1], M[2], M[3])
    Z = ((cv.to(cr.dtype) if T else cv)*cr).sum()
    piU = walsh(x[(0,1)], m); piV = walsh(x[(2,3)], m)
    sp = sq(piU, piV)
    B = (wv*sp).sum(); Bp = (bv*sp).sum()
    e00, e11, e01, e10 = en((0,2)), en((1,3)), en((0,3)), en((1,2))
    aZ = Z.abs() if T else abs(Z)
    r = dict(Z=Z, aZ=aZ, e00=e00, e11=e11, e01=e01, e10=e10, piU=piU, piV=piV, B=B, Bp=Bp, x=x, cross=cr, cR=cR, wE=wE, pc=pc)
    r['gap'] = t*aZ - t*B - sq(e00, e11)
    r['gapP1'] = aZ - Bp - sq(e00, e11)
    r['gapPk'] = aZ - Bp - sq(e00, e11)/t
    return r

def gap(p0, p1, c0, c1, m, d, t): return Q(p0, p1, c0, c1, m, d, t)['gap']

# ------------------------------------------------ brute force
def brute(p0, p1, c0, c1, m, d, t):
    D = d**m
    F1 = np.zeros((d*d, d*d))
    for a in range(d):
        for b in range(d): F1[b*d+a, a*d+b] = 1
    Pa = (np.eye(d*d)-F1)/2; Ps = (np.eye(d*d)+F1)/2
    def sitewise(ops):
        O = np.array([[1.0]])
        for op in ops: O = np.kron(O, op)
        perm = [2*j for j in range(m)] + [2*j+1 for j in range(m)]
        O = O.reshape([d]*(4*m)).transpose(perm + [2*m+q for q in perm])
        return O.reshape(D*D, D*D)
    G = sitewise([np.eye(d*d)+2*t*Pa]*m)
    Pi = lambda E: sitewise([Pa if (E >> (m-1-j)) & 1 else Ps for j in range(m)])
    v = lambda a, b: np.kron(a.reshape(-1), b.reshape(-1))
    Z = np.vdot(v(p0, c1), G@v(p1, c0))
    e = lambda a, b: np.real(np.vdot(v(a, b), G@v(a, b))) - 1
    piU = np.array([np.real(np.vdot(v(p0, p1), Pi(E)@v(p0, p1))) for E in range(1 << m)])
    piV = np.array([np.real(np.vdot(v(c0, c1), Pi(E)@v(c0, c1))) for E in range(1 << m)])
    _, _, wE, _ = coeffs(m, t)
    B = np.sum(wE*np.sqrt(np.clip(piU, 0, None)*np.clip(piV, 0, None)))
    gap = t*abs(Z) - t*B - np.sqrt(max(e(p0, c0)*e(p1, c1), 0))
    return dict(Z=Z, e00=e(p0, c0), e11=e(p1, c1), piU=piU, piV=piV, B=B, gap=gap, G=G, Pi=Pi)

# ------------------------------------------------ states
def unit(v): v = np.asarray(v, complex).reshape(-1); return v/np.linalg.norm(v)
def ket(s, d=2):
    v = np.zeros(d**len(s), complex); v[int(s, d)] = 1; return v
def kron(*a):
    out = np.array([1.0+0j])
    for x in a: out = np.kron(out, x)
    return out
BELL = unit([1, 0, 0, 1])
def wst(m): v = np.zeros(2**m, complex); [v.__setitem__(2**j, 1) for j in range(m)]; return unit(v)
def ghz(m, s=1): v = np.zeros(2**m, complex); v[0] = 1; v[-1] = s; return unit(v)
def randstate(D, rng, real=False):
    v = rng.standard_normal(D) + (0 if real else 1j*rng.standard_normal(D)); return unit(v)

# ------------------------------------------------ extra pieces: phased overlaps, cross energies
def extra(p0, p1, c0, c1, m, d, t):
    """phase phi1, chi1 so that <phi0|phi1> >= 0, <chi0|chi1> >= 0; return dict with o_U, o_V, a=<A0|Ah|A1>, c=<p|Ah|q>"""
    def ph(x, y):
        o = np.vdot(x, y); return y*np.exp(-1j*np.angle(o)) if abs(o) > 1e-15 else y
    p1 = ph(p0, p1); c1 = ph(c0, c1)
    q = Q(p0, p1, c0, c1, m, d, t)
    D = d**m
    # cross energies via polarisation of G-norm quadratic forms: use brute G-free formula with x_R
    oU = np.vdot(p0, p1).real; oV = np.vdot(c0, c1).real
    Z = q['Z']; cc = Z - oU*oV           # <p|q> = <phi0|phi1><chi1|chi0> = oU oV
    # a = <A0|Ahat|A1> = <phi0 chi0|G|phi1 chi1> - oU oV ; compute <phi0 chi0|G|phi1 chi1> as Z of relabelled quadruple (chi0<->chi1)
    Za = Q(p0, p1, c1, c0, m, d, t)['Z']
    aa = Za - oU*oV
    q.update(oU=oU, oV=oV, c=cc, a=aa, Za=Za, states=(p0, p1, c0, c1))
    q['sqpi0'] = np.sqrt(max(q['piU'][0].real*q['piV'][0].real, 0))
    return q

def QX(p0, p1, c0, c1, m, d, t):
    """torch/numpy: Q plus phased quantities. phases: rotate phi1, chi1 so <phi0|phi1>, <chi0|chi1> >= 0."""
    T = isT(p0)
    def ph(x, y):
        o = (x.conj()*y).sum()
        if not T: return y*np.exp(-1j*np.angle(o))
        a = o.abs()
        return y*(o.conj()/(a+1e-300))
    p1 = ph(p0, p1); c1 = ph(c0, c1)
    q = Q(p0, p1, c0, c1, m, d, t)
    oU = (p0.conj()*p1).sum().real; oV = (c0.conj()*c1).sum().real
    Za = Q(p0, p1, c1, c0, m, d, t)['Z']
    q.update(oU=oU, oV=oV, c=q['Z']-oU*oV, a=Za-oU*oV)
    q['sqpi0'] = sq(q['piU'][0], q['piV'][0])
    q['s00'] = sq(q['e00'], q['e11']); q['s01'] = sq(q['e01'], q['e10'])
    absc = q['c'].abs() if T else abs(q['c'])
    q['absc'] = absc
    q['T3'] = q['sqpi0'] + (1-t)/(4*t)*(q['s00'] + q['a'].real + q['s01'] + q['c'].real)
    q['gapT3'] = q['oU']*q['oV'] - q['T3']                       # Theorem 3 (proved for t<=1/sqrt2): <=0
    q['gapTri'] = t*(q['oU']*q['oV'] + absc) - t*q['B'] - q['s00']  # O1 with |Z| -> o + |c|
    q['gapC3'] = t*(q['T3'] + absc) - t*q['B'] - q['s00']
    pc = q['pc']; ev = np.array([1.0 if k % 2 == 0 else 0.0 for k in pc]); evt = torch.tensor(ev) if T else ev
    wv = torch.tensor(q['wE']) if T else q['wE']
    spp = sq(q['piU'], q['piV'])
    q['Beven'] = (wv*evt*spp).sum(); q['Bodd'] = (wv*(1-evt)*spp).sum()
    kap = (1-t)/t
    q['gapS4p'] = q['oU']*q['oV'] - q['Beven'] + (2*t-1)*q['Bodd'] - kap*q['s00']     # (S4')
    q['gapAQ'] = absc - q['s00'] - 2*t*q['Bodd']                                         # (AQ)
    q['gapS4e'] = q['oU']*q['oV'] - q['sqpi0'] - kap*q['s00']
    q['gapS4'] = q['oU']*q['oV'] - q['B'] - kap*q['s00']
    # c_empty = <A0|Pi_0|A1> = 2^-m sum_R <A0|F_R|A1> ; <A0|F_R|A1> = Z_R-part of relabelled quadruple: cross with chi0<->chi1
    qa = Q(p0, p1, c1, c0, m, d, t)
    cr = qa['cross']                     # <phi0 chi0|F_R|phi1 chi1> for each R
    c0 = cr.sum()/2**m
    q['c0'] = c0
    absc0 = c0.abs() if T else abs(c0)
    q['gapS4c'] = q['oU']*q['oV'] - absc0 - (q['Beven'] - q['sqpi0']) + (2*t-1)*q['Bodd'] - kap*q['s00']
    q['gapS4c0'] = q['oU']*q['oV'] - absc0 + (2*t-1)*q['Bodd'] - kap*q['s00']
    q['gapLC'] = absc0 - q['sqpi0']
    sg = np.array([(-t)**k for k in pc]); sgt = torch.tensor(sg) if T else sg
    q['Bsign'] = (sgt*spp).sum()
    q['gapS4t'] = q['oU']*q['oV'] - q['Bsign'] - kap*q['s00']
    q['gapS4t0'] = q['oU']*q['oV'] - q['Bsign']
    return q
