"""agentO1 library: four-state inequality (O1) quantities (conventions of agentTWB / agentSLT / agentOVR / agentS1).

m spectator sites, local dim d, subsets as bitmasks (bit j <-> site j).  Vectors are arrays of shape (d,)*m
(numpy or torch).  For unit phi0, phi1, chi0, chi1:
  x_R(a,b) = Tr rho^a_R rho^b_R ;   law(a,b)_E = <ab|Pi_E|ab> = walsh(x(a,b))_E
  c_R      = (1+t)^{m-|R|} (-t)^{|R|}            (G = sum_R c_R F_R)
  e(a,b)   = <ab|G-1|ab> = sum_R c_R x_R(a,b) - 1
  Z        = <phi0 chi1|G|phi1 chi0> = sum_R c_R Tr(X_R Y_R^dag),  X_R = Tr_{R^c}|phi1><phi0|, Y_R = Tr_{R^c}|chi1><chi0|
  piU = law(phi0,phi1), piV = law(chi0,chi1);  B_t = sum_E w_E sqrt(piU_E piV_E),  w_E = t^|E| (E even), t^{|E|-1} (odd)
  (O1)  t|Z| <= t B_t + sqrt(e00 e11)          gap := t|Z| - t B_t - sqrt(e00 e11)  (<= 0 required)
"""
import numpy as np
try:
    import torch
    torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
except Exception:  # pragma: no cover
    torch = None


def _is_t(X):
    return torch is not None and isinstance(X, torch.Tensor)


def popcount(m):
    return np.array([bin(R).count('1') for R in range(1 << m)])


def perm_for(R, m):
    inR = [j for j in range(m) if R >> j & 1]; out = [j for j in range(m) if not R >> j & 1]
    return inR + out, len(inR)


def mats(X, m, d):
    """list over R of M_R (d^|R| x d^{m-|R|}) with X = sum M_R[i,j]|i>_R|j>_{R^c}."""
    out = []
    for R in range(1 << m):
        p, r = perm_for(R, m)
        if _is_t(X):
            out.append(X.permute(*p).reshape(d ** r, -1))
        else:
            out.append(np.transpose(X, p).reshape(d ** r, -1))
    return out


def walsh(v, m):
    """out_E = 2^-m sum_R (-1)^{|R&E|} v_R."""
    w = v.reshape((2,) * m)
    if _is_t(v):
        H = torch.tensor([[1., 1.], [1., -1.]], dtype=v.dtype) / 2
        for j in range(m):
            w = torch.tensordot(H, w, dims=([1], [j])).movedim(0, j)
        return w.reshape(-1)
    H = np.array([[1., 1.], [1., -1.]]) / 2
    for j in range(m):
        w = np.moveaxis(np.tensordot(H, w, axes=([1], [j])), 0, j)
    return w.reshape(-1)


def _stack(lst, ref):
    return torch.stack(lst) if _is_t(ref) else np.array(lst)


def xR(MA, MB):
    """x_R = Tr rho^A_R rho^B_R = ||MA^dag MB||_F^2"""
    if _is_t(MA[0]):
        return torch.stack([((A.conj().T @ B).abs() ** 2).sum() for A, B in zip(MA, MB)])
    return np.array([np.sum(np.abs(A.conj().T @ B) ** 2) for A, B in zip(MA, MB)])


def crossR(MA0, MA1, MB0, MB1):
    """<A0 B1|F_R|A1 B0> = Tr(X_R Y_R^dag), X_R = MA1 MA0^dag, Y_R = MB1 MB0^dag   (complex)."""
    out = []
    for a0, a1, b0, b1 in zip(MA0, MA1, MB0, MB1):
        X = a1 @ a0.conj().T; Y = b1 @ b0.conj().T
        out.append((X * Y.conj()).sum())
    return _stack(out, MA0[0])


def weights(m, t):
    pc = popcount(m)
    c = np.array([(1 + t) ** (m - k) * (-t) ** k for k in pc])
    w = np.array([t ** k if k % 2 == 0 else t ** (k - 1) for k in pc])
    return pc, c, w


def sqrtp(a, b):
    if _is_t(a):
        return torch.sqrt(torch.clamp(a, min=0) * torch.clamp(b, min=0) + 1e-300)
    return np.sqrt(np.clip(a, 0, None) * np.clip(b, 0, None))


def quantities(p0, p1, c0, c1, m, d, t):
    """all O1 data. p0,p1 = phi0,phi1 ; c0,c1 = chi0,chi1 (shape (d,)*m)."""
    M = [mats(v, m, d) for v in (p0, p1, c0, c1)]
    pc, cR, wE = weights(m, t)
    T = _is_t(p0)
    cRt = torch.tensor(cR) if T else cR
    wEt = torch.tensor(wE) if T else wE
    x = {}
    for (i, j) in [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)]:
        x[(i, j)] = xR(M[i], M[j])
    en = lambda key: (cRt * x[key]).sum() - 1
    e00, e11, e01, e10 = en((0, 2)), en((1, 3)), en((0, 3)), en((1, 2))
    cr = crossR(M[0], M[1], M[2], M[3])
    Z = ((cRt.to(cr.dtype) if T else cRt) * cr).sum()
    piU = walsh(x[(0, 1)], m); piV = walsh(x[(2, 3)], m)
    B = (wEt * sqrtp(piU, piV)).sum()
    absZ = Z.abs() if T else abs(Z)
    gap = t * absZ - t * B - sqrtp(e00, e11)
    return dict(e00=e00, e11=e11, e01=e01, e10=e10, Z=Z, absZ=absZ, piU=piU, piV=piV, B=B, gap=gap, cross=cr,
                x=x, cR=cR, wE=wE, pc=pc)


# ---------------------------------------------------------------- brute force (independent) check for small m
def brute(p0, p1, c0, c1, m, d, t):
    """build G on two copies explicitly and compute Z, e_kl, piU, piV, B."""
    D = d ** m
    P = np.eye(d * d) * 0
    F1 = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            F1[b * d + a, a * d + b] = 1
    Pa = (np.eye(d * d) - F1) / 2; Ps = (np.eye(d * d) + F1) / 2
    # two-copy space ordering: copy1 sites (m), copy2 sites (m); build site-paired operator then permute
    def sitewise(ops):
        # ops: list of m operators on (copy1 site j, copy2 site j); returns operator on copy1 (x) copy2
        O = np.array([[1.0]])
        for op in ops:
            O = np.kron(O, op)
        # O acts on (s1_1 s2_1 s1_2 s2_2 ...) ; permute to (s1_1..s1_m s2_1..s2_m)
        perm = [2 * j for j in range(m)] + [2 * j + 1 for j in range(m)]
        O = O.reshape([d] * (4 * m))
        O = O.transpose(perm + [2 * m + q for q in perm])
        return O.reshape(D * D, D * D)
    G = sitewise([np.eye(d * d) + 2 * t * Pa] * m)
    def Pi(E):
        return sitewise([Pa if E >> j & 1 else Ps for j in range(m)])
    v = lambda a, b: np.kron(a.reshape(-1), b.reshape(-1))
    Z = np.vdot(v(p0, c1), G @ v(p1, c0))
    e = lambda a, b: np.real(np.vdot(v(a, b), G @ v(a, b))) - 1
    piU = np.array([np.real(np.vdot(v(p0, p1), Pi(E) @ v(p0, p1))) for E in range(1 << m)])
    piV = np.array([np.real(np.vdot(v(c0, c1), Pi(E) @ v(c0, c1))) for E in range(1 << m)])
    _, _, wE = weights(m, t)
    B = np.sum(wE * np.sqrt(np.clip(piU, 0, None) * np.clip(piV, 0, None)))
    return dict(Z=Z, e00=e(p0, c0), e11=e(p1, c1), e01=e(p0, c1), e10=e(p1, c0), piU=piU, piV=piV, B=B, G=G, Pi=Pi)


# ---------------------------------------------------------------- states
def zeros(m, d=2):
    v = np.zeros(d ** m, complex); v[0] = 1; return v.reshape((d,) * m)


def basis(bits, d=2):
    v = np.zeros(d ** len(bits), complex); v[int(''.join(map(str, bits)), d)] = 1; return v.reshape((d,) * len(bits))


def wst(m, d=2):
    v = np.zeros(d ** m, complex)
    for j in range(m):
        v[d ** j] = 1
    return (v / np.linalg.norm(v)).reshape((d,) * m)


def ghz(m, d=2, sign=1):
    v = np.zeros(d ** m, complex); v[0] = 1; v[-1] = sign
    return (v / np.linalg.norm(v)).reshape((d,) * m)


def dicke(m, k, d=2):
    v = np.zeros(d ** m, complex)
    for idx in range(d ** m):
        digs = np.base_repr(idx, d).zfill(m)
        if all(c in '01' for c in digs) and digs.count('1') == k:
            v[idx] = 1
    return (v / np.linalg.norm(v)).reshape((d,) * m)


def bellprod(m, d=2, kind=0):
    """product of Bell pairs on (0,1),(2,3),... (+ |0> on a leftover site). kind selects the Bell state."""
    bells = [np.array([1, 0, 0, 1]) / np.sqrt(2), np.array([0, 1, 1, 0]) / np.sqrt(2),
             np.array([1, 0, 0, -1]) / np.sqrt(2), np.array([0, 1, -1, 0]) / np.sqrt(2)]
    b = bells[kind % 4]
    if d > 2:
        bb = np.zeros(d * d, complex)
        for a in range(2):
            for c in range(2):
                bb[a * d + c] = b[a * 2 + c]
        b = bb
    v = np.array([1.0 + 0j])
    j = 0
    while j + 1 < m:
        v = np.kron(v, b); j += 2
    if j < m:
        e0 = np.zeros(d, complex); e0[0] = 1; v = np.kron(v, e0)
    return v.reshape((d,) * m)


def randstate(m, d, rng):
    v = rng.standard_normal(d ** m) + 1j * rng.standard_normal(d ** m)
    return (v / np.linalg.norm(v)).reshape((d,) * m)


def randprod(m, d, rng):
    v = np.array([1.0 + 0j])
    for _ in range(m):
        a = rng.standard_normal(d) + 1j * rng.standard_normal(d); v = np.kron(v, a / np.linalg.norm(a))
    return v.reshape((d,) * m)


def normalize(v):
    return v / np.linalg.norm(v)


def structured(m, d):
    Z = zeros(m, d); W = wst(m, d); G = ghz(m, d); G2 = ghz(m, d, -1)
    S = {'Z': Z, 'W': W, 'G': G, 'G-': G2}
    if m >= 2:
        S['D2'] = dicke(m, 2, d); S['B0'] = bellprod(m, d, 0); S['B1'] = bellprod(m, d, 1); S['B3'] = bellprod(m, d, 3)
        one = np.zeros(d ** m, complex); one[d ** m - 1 if d == 2 else int('1' * m, d)] = 1
        S['1'] = one.reshape((d,) * m)
        x = np.zeros(d ** m, complex); x[1] = 1; S['e1'] = x.reshape((d,) * m)
    return S


# ---------------------------------------------------------------- derived quantities for candidate statements
def subset_alt(v, m):
    """out_S = sum_{R subset S} (-1)^{|R|} v_R   (so <X|L_S|Y> from <X|F_R|Y>)."""
    w = v.reshape((2,) * m)
    if _is_t(v):
        H = torch.tensor([[1., 0.], [1., -1.]], dtype=v.dtype)
        for j in range(m):
            w = torch.tensordot(H, w, dims=([1], [j])).movedim(0, j)
        return w.reshape(-1)
    H = np.array([[1., 0.], [1., -1.]])
    for j in range(m):
        w = np.moveaxis(np.tensordot(H, w, axes=([1], [j])), 0, j)
    return w.reshape(-1)


def extras(q, m, t):
    """adds: oo = <p|q> = <phi0|phi1><chi1|chi0>, Ahat cross, Beven, Bodd, sector data."""
    T = _is_t(q['B'])
    pc = q['pc']
    ev = np.array([1.0 if k % 2 == 0 else 0.0 for k in pc])
    evt = torch.tensor(ev) if T else ev
    wEt = torch.tensor(q['wE']) if T else q['wE']
    sp = sqrtp(q['piU'], q['piV'])
    q['Beven'] = (wEt * evt * sp).sum(); q['Bodd'] = (wEt * (1 - evt) * sp).sum()
    q['oo'] = q['cross'][0]                      # R = 0 : <p|q>
    q['Ahx'] = q['Z'] - q['oo']                  # <p|Ahat|q>
    q['secZ'] = subset_alt(q['cross'], m)        # <p|L_S|q>
    q['sec00'] = subset_alt(q['x'][(0, 2)], m)   # <A0|L_S|A0>
    q['sec11'] = subset_alt(q['x'][(1, 3)], m)
    return q
