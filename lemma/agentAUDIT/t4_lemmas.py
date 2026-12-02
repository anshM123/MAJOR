"""T4: independent tests of the intermediate lemmas (own implementation).
Ratios R are arranged so that a violation of the lemma is R > 1."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, time
torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)
EPS = torch.tensor([[0., 1.], [-1., 0.]], dtype=torch.complex128)

def cplx(p, shape):
    n = int(np.prod(shape))
    return torch.complex(p[:n].reshape(shape), p[n:2*n].reshape(shape))

def ptr(C, dA, dB, w):
    T = C.reshape(dA, dB, dA, dB)
    return torch.einsum('abac->bc', T) if w == 'A' else torch.einsum('abcb->ac', T)

def n2(M):
    return (M.abs()**2).sum()

def ell(C, dA, dB, S):
    if S == 'A':
        return n2(C)-n2(ptr(C, dA, dB, 'A'))
    if S == 'B':
        return n2(C)-n2(ptr(C, dA, dB, 'B'))
    return n2(C)-n2(ptr(C, dA, dB, 'A'))-n2(ptr(C, dA, dB, 'B'))+torch.trace(C).abs()**2

def Gk(K, p, q, r, s):
    if K == '':
        return (p.conj()*r).sum()*(q.conj()*s).sum()
    if K == 'A':
        return torch.einsum('ab,cd,cb,ad->', p.conj(), q.conj(), r, s)
    if K == 'B':
        return torch.einsum('ab,cd,ad,cb->', p.conj(), q.conj(), r, s)
    return (p.conj()*s).sum()*(q.conj()*r).sum()

def Dsite(X, dA, dB, site):
    """(D^A)^2 = 1/2<u0u1|(1-F_A)(1+F_B)|u0u1>, X columns u0,u1 (D x 2)."""
    u0, u1 = X[:, 0].reshape(dA, dB), X[:, 1].reshape(dA, dB)
    g = {K: Gk(K, u0, u1, u0, u1) for K in ('', 'A', 'B', 'AB')}
    sA = -1 if site == 'A' else 1
    val = 0.5*(g['']+sA*g['A']-sA*g['B']-g['AB']).real
    return torch.sqrt(torch.clamp(val, min=1e-30))

def Tmat(X, dB):      # dA = 2
    psi = X.reshape(2, dB, 2)
    return torch.einsum('ac,kl,abk,cdl->bd', EPS, EPS, psi, psi)

def Smat(X, dA):      # dB = 2
    psi = X.reshape(dA, 2, 2)
    return torch.einsum('bd,kl,abk,cdl->ac', EPS, EPS, psi, psi)

def detpair(S1, S2):
    return torch.trace(S1)*torch.trace(S2)-torch.trace(S1@S2)

def iso(p, d, k):
    """d x k isometry from parameters."""
    M = cplx(p, (d, k))
    Q, R = torch.linalg.qr(M)
    return Q

def sl2(p):
    M = cplx(p, (2, 2))
    return M/torch.sqrt(torch.linalg.det(M))

# ---------------- lemma ratios ----------------
def R_P1(p, dA, dB):
    D = dA*dB
    X = cplx(p[:4*D], (D, 2)); Y = cplx(p[4*D:8*D], (D, 2))
    C = X@Y.conj().T
    return -ell(C, dA, dB, 'A')/(2*Dsite(X, dA, dB, 'A')*Dsite(Y, dA, dB, 'A'))
NP_P1 = lambda dA, dB: 8*dA*dB

def R_W2(p):
    X = cplx(p[:16], (4, 2)); Y = cplx(p[16:32], (4, 2))
    C = X@Y.conj().T
    lam = torch.linalg.svdvals(Tmat(X, 2)/2); mu = torch.linalg.svdvals(Tmat(Y, 2)/2)
    corr = 0.5*detpair(Smat(X, 2), Smat(Y, 2)).abs()
    return (corr-ell(C, 2, 2, 'A'))/(2*(lam*mu).sum())
def R_W2d(p):
    X = cplx(p[:16], (4, 2)); Y = cplx(p[16:32], (4, 2))
    C = X@Y.conj().T
    E = torch.kron(EPS, EPS)
    lam = torch.linalg.svdvals(Tmat(X, 2)/2); mu = torch.linalg.svdvals(Tmat(Y, 2)/2)
    corr = 0.5*torch.trace(C@E@C.T@E).abs()
    return (corr-ell(C, 2, 2, 'A'))/(2*(lam*mu).sum())
def R_P1xB(p):   # mirror: ell_B >= -1/2||S||||S|| + 1/2|<T,T>|
    X = cplx(p[:16], (4, 2)); Y = cplx(p[16:32], (4, 2))
    C = X@Y.conj().T
    corr = 0.5*detpair(Tmat(X, 2), Tmat(Y, 2)).abs()
    return (corr-ell(C, 2, 2, 'B'))/(0.5*torch.linalg.norm(Smat(X, 2))*torch.linalg.norm(Smat(Y, 2)))

def Splane(X, Vb):
    """S-matrix of X (dA=2,dB=3) compressed on B to the plane with orthonormal basis Vb (3x2)."""
    psi = X.reshape(2, 3, 2)
    comp = torch.einsum('bj,abk->ajk', Vb.conj(), psi)
    return Smat(comp.reshape(4, 2), 2)

def R_P84(p):
    X = cplx(p[:24], (6, 2)); Y = cplx(p[24:48], (6, 2))
    Vw = iso(p[48:60], 3, 2); Vw2 = iso(p[60:72], 3, 2)
    C = X@Y.conj().T
    corr = 0.5*detpair(Splane(X, Vw), Splane(Y, Vw2)).abs()
    return (corr-ell(C, 2, 3, 'A'))/(0.5*torch.linalg.norm(Tmat(X, 3))*torch.linalg.norm(Tmat(Y, 3)))

def R_GSLp(p):
    X = cplx(p[:36], (9, 2)); Y = cplx(p[36:72], (9, 2))
    W = [sl2(p[72+8*i:80+8*i]) for i in range(3)]
    Y_ = Y.conj().T
    lhs = ell(X@W[0]@Y_, 3, 3, 'A')+ell(X@W[1]@Y_, 3, 3, 'B')+ell(X@W[2]@Y_, 3, 3, 'AB')
    rhs = 2*(Dsite(X, 3, 3, 'A')*Dsite(Y, 3, 3, 'A')+Dsite(X, 3, 3, 'B')*Dsite(Y, 3, 3, 'B'))
    return -lhs/rhs

def R_PL1(p):   # phased L1 = AH2(1) in the reformulated form, unit phases
    X = cplx(p[:36], (9, 2)); Y = cplx(p[36:72], (9, 2))
    ph = p[72:75]
    Y_ = Y.conj().T
    Cs = [X@torch.diag(torch.exp(1j*torch.stack([torch.zeros(()), ph[i]])).to(torch.complex128))@Y_ for i in range(3)]
    lhs = ell(Cs[0], 3, 3, 'A')+ell(Cs[1], 3, 3, 'B')+ell(Cs[2], 3, 3, 'AB')
    sv = torch.linalg.svdvals(Cs[0])
    return -lhs/(2*sv[0]*sv[1])

TESTS = {
    'P1(3,3)': (lambda p: R_P1(p, 3, 3), NP_P1(3, 3)),
    'P1(2,3)': (lambda p: R_P1(p, 2, 3), NP_P1(2, 3)),
    'P1(3,2)': (lambda p: R_P1(p, 3, 2), NP_P1(3, 2)),
    'W2': (R_W2, 32), 'W2d': (R_W2d, 32), 'P1xB': (R_P1xB, 32),
    'Prop8.4': (R_P84, 72), 'GSLprime(3,3)': (R_GSLp, 96), 'phasedL1(3,3)': (R_PL1, 75),
}

def opt(f, p0, iters=400):
    p = p0.clone().requires_grad_(True)
    o = torch.optim.LBFGS([p], lr=1, max_iter=iters, line_search_fn='strong_wolfe',
                          tolerance_grad=1e-13, tolerance_change=1e-15)
    def cl():
        o.zero_grad(); l = -f(p); l.backward(); return l
    try:
        o.step(cl)
    except Exception:
        pass
    with torch.no_grad():
        return float(f(p.detach())), p.detach()

if __name__ == '__main__':
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    nst = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    names = sys.argv[3].split(';') if len(sys.argv) > 3 else list(TESTS)
    for name in names:
        f, npar = TESTS[name]
        t0 = time.time()
        # random sampling first
        with torch.no_grad():
            rs = [float(f(torch.tensor(rng.standard_normal(npar)))) for _ in range(300)]
        best = -1e9
        for s in range(nst):
            sc = rng.choice([0.3, 1.0, 3.0])
            R, p = opt(f, torch.tensor(sc*rng.standard_normal(npar)))
            if np.isfinite(R):
                best = max(best, R)
        print(f'{name:15s} random max R = {max(rs):.6f}; adversarial max R-1 = {best-1:+.3e}  ({time.time()-t0:.0f}s)', flush=True)
