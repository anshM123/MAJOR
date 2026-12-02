"""T6: remaining internal steps: P1 internals (Steps 0-5), Lemma 2.1 covariance of ell_A,
L1 (SV2) proof ingredients and adversarial L1 / SV2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from acore import ell, ops, rc, ptr, nrm2
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
worst = {}
def upd(k, v):
    worst[k] = max(worst.get(k, -np.inf), v)

def swapL_ops(dA, dB):
    """operators on (A B L)(A' B' L'), index order a1 b1 l1 a2 b2 l2"""
    D = dA*dB*2; I = np.eye(D*D)
    def perm(p):
        return I.reshape(dA, dB, 2, dA, dB, 2, D*D).transpose(*p, 6).reshape(D*D, D*D)
    return I, perm((3, 1, 2, 0, 4, 5)), perm((0, 4, 2, 3, 1, 5)), perm((0, 1, 5, 3, 4, 2))

def DA2(u0, u1, dA, dB):
    o = ops(dA, dB); x = np.kron(u0, u1)
    return 0.5*np.vdot(x, (o['I']-o['FA'])@(o['I']+o['FB'])@x).real

# ---------- P1 Step 0: G_A(psi) = (D^A_U)^2 and <psi phi|L_A x F_L|psi phi> = E0+E1+2Re zeta ----------
for dA, dB in ((2, 2), (3, 2), (2, 3)):
    I, FA, FB, FL = swapL_ops(dA, dB)
    PaA = (I-FA)/2; PaL = (I-FL)/2
    for _ in range(20):
        u0, u1, v0, v1 = [rc(dA*dB, rng=rng) for _ in range(4)]
        psi = (u0[:, None]*np.array([1, 0])+u1[:, None]*np.array([0, 1])).reshape(-1)
        phi = (v0[:, None]*np.array([1, 0])+v1[:, None]*np.array([0, 1])).reshape(-1)
        GA = np.vdot(np.kron(psi, psi), PaA@PaL@np.kron(psi, psi)).real
        upd('P1 step0 G_A=(D^A)^2', abs(GA-DA2(u0, u1, dA, dB))/(1+GA))
        lhs = np.vdot(np.kron(psi, phi), (I-FA)@FL@np.kron(psi, phi))
        C = np.outer(u0, v0.conj())+np.outer(u1, v1.conj())
        upd('P1 step0 <L_A F_L> = ell_A(C)', abs(lhs-ell(C, dA, dB, 'A'))/(1+abs(lhs)))

# ---------- P1 steps 1-2: marginal formulas and plane splitting, dA=3 ----------
def a_form(Y, Z):
    return 0.5*(np.trace(Y)*np.trace(Z)-np.trace(Y@Z))
def Bform(rho, sig, dA):
    r = rho.reshape(dA, 2, dA, 2); s = sig.reshape(dA, 2, dA, 2)
    return 2*sum(a_form(r[:, k, :, l], s[:, l, :, k]) for k in range(2) for l in range(2))
def Qform(rho, dA):
    r = rho.reshape(dA, 2, dA, 2)
    return a_form(r[:, 0, :, 0], r[:, 1, :, 1])-a_form(r[:, 0, :, 1], r[:, 1, :, 0])
dA, dB = 3, 2
I, FA, FB, FL = swapL_ops(dA, dB)
for _ in range(20):
    psi, phi = rc(dA*dB*2, rng=rng), rc(dA*dB*2, rng=rng)
    Phi_direct = (np.vdot(np.kron(psi, phi), (I-FA)@FL@np.kron(psi, phi))
                  + np.vdot(np.kron(psi, psi), (I-FA)/2@(I-FL)/2@np.kron(psi, psi))
                  + np.vdot(np.kron(phi, phi), (I-FA)/2@(I-FL)/2@np.kron(phi, phi))).real
    T = psi.reshape(dA, dB, 2); rho = np.einsum('abk,cbl->akcl', T, T.conj()).reshape(2*dA, 2*dA)
    T = phi.reshape(dA, dB, 2); sig = np.einsum('abk,cbl->akcl', T, T.conj()).reshape(2*dA, 2*dA)
    Phi_marg = (Bform(rho, sig, dA)+Qform(rho, dA)+Qform(sig, dA)).real
    upd('P1 step1 marginal formula', abs(Phi_direct-Phi_marg)/(1+abs(Phi_direct)))
    tot = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        P = np.zeros((2, dA)); P[0, i] = 1; P[1, j] = 1
        K = np.kron(P, np.eye(2))
        r2, s2 = K@rho@K.T, K@sig@K.T
        tot += (Bform(r2, s2, 2)+Qform(r2, 2)+Qform(s2, 2)).real
    upd('P1 step2 pair splitting', abs(Phi_marg-tot)/(1+abs(tot)))

# ---------- P1 step 4: Takagi/Wootters decomposition ----------
eps = np.array([[0, 1], [-1, 0]])
theta = np.kron(eps, eps).reshape(-1)/2.0   # chi_A (x) chi_L with chi = eps/sqrt2, index (a,l)
# Pi = P^a_A (x) P^a_L on (A L)(A' L'); check rank one = |theta><theta| (with proper index order)
for _ in range(50):
    r = rng.integers(1, 5)
    Wv = rc(4, r, rng=rng)          # columns w_k in A(2) x L(2), index (a,l)
    rho = Wv@Wv.conj().T
    # M from theta: <theta|x (x) y> = x^T M y, x index (a,l), theta index (a1,a2,l1,l2) -> need (a1 l1)(a2 l2)
    Th = np.einsum('ac,kl->akcl', eps, eps).reshape(4, 4)/2.0
    tau = Wv.T@Th@Wv
    Qrho = Qform(rho, 2).real
    upd('P1 step4 Q(rho)=||tau||^2', abs(Qrho-np.sum(abs(tau)**2))/(1+Qrho))
    # Takagi: tau = V Lam V^T
    Uu, s, Vh = np.linalg.svd(tau)
    # Takagi via SVD of symmetric matrix: tau = U S U^T up to phases; use generic method
    Dm = Uu.conj().T@Vh.T
    ph = np.sqrt(np.diag(Dm)+0j)
    V = Uu@np.diag(ph)
    if np.abs(V@np.diag(s)@V.T-tau).max() > 1e-8*(1+s.max()):
        continue   # degenerate singular values: skip
    lam = s
    th = np.zeros(r); part = 0
    for k in np.argsort(-lam):
        sgn = -1 if part > 0 else 1
        th[k] = 0 if sgn > 0 else np.pi; part += sgn*lam[k]
    rows = []
    for bits in range(2**(r-1)):
        ep = [1]+[(-1)**((bits >> i) & 1) for i in range(r-1)]
        rows.append(np.array([ep[k]*np.exp(1j*th[k]/2) for k in range(r)])/2**((r-1)/2))
    H = np.array(rows)
    Umat = H@V.conj().T
    X = (Umat@Wv.T).T                 # columns x_s = sum_k U_sk w_k
    upd('P1 step4 decomposition reproduces rho', np.abs(X@X.conj().T-rho).max()/(1+np.abs(rho).max()))
    sq = sum(np.sqrt(max(Qform(np.outer(X[:, j], X[:, j].conj()), 2).real, 0)) for j in range(X.shape[1]))
    upd('P1 step4 sum sqrtQ <= max lam', sq-lam.max())
    upd('P1 step4 max lam <= sqrt Q(rho)', lam.max()-np.sqrt(Qrho))

# ---------- Lemma 2.1: ell_A((M(x)W) C (M(x)W')^+) = |det M|^2 ell_A(C), d=2 ----------
def haar(n):
    q, r = np.linalg.qr(rc(n, n, rng=rng)); return q
for _ in range(50):
    C = rc(4, 2, rng=rng)@rc(2, 4, rng=rng)
    M = rc(2, 2, rng=rng); W, W2 = haar(2), haar(2)
    Cn = np.kron(M, W)@C@np.kron(M, W2).conj().T
    upd('Lemma2.1 ell_A covariance', abs(ell(Cn, 2, 2, 'A')-abs(np.linalg.det(M))**2*ell(C, 2, 2, 'A'))/(1+abs(ell(Cn, 2, 2, 'A'))))

# ---------- L1 ingredients ----------
def Phi_ip(A, B, d1, d2):
    return sum(np.vdot(ptr(A, d1, d2, w), ptr(B, d1, d2, w)) for w in ('A', 'B'))
for _ in range(50):
    u, v, s, t = [rc(9, rng=rng) for _ in range(4)]
    lhs = Phi_ip(np.outer(u, v.conj()), np.outer(s, t.conj()), 3, 3)
    rhs = Phi_ip(np.outer(t, v.conj()), np.outer(s, u.conj()), 3, 3)
    upd('L1 crossed polarisation', abs(lhs-rhs)/(1+abs(lhs)))
    x, y = rc(9, rng=rng), rc(9, rng=rng)
    upd('L1 rank-one bound violation', Phi_ip(np.outer(x, y.conj()), np.outer(x, y.conj()), 3, 3).real
        - (nrm2(x)*nrm2(y)+abs(np.vdot(y, x))**2))
for k, v in worst.items():
    print(f'{k:42s} {v:+.2e}')

# ---------- adversarial L1 and SV2 on 3x3, rank 2 ----------
def L1_ratio(p):
    X = (p[:18]+1j*p[18:36]).reshape(9, 2); Y = (p[36:54]+1j*p[54:72]).reshape(9, 2)
    C = X@Y.conj().T
    sv = np.linalg.svd(C, compute_uv=False)
    lhs = nrm2(ptr(C, 3, 3, 'A'))+nrm2(ptr(C, 3, 3, 'B'))
    rhs = nrm2(C)+0.5*(sv.sum()**2+abs(np.trace(C))**2)
    return lhs/rhs
def SV2_gap(p, s):
    X = (p[:18]+1j*p[18:36]).reshape(9, 2); Y = (p[36:54]+1j*p[54:72]).reshape(9, 2)
    C = X@Y.conj().T
    sv = np.linalg.svd(C, compute_uv=False)
    q = nrm2(C)-s*(nrm2(ptr(C, 3, 3, 'A'))+nrm2(ptr(C, 3, 3, 'B')))+s*s*abs(np.trace(C))**2
    return (q-((1-s)**2*(sv[0]**2+sv[1]**2)-2*s*(1-s)*sv[0]*sv[1]))/nrm2(C)
best = max(-minimize(lambda p: -L1_ratio(p), rng.standard_normal(72), method='L-BFGS-B').fun for _ in range(15))
print(f'L1 adversarial: max lhs/rhs = {best:.10f} (violation iff > 1)')
for s in (0.2, 0.4, 0.5):
    m = min(minimize(lambda p: SV2_gap(p, s), rng.standard_normal(72), method='L-BFGS-B').fun for _ in range(8))
    print(f'SV2 adversarial s={s}: min normalised gap = {m:+.2e}')
