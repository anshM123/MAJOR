"""agentTRI helpers. State Psi[l,a,c] (L=2,B=3,C=r); sigma = sum_c w_c w_c^dag (agentSTAR convention).
Croof(P): upper bound (optimisation) on the 2x3 convex-roof concurrence  min_decomp sum_k C(y_k).
Vlow(P):  lower bound (optimisation) on V = sup_POVM variance (Tr sigma = 1 normalisation inside)."""
import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentSTAR')))
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
from slib import sigma, psi_of_sigma, lhs, conc, PL, Tval, rand_psi, C4, compF, rhoL
from tl import orthT, VKT

def _croof_f(x, Pt, K, r):
    p = torch.tensor(x, requires_grad=True)
    Q = orthT(torch.complex(p[:K*r], p[K*r:]).reshape(K, r))       # K x r, Q^dag Q = I
    Y = torch.einsum('lac,kc->kla', Pt, Q)                          # y_k = sum_c Q[k,c] w_c
    G = Y @ Y.conj().transpose(1, 2)                                 # 2x2 rho_L of y_k
    det = torch.real(G[:, 0, 0]*G[:, 1, 1] - G[:, 0, 1]*G[:, 1, 0]).clamp(min=0)
    v = torch.sum(2*torch.sqrt(det + 1e-30)); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy().copy())
def Croof(P, rng, K=None, starts=4, x0=None):
    r = P.shape[2]; K = K or max(2*r, 6); Pt = torch.tensor(P); best = (np.inf, None)
    for s in range(starts):
        x = x0 if (s == 0 and x0 is not None) else rng.standard_normal(2*K*r)
        o = minimize(_croof_f, x, args=(Pt, K, r), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        if o.fun < best[0]: best = (o.fun, o.x)
    return best
def _v_f(x, Pt, K):
    p = torch.tensor(x, requires_grad=True)
    Q = orthT(torch.complex(p[:3*K], p[3*K:]).reshape(K, 3)); v = -VKT(Pt, Q); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy().copy())
def Vlow(P, rng, K=9, starts=4, x0=None):
    Pt = torch.tensor(P); best = (np.inf, None)
    for s in range(starts):
        x = x0 if (s == 0 and x0 is not None) else rng.standard_normal(6*K)
        o = minimize(_v_f, x, args=(Pt, K), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        if o.fun < best[0]: best = (o.fun, o.x)
    return -best[0], best[1]
def normP(P):
    return P/np.sqrt(np.real(np.trace(sigma(P))))

# ---- h(n) = C(sigma_{n perp})^2 via tau(n) = n.M (linear in n) ----
def Mmats(P):
    """M_j (r x r symmetric), tau(n) = sum_j n_j M_j satisfies |Takagi values| = Wootters lambdas of sigma_{n perp}.
    tau(n)_{kl} = n.(U_k x V_l + U_l x V_k) with U = P[0], V = P[1] (columns k)."""
    U, V = P[0], P[1]; r = U.shape[1]
    X = np.cross(U.T[:, None, :], V.T[None, :, :])   # [k,l,:] = U_k x V_l
    S = X + X.transpose(1, 0, 2); return np.moveaxis(S, 2, 0)   # (3,r,r)
def Cn(Ms, n):
    n = n/np.linalg.norm(n); t = np.einsum('j,jkl->kl', n, Ms); s = np.linalg.svd(t, compute_uv=False)
    l = np.zeros(4); l[:min(4, len(s))] = s[:4]; return max(0.0, l[0]-l[1]-l[2]-l[3])
def hn(Ms, n): return Cn(Ms, n)**2
def MmatsT(Pt):
    U, V = Pt[0], Pt[1]
    X = torch.linalg.cross(U.T[:, None, :].expand(-1, U.shape[1], -1), V.T[None, :, :].expand(U.shape[1], -1, -1))
    S = X + X.transpose(0, 1); return S.permute(2, 0, 1)
def CnT(Mt, n):
    n = n/torch.sqrt(torch.sum(torch.abs(n)**2)); t = torch.einsum('j,jkl->kl', n, Mt); s = torch.linalg.svdvals(t)
    if s.shape[0] < 4: s = torch.cat([s, torch.zeros(4 - s.shape[0])])
    return torch.clamp(s[0]-s[1]-s[2]-s[3], min=0)

def V2eT(Pt, e):
    e = e/torch.sqrt(torch.sum(torch.abs(e)**2))
    X = torch.einsum('a,lac->lc', e.conj(), Pt); M1 = X @ X.conj().T
    M = torch.einsum('lac,mac->lm', Pt, Pt.conj()); M2 = M - M1
    def bl(M): return torch.real(M[0, 0]+M[1, 1]), torch.stack([2*torch.real(M[0, 1]), -2*torch.imag(M[0, 1]), torch.real(M[0, 0]-M[1, 1])])
    (p1, s1), (p2, s2) = bl(M1), bl(M2)
    return torch.sum((p2*s1 - p1*s2)**2)/(p1*p2*(p1+p2)), p1
def P3(Pt, Mt, n):
    """Prop-3 bound h(n)/(1-p(n)) + V2(n)  (Tr sigma = 1)."""
    v2, p = V2eT(Pt, n); return CnT(Mt, n)**2/(1-p) + v2
def supP3(P, rng, starts=16):
    Pt = torch.tensor(P); Mt = MmatsT(Pt); best = (-1, None)
    def f(x):
        p = torch.tensor(x, requires_grad=True); v = -P3(Pt, Mt, torch.complex(p[:3], p[3:])); v.backward()
        return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        o = minimize(f, rng.standard_normal(6), jac=True, method='L-BFGS-B')
        if -o.fun > best[0]: best = (-o.fun, o.x)
    return best
