"""Core evaluator for AMAH at n = 2 (agentAMAH2), torch, d = 3 (any d).
Vectors on A(x)B are d x d matrices M (row = A, col = B), u = vec(M).
f_K(a,b,c,e) = <a b|F_K|c e>.
z_S(u0,u,v0,v) = t^|S| <u0 v|L_S|u v0>,  L_S = prod_{j in S}(I - F_j).
Energies are bilinear in marginals: for R = sum u u^*, S = sum v v^*,
  E^A(R,S) = TrR TrS - Tr(R_A S_A), E^B = TrR TrS - Tr(R_B S_B),
  E^AB = TrR TrS - Tr(R_A S_A) - Tr(R_B S_B) + Tr(R S).
"""
import torch, numpy as np
torch.set_default_dtype(torch.float64)
CD = torch.complex128
torch.set_num_threads(1)

def vd(a, b):  # <a,b>, a,b: (d,d)
    return (a.conj()*b).sum()

def fA(a, b, c, e):
    X = c @ a.conj().T; Y = e @ b.conj().T
    return (X*Y.T).sum()

def fB(a, b, c, e):
    return fA(a.T, b.T, c.T, e.T)

def zeta(u0, u, v0, v):
    """(zeta_A, zeta_B, zeta_AB) for cross term <u0 v|L_S|u v0> (no t factors)"""
    f0 = vd(u0, u)*vd(v, v0)
    fa = fA(u0, v, u, v0); fb = fB(u0, v, u, v0)
    fab = vd(u0, v0)*vd(v, u)
    return torch.stack([f0 - fa, f0 - fb, f0 - fa - fb + fab])

def marg(Ms):
    """Ms: (K,d,d) -> R (D x D), R_A, R_B"""
    K, d, _ = Ms.shape
    vecs = Ms.reshape(K, d*d)
    R = vecs.T @ vecs.conj()          # sum_k u u^*
    RA = torch.einsum('kij,klj->il', Ms, Ms.conj())
    RB = torch.einsum('kji,kjl->il', Ms, Ms.conj())
    return R, RA, RB

def Evec(Us, Vs):
    """(E^A, E^B, E^AB) for R=sum U, S=sum V"""
    R, RA, RB = marg(Us); S, SA, SB = marg(Vs)
    tr = torch.trace(R).real*torch.trace(S).real
    a = torch.trace(RA @ SA).real; b = torch.trace(RB @ SB).real; c = torch.trace(R @ S).real
    return torch.stack([tr - a, tr - b, tr - a - b + c])

def wedge2sum(u0, Us):
    """sum_k ||u0 ^ u^k||^2"""
    n0 = vd(u0, u0).real
    return sum(n0*vd(u, u).real - vd(u0, u).abs()**2 for u in Us)

def sabs(z, eps=1e-30):
    return torch.sqrt(z.real**2 + z.imag**2 + eps)

def amah_parts(u0, v0, Us, Vs, t):
    """returns LHS, Dterm, e0, E1 (family) for AMAH_2 at parameter t"""
    w = torch.tensor([t, t, t*t])
    lhs = sum((w*sabs(zeta(u0, Us[k], v0, Vs[k]))).sum() for k in range(Us.shape[0]))
    e0 = (w*Evec(u0[None], v0[None])).sum()
    E1 = (w*Evec(Us, Vs)).sum()
    DU = wedge2sum(u0, Us); DV = wedge2sum(v0, Vs)
    return lhs, DU, DV, e0, E1

def amah_rhs(DU, DV, e0, E1, t):
    return t*torch.sqrt(torch.clamp(DU*DV, min=0) + 1e-30) + torch.sqrt(torch.clamp(e0*E1, min=0) + 1e-30)

def cm(x, d):
    D = d*d
    return torch.complex(x[:D], x[D:2*D]).reshape(d, d)

def minimize(fun, x0, iters=400):
    x = torch.tensor(x0, requires_grad=True)
    opt = torch.optim.LBFGS([x], lr=1, max_iter=iters, tolerance_grad=1e-13, tolerance_change=1e-16,
                            history_size=50, line_search_fn='strong_wolfe')
    def closure():
        opt.zero_grad()
        v = fun(x)
        v.backward()
        return v
    try:
        opt.step(closure)
    except Exception:
        pass
    with torch.no_grad():
        return fun(x).item(), x.detach().clone()

# ---------- independent numpy brute-force check (explicit swap operators) ----------
def np_swaps(d=3):
    D = d*d
    # two copies: ordering (A1 B1 A2 B2)
    I = np.eye(D*D)
    def perm_op(p):
        T = np.eye(D*D).reshape([d]*4 + [D*D])
        return T.transpose(list(p) + [4]).reshape(D*D, D*D)
    FA = perm_op((2, 1, 0, 3)); FB = perm_op((0, 3, 2, 1))
    return I, FA, FB

def np_amah(u0, v0, Us, Vs, t, d=3):
    """brute force from definitions; u0,v0 vectors len d^2; Us,Vs lists of vectors"""
    I, FA, FB = np_swaps(d)
    LS = {'A': I - FA, 'B': I - FB, 'AB': (I - FA) @ (I - FB)}
    wt = {'A': t, 'B': t, 'AB': t*t}
    Et = sum(wt[s]*LS[s] for s in LS)
    lhs = 0.0
    for u, v in zip(Us, Vs):
        for s in LS:
            lhs += abs(wt[s]*np.vdot(np.kron(u0, v), LS[s] @ np.kron(u, v0)))
    e0 = np.vdot(np.kron(u0, v0), Et @ np.kron(u0, v0)).real
    E1 = sum(np.vdot(np.kron(u, v), Et @ np.kron(u, v)).real for u in Us for v in Vs)
    w2 = lambda a, b: np.vdot(a, a).real*np.vdot(b, b).real - abs(np.vdot(a, b))**2
    DU = sum(w2(u0, u) for u in Us); DV = sum(w2(v0, v) for v in Vs)
    rhs = t*np.sqrt(DU*DV) + np.sqrt(max(e0, 0)*max(E1, 0))
    return lhs, rhs
