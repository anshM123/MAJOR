"""agentAH3 core: n-site (default n=3) two-copy quantities, built from the definitions.
Vectors: complex arrays of shape (d,)*n (numpy or torch).  Sites indexed 0..n-1 (A,B,C).
Conventions (as in agentAH2):
  f_K(a,b,c,e) = <a (x) b | F_K | c (x) e>,  F_K swaps the copies on sites in K.
  ell_S(C)     = sum_{K subset S} (-1)^{|K|} ||Tr_K C||^2,  C = sum_k x_k y_k^dag
               = sum_{k,l} sum_K (-1)^{|K|} f_K(x_k, y_l, x_l, y_k)
  zeta_S = <u0 v1|L_S|u1 v0>,  E^S_a = <u_a v_a|L_S|u_a v_a>,  L_S = prod_{j in S}(1-F_j)
  z_S = t^{|S|} zeta_S,  e_a = sum_S t^{|S|} E^S_a
  (D^K_X)^2 = 2 <x0 x1| prod_{j in K} P^a_j prod_{j notin K} P^s_j |x0 x1>,  K odd; sum_K (D^K)^2 = D^2.
"""
import itertools, string
import numpy as np
import torch
torch.set_default_dtype(torch.float64)
torch.set_num_threads(1)

def subsets(n):
    return [tuple(j for j in range(n) if (m >> j) & 1) for m in range(2**n)]

_es = {}
def _estr(n, K):
    key = (n, K)
    if key not in _es:
        L = string.ascii_letters
        i = L[:n]; j = L[n:2*n]
        m = ''.join(j[k] if k in K else i[k] for k in range(n))
        mp = ''.join(i[k] if k in K else j[k] for k in range(n))
        _es[key] = f'{i},{j},{m},{mp}->'
    return _es[key]

def fK(a, b, c, e, K):
    n = a.ndim
    if isinstance(a, torch.Tensor):
        return torch.einsum(_estr(n, K), a.conj(), b.conj(), c, e)
    return np.einsum(_estr(n, K), a.conj(), b.conj(), c, e, optimize=True)

def _sector(a, b, c, e, S):
    n = a.ndim
    tot = 0
    for K in subsets(n):
        if set(K) <= set(S):
            tot = tot + ((-1)**len(K)) * fK(a, b, c, e, K)
    return tot

def all_f(a, b, c, e):
    n = a.ndim
    return {K: fK(a, b, c, e, K) for K in subsets(n)}

def sectors_from_f(F, n):
    out = {}
    for S in subsets(n):
        if len(S) == 0: continue
        out[S] = sum(((-1)**len(K)) * F[K] for K in subsets(n) if set(K) <= set(S))
    return out

def ell_all(Xc, Yc):
    """Xc, Yc: lists [x0,x1], [y0,y1].  returns dict S -> ell_S(X Y^dag) (real)."""
    n = Xc[0].ndim
    out = {S: 0 for S in subsets(n) if S}
    for k in range(2):
        for l in range(2):
            F = all_f(Xc[k], Yc[l], Xc[l], Yc[k])
            sec = sectors_from_f(F, n)
            for S in out: out[S] = out[S] + sec[S]
    return {S: (v.real if hasattr(v, 'real') else v) for S, v in out.items()}

def Dcomp(x0, x1):
    """dict K(odd) -> (D^K)^2 ; plus total D^2"""
    n = x0.ndim
    F = all_f(x0, x1, x0, x1)
    out = {}
    for K in subsets(n):
        if len(K) % 2 == 1:
            s = 0
            for J in subsets(n):
                s = s + ((-1)**len(set(J) & set(K))) * F[J]
            out[K] = (2 * s / 2**n).real
    return out

def nrm2(x):
    if isinstance(x, torch.Tensor): return (x.conj()*x).real.sum()
    return float(np.vdot(x, x).real)

def wedge2(x0, x1):
    if isinstance(x0, torch.Tensor):
        return nrm2(x0)*nrm2(x1) - (torch.vdot(x0.reshape(-1), x1.reshape(-1)).abs())**2
    return nrm2(x0)*nrm2(x1) - abs(np.vdot(x0, x1))**2

def frame_quantities(u0, u1, v0, v1):
    n = u0.ndim
    zeta = sectors_from_f(all_f(u0, v1, u1, v0), n)
    E0 = sectors_from_f(all_f(u0, v0, u0, v0), n)
    E1 = sectors_from_f(all_f(u1, v1, u1, v1), n)
    E0 = {S: v.real for S, v in E0.items()}; E1 = {S: v.real for S, v in E1.items()}
    return zeta, E0, E1

def sqrtp(x):
    if isinstance(x, torch.Tensor): return torch.sqrt(torch.clamp(x, min=1e-300))
    return np.sqrt(max(x, 0.0))

def ah_terms(u0, u1, v0, v1, w):
    """w: dict S -> weight (AH with weights w_S; plain AH(t) has w_S = t^|S|).
    returns lhs = sum w|zeta|, rhs_energy = sqrt(sum w E0 * sum w E1), DD"""
    zeta, E0, E1 = frame_quantities(u0, u1, v0, v1)
    absf = (lambda z: z.abs()) if isinstance(u0, torch.Tensor) else abs
    lhs = sum(w[S] * absf(zeta[S]) for S in zeta)
    e0 = sum(w[S] * E0[S] for S in zeta); e1 = sum(w[S] * E1[S] for S in zeta)
    DD = sqrtp(wedge2(u0, u1)) * sqrtp(wedge2(v0, v1))
    return lhs, sqrtp(e0 * e1), DD, e0, e1

def wt(n, t):
    return {S: t**len(S) for S in subsets(n) if S}

def rc(rng, shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)

# ---------- operator-side independent check ----------
def ptrace_K(C, n, d, K):
    T = C.reshape((d,)*(2*n))
    L = string.ascii_letters
    i = list(L[:n]); j = list(L[n:2*n])
    for k in K: j[k] = i[k]
    out = ''.join(i[k] for k in range(n) if k not in K) + ''.join(j[k] for k in range(n) if k not in K)
    return np.einsum(''.join(i)+''.join(j)+'->'+out, T)

def ell_op(C, n, d, S):
    tot = 0.0
    for K in subsets(n):
        if set(K) <= set(S):
            P = ptrace_K(C, n, d, K)
            tot += (-1)**len(K) * float(np.sum(abs(P)**2))
    return tot

if __name__ == '__main__':
    rng = np.random.default_rng(1)
    n, d = 3, 2
    X = [rc(rng, (d,)*n) for _ in range(2)]; Y = [rc(rng, (d,)*n) for _ in range(2)]
    C = sum(np.outer(X[k].reshape(-1), Y[k].reshape(-1).conj()) for k in range(2))
    ea = ell_all(X, Y)
    err = max(abs(ea[S] - ell_op(C, n, d, S)) for S in ea)
    print('ell polarised vs operator:', err)
    Dc = Dcomp(*X); print('sum D^K^2 - D^2:', sum(Dc.values()) - wedge2(*X))
    # zeta / E vs ell(A+lam B)
    u0, u1, v0, v1 = X[0], X[1], Y[0], Y[1]
    zeta, E0, E1 = frame_quantities(u0, u1, v0, v1)
    lam = np.exp(0.7j); al, be = 0.3+0.2j, -1.1+0.4j
    ea = ell_all([al*u0, be*lam*u1], [v0, v1])
    err = max(abs(ea[S] - (abs(al)**2*E0[S] + abs(be)**2*E1[S] + 2*(np.conj(al)*be*lam*zeta[S]).real)) for S in ea)
    print('ell(A+lam B) formula:', err)
    # torch agreement
    Xt = [torch.tensor(x) for x in X]; Yt = [torch.tensor(y) for y in Y]
    et = ell_all(Xt, Yt); en = ell_all(X, Y)
    print('torch vs numpy:', max(abs(float(et[S]) - en[S]) for S in en))
