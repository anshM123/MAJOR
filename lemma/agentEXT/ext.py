"""agentEXT library: frames, cross-purity tensors, the T1 functionals and the AH_tw functional.

Conventions (agentSHD / agentMON / agentOVR):
  sites 1..n, each C^d;  F_R swaps the two copies on R;  Pi_T = (x)_{j in T} P^a_j (x)_{j notin T} P^s_j.
  t = 2/3, lam = 1 + 2t.  c1(k) = (-1)^k (lam^k - 1) + 2t[k odd].
  Phi1(X, Y) = sum_T c1(|T|) Tr[Pi_T (X (x) Y)] = sum_R om1(|R|) Tr[F_R (X (x) Y)],
     with  sum_T c1 Pi_T = (x)_j(-t + (1+t)F_j) - (1+t)F_[n] + t.        (proved in chk_ext.py [W1])
  Ahat = sum_T (lam^{|T|} - 1) Pi_T = (x)_j((1+t) - t F_j) - 1.
  Tr[F_R(X (x) Y)] = Tr(X_R Y_R) (reduced operators on R).

Cross-purity tensor of a set of vectors u_0..u_{r-1}:
  K_R[a,b,c,e] = <u_a u_b|F_R|u_c u_e> = Tr(G^{ca}_R G^{eb}_R),  G^{ca}_R = Tr_{R^c}|u_c><u_a|.
"""
import itertools, math
import numpy as np, torch
torch.set_default_dtype(torch.float64)
CT = torch.complex128
T23 = 2.0 / 3.0


def popc(x):
    return bin(x).count('1')


def om_c1(n, t=T23):
    """weights om[R] (bitmask) with sum_T c1 Pi_T = sum_R om[R] F_R."""
    om = np.zeros(1 << n)
    for R in range(1 << n):
        r = popc(R)
        om[R] = (-t) ** (n - r) * (1 + t) ** r
    om[(1 << n) - 1] -= (1 + t)
    om[0] += t
    return om


def om_c(n, cfun):
    """general: om[R] = 2^-n sum_T c(|T|) (-1)^{|R & T|}."""
    om = np.zeros(1 << n)
    for R in range(1 << n):
        om[R] = sum(cfun(popc(T)) * (-1) ** popc(R & T) for T in range(1 << n)) / 2 ** n
    return om


def om_hat(n, t=T23):
    om = np.array([(1 + t) ** (n - popc(R)) * (-t) ** popc(R) for R in range(1 << n)])
    om[0] -= 1.0
    return om


def c1(k, t=T23):
    lam = 1 + 2 * t
    return (-1) ** k * (lam ** k - 1) + (2 * t if k % 2 else 0)


def cross_tensor(Us, n, d):
    """Us: torch (r, d**n) complex.  returns K (2^n, r, r, r, r) complex: K[R,a,b,c,e] = <u_a u_b|F_R|u_c u_e>."""
    r = Us.shape[0]
    X = Us.reshape((r,) + (d,) * n)
    out = []
    for R in range(1 << n):
        keep = [j for j in range(n) if R >> j & 1]
        rest = [j for j in range(n) if not R >> j & 1]
        A, B = d ** len(keep), d ** len(rest)
        M = X.permute([0] + [1 + j for j in keep] + [1 + j for j in rest]).reshape(r, A, B)
        if A <= B:
            G = torch.einsum('cxs,ays->caxy', M, M.conj())          # G[c,a] = M_c M_a^dag
            K = torch.einsum('caxy,ebyx->abce', G, G)
        else:
            H = torch.einsum('axs,axy->asy', M.conj(), M)            # placeholder (not used)
            H = torch.einsum('axs,dxy->adsy', M.conj(), M)          # H[a,d] = M_a^dag M_d  (B x B)
            K = torch.einsum('aesy,bcys->abce', H, H)               # Tr(H^{ae} H^{bc})
        out.append(K)
    return torch.stack(out)


def contract(K, om):
    """sum_R om[R] K[R] -> (r,r,r,r)."""
    return torch.einsum('R,Rabce->abce', torch.tensor(om, dtype=CT), K)


def frame_from(x, D, r=2):
    z = torch.complex(x[:r * D], x[r * D:]).reshape(D, r)
    Q, _ = torch.linalg.qr(z)
    return Q.T  # (r, D)


# ------------------------- T1 ratio functional -------------------------
def SSQ(U, n, d, om):
    """U (2, D) orthonormal; returns S, S', Q (real torch)."""
    K = cross_tensor(U, n, d)
    W = contract(K, om)
    # Phi(u_a u_a^dag, u_b u_b^dag) = sum_R om_R Tr(G^{aa} G^{bb}) = K[R][a,b,a,b]
    return W[0, 0, 0, 0].real, W[1, 1, 1, 1].real, W[0, 1, 0, 1].real


def plane_form(U, n, d, om):
    """W[a,b,c,e] with Phi(C) = sum M_ac M_be Tr(G^{ac}G^{be}) = sum M_ac M_be W[c,e,a,b] for C = sum M_ac u_a u_c^dag."""
    return contract(cross_tensor(U, n, d), om)


def phi_plane(W, M):
    return torch.einsum('ac,be,ceab->', M, M, W).real


def eps_plane(U, n, d, t=T23, ngrid=60):
    """min over unit u in span U of <uu|Ahat|uu>  (0 iff the span contains a product vector).
    exact: quadratic in the Bloch vector, minimised on the sphere by grid + Newton polish."""
    W = contract(cross_tensor(U, n, d), om_hat(n, t)).detach().numpy()
    # E(x) = sum xbar_a xbar_b x_c x_e W[a,b,c,e]
    best = (1e9, None)
    th = np.linspace(0, np.pi, ngrid); ph = np.linspace(0, 2 * np.pi, 2 * ngrid, endpoint=False)
    for a in th:
        for b in ph:
            x = np.array([np.cos(a / 2), np.exp(1j * b) * np.sin(a / 2)])
            v = np.einsum('a,b,c,e,abce->', x.conj(), x.conj(), x, x, W).real
            if v < best[0]: best = (v, (a, b))
    from scipy.optimize import minimize
    def f(p):
        x = np.array([np.cos(p[0] / 2), np.exp(1j * p[1]) * np.sin(p[0] / 2)])
        return np.einsum('a,b,c,e,abce->', x.conj(), x.conj(), x, x, W).real
    res = minimize(f, np.array(best[1]), method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-16, 'maxiter': 4000})
    p = res.x
    x = np.array([np.cos(p[0] / 2), np.exp(1j * p[1]) * np.sin(p[0] / 2)])
    return max(res.fun, 0.0), x


def spectator_profile(U, n, d):
    """for each nonempty proper subset B: impurity 1 - Tr(rho_B)^2 of rho_B = Tr_{B^c}(P/2), P = projector onto span U.
    zero  <=>  span U = (plane on B^c) (x) phi_B (common spectator on B)."""
    r = U.shape[0]
    X = U.reshape((r,) + (d,) * n)
    out = {}
    for B in range(1, (1 << n) - 1):
        keep = [j for j in range(n) if B >> j & 1]
        rest = [j for j in range(n) if not B >> j & 1]
        M = X.permute([0] + [1 + j for j in keep] + [1 + j for j in rest]).reshape(r, d ** len(keep), -1)
        rho = sum(M[a] @ M[a].conj().T for a in range(r)) / r
        out[B] = float(1 - (torch.trace(rho @ rho)).real)
    return out


def product_overlap(U, n, d, rng, starts=12, iters=200):
    """max over unit product pi of ||P_span pi||^2 (alternating maximisation). = 1 <=> product vector in span."""
    Ul = U.detach().numpy()
    best = 0.0
    for s in range(starts):
        pis = [rng.standard_normal(d) + 1j * rng.standard_normal(d) for _ in range(n)]
        pis = [p / np.linalg.norm(p) for p in pis]
        old = -1
        for it in range(iters):
            for j in range(n):
                A = []
                for a in range(Ul.shape[0]):
                    T = Ul[a].conj().reshape((d,) * n)
                    for k in reversed(range(n)):
                        if k != j: T = np.tensordot(T, pis[k], axes=([k], [0]))
                    A.append(T)
                A = np.array(A)
                w, v = np.linalg.eigh(A.conj().T @ A)
                pis[j] = v[:, -1]
            val = float(w[-1])
            if abs(val - old) < 1e-15: break
            old = val
        best = max(best, val)
    return best


def kronl(vs):
    out = vs[0]
    for v in vs[1:]: out = np.kron(out, v)
    return out


# ------------------------- families -------------------------
def ket(bits, d):
    v = np.zeros(d ** len(bits), dtype=complex); i = 0
    for b in bits: i = i * d + b
    v[i] = 1; return v


def ghz_frame(m, n, d=2):
    """GHZ+-_m (x) |0>^{n-m}."""
    a = ket([1] * m + [0] * (n - m), d); b = ket([0] * n, d)
    return np.stack([(a + b) / 2 ** .5, (b - a) / 2 ** .5])


def r_ghz(m, n, d=2):
    U = torch.tensor(ghz_frame(m, n, d))
    S, S2, Q = SSQ(U, n, d, om_c1(n))
    return float(-Q / torch.sqrt(S * S2))


# ------------------------- AH_tw functional (general frames U != V) -------------------------
_sy = np.array([[0, -1j], [1j, 0]])
JJ = torch.tensor(np.kron(_sy, _sy), dtype=CT)


def gtorch(P):
    """signed Wootters concurrence g(P) = r2 + r3 + r4 - r1 (agentCGSL / agentTWB)."""
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    R = sq @ JJ @ P.conj() @ JJ @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]


def walsh_vec(v, n):
    """out[T] = 2^-n sum_R (-1)^{|R&T|} v[R]  (torch, real or complex 1-d)."""
    h = v
    m = 1
    while m < (1 << n):
        h = h.reshape(-1, 2, m)
        h = torch.stack([h[:, 0] + h[:, 1], h[:, 0] - h[:, 1]], 1).reshape(-1)
        m *= 2
    return h / 2 ** n


def ah_parts(U, V, n, d, t=T23):
    """U, V (2, D) orthonormal frames.  returns A (4x4, basis u_k v_l), B_t, sigU (2^n), sigV (2^n)."""
    Ws = torch.cat([U, V], 0)
    K = cross_tensor(Ws, n, d)                       # (2^n,4,4,4,4)
    omh = torch.tensor(om_hat(n, t), dtype=CT)
    A = torch.einsum('R,Rkl->kl', omh, K[:, :2, 2:, :2, 2:].reshape(-1, 4, 4))
    pc = np.array([popc(T) for T in range(1 << n)])
    odd = torch.tensor((pc % 2 == 1).astype(float))
    sU = 2 * walsh_vec(K[:, 0, 1, 0, 1], n).real * odd
    sV = 2 * walsh_vec(K[:, 2, 3, 2, 3], n).real * odd
    w = torch.tensor(np.where(pc % 2 == 1, t ** (pc - 1.0), 0.0))
    Bt = (w * torch.sqrt(torch.clamp(sU, min=0) * torch.clamp(sV, min=0) + 1e-300)).sum()
    return A, Bt, sU, sV


def eps_pair(U, V, n, d, t=T23, ngrid=24):
    """eps(U,V) = min_{unit u in span U, v in span V} <uv|Ahat|uv>   (0 <=> spans share a product vector; OVR)."""
    Ws = torch.cat([U, V], 0)
    K = contract(cross_tensor(Ws, n, d), om_hat(n, t)).detach().numpy()
    W = K[:2, 2:, :2, 2:]       # W[k,l,k',l'] = <u_k v_l|Ahat|u_k' v_l'>
    from scipy.optimize import minimize
    def vec(p):
        return np.array([np.cos(p[0] / 2), np.exp(1j * p[1]) * np.sin(p[0] / 2)])
    def f(p):
        x, y = vec(p[:2]), vec(p[2:])
        return np.einsum('k,l,m,o,klmo->', x.conj(), y.conj(), x, y, W).real
    best = (1e9, None)
    g1 = np.linspace(0, np.pi, ngrid); g2 = np.linspace(0, 2 * np.pi, ngrid, endpoint=False)
    for a in g1:
        for b in g2:
            for c in g1[::2]:
                for e in g2[::2]:
                    v = f((a, b, c, e))
                    if v < best[0]: best = (v, np.array([a, b, c, e]))
    res = minimize(f, best[1], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-16, 'maxiter': 20000})
    return max(res.fun, 0.0)


def cut_profile(U, n, d):
    """impurity of rho_B (Tr_{B^c} of P_span/2) for every nonempty proper B  -> dict."""
    return spectator_profile(U, n, d)


def SSQ_fast(U, n, d, om):
    """same as SSQ but only the three cross purities Tr(rho^a_R rho^b_R), (a,b) = 00, 11, 01."""
    X = U.reshape((2,) + (d,) * n)
    S = S2 = Q = 0
    for R in range(1 << n):
        keep = [j for j in range(n) if R >> j & 1]
        rest = [j for j in range(n) if not R >> j & 1]
        A, B = d ** len(keep), d ** len(rest)
        M = X.permute([0] + [1 + j for j in keep] + [1 + j for j in rest]).reshape(2, A, B)
        w = om[R]
        if A <= B:
            r0 = M[0] @ M[0].conj().T; r1 = M[1] @ M[1].conj().T
            q = (r0 * r1.conj()).real.sum()
        else:
            r0 = M[0].conj().T @ M[0]; r1 = M[1].conj().T @ M[1]; x01 = M[0].conj().T @ M[1]
            q = (x01 * x01.conj()).real.sum()
        S = S + w * (r0 * r0.conj()).real.sum()
        S2 = S2 + w * (r1 * r1.conj()).real.sum()
        Q = Q + w * q
    return S, S2, Q
