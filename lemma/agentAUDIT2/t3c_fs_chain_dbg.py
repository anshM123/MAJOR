# Step-by-step re-implementation of the FS proof (PROOF.md sec 1.2-1.4) in numpy, from general (2,dB) data.
# Own implementation: normal form via SVDs, receivers/items, Step 0-5. Checks each claimed (in)equality.
import numpy as np
rng = np.random.default_rng(3)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
def cr(*s): return rng.standard_normal(s) + 1j * rng.standard_normal(s)
def adj(M): return np.trace(M) * np.eye(2) - M
def tr0(M): return M - np.trace(M) / 2 * np.eye(2)
def sym(M): return (M + M.T) / 2
def Qop(T): return -T @ eps
def tn(M): return np.linalg.svd(M, compute_uv=False).sum()
def fro2(M): return np.sum(abs(M) ** 2)
# ---- definitions (independent of normal form) ----
def two(x, y): return np.einsum('ab,cd->abcd', x, y)
def FA(T): return T.transpose(2, 1, 0, 3)
def FB(T): return T.transpose(0, 3, 2, 1)
def zA(u0, u, v0, v): T = two(u, v0); return np.vdot(two(u0, v), T - FA(T))
def EA(x, y): T = two(x, y); return np.vdot(T, T - FA(T)).real
def DA2(x, y): T = two(x, y); W = T - FA(T); W = W + FB(W); return 0.5 * np.vdot(T, W).real
def Sb(X0, X, p): b, bp = p; return X0[:, [b, bp]] @ eps @ X[:, [b, bp]].T - X[:, [b, bp]] @ eps @ X0[:, [b, bp]].T
def dp(P, Q): return np.trace(P) * np.trace(Q) - np.trace(P @ Q)
def defs(u0, us, v0, vs):
    dB = u0.shape[1]; K = len(us)
    pl = [(b, c) for b in range(dB) for c in range(b + 1, dB)]
    Z = np.array([[zA(u0, us[k], v0, vs[l]) for l in range(K)] for k in range(K)])
    M = np.array([[dp(Sb(u0, us[k], p), Sb(v0, vs[l], q)) for l in range(K) for q in pl] for k in range(K) for p in pl])
    DU = np.sqrt(sum(DA2(u0, u) for u in us)); DV = np.sqrt(sum(DA2(v0, v) for v in vs))
    e0 = EA(u0, v0); e1 = sum(EA(a, b) for a in us for b in vs)
    return Z, M, DU, DV, e0, e1
worst = dict(nf=0, N4=0, N13=0, real=0, recv=0, Dcost=0, Dgap=np.inf, Egap=np.inf, total=0, zerorow=0)
for trial in range(400):
    dB = int(rng.integers(2, 6)); m = dB - 2; K = int(rng.integers(1, 5))
    sc = np.exp(rng.standard_normal())
    u0 = cr(2, dB); v0 = cr(2, dB) * sc
    us = [cr(2, dB) for _ in range(K)]; vs = [cr(2, dB) for _ in range(K)]
    if trial % 5 == 1:  # near-u0 / near-v0 families
        us = [u0 * cr(1)[0] + 1e-3 * cr(2, dB) for _ in range(K)]; vs = [v0 * cr(1)[0] + 1e-3 * cr(2, dB) for _ in range(K)]
    if trial % 5 == 2 and m > 0:  # rank-deficient members, y = 0 on v side
        vs = [np.hstack([cr(2, 2), np.zeros((2, m))]) for _ in range(K)]
    if trial % 5 == 3:  # rank-one family members
        us = [np.outer(cr(2), cr(dB)) for _ in range(K)]; vs = [np.outer(cr(2), cr(dB)) for _ in range(K)]
    Z0, M0, DU0, DV0, e00, e10 = defs(u0, us, v0, vs)
    lhs0 = tn(Z0) + tn(M0) / 4; rhs0 = DU0 * DV0 + np.sqrt(e00 * e10)
    # ---- normal form ----
    Wu = np.linalg.svd(u0)[2].conj().T  # dB x dB unitary, u0 Wu = [A 0]
    A = (u0 @ Wu)[:, :2]; M1 = np.linalg.inv(A)
    Uv, tv, Vh = np.linalg.svd(M1 @ v0); Wv = Vh.conj().T
    Mt = Uv.conj().T @ M1
    Ou = Wu @ np.block([[Uv, np.zeros((2, m))], [np.zeros((m, 2)), np.eye(m)]])
    c = 1 / np.sqrt(tv[0] * tv[1])
    nu0 = Mt @ u0 @ Ou; nv0 = c * Mt @ v0 @ Wv
    nus = [Mt @ u @ Ou for u in us]; nvs = [Mt @ v @ Wv for v in vs]
    lam = tv[0] * c; Lam = np.diag([lam, 1 / lam]).astype(complex)
    assert np.allclose(nu0, np.hstack([np.eye(2), np.zeros((2, m))])) and np.allclose(nv0, np.hstack([Lam, np.zeros((2, m))]))
    Z, M, DU, DV, e0, e1 = defs(nu0, nus, nv0, nvs)
    f = abs(np.linalg.det(Mt)) ** 2
    worst['nf'] = max(worst['nf'], abs((tn(Z) + tn(M) / 4) - f * c * lhs0) / (f * c * lhs0), abs(DU * DV + np.sqrt(e0 * e1) - f * c * rhs0) / (f * c * rhs0))
    # ---- normal-form data ----
    X = [adj(u[:, :2]) for u in nus]; x = [eps.T @ u[:, 2:] for u in nus]
    Y = [np.linalg.inv(Lam) @ v[:, :2] for v in nvs]; y = [np.linalg.inv(Lam) @ v[:, 2:] for v in nvs]
    Xh = [np.vstack([X[k], x[k].T]) for k in range(K)]; Yh = [np.hstack([Y[l], y[l]]) for l in range(K)]
    # N1-N3
    err = 0
    for k in range(K):
        err = max(err, abs(DA2(nu0, nus[k]) - fro2(tr0(X[k])) - 0.5 * fro2(x[k])), abs(DA2(nv0, nvs[k]) - fro2(tr0(Y[k])) - 0.5 * fro2(y[k])))
        for l in range(K):
            err = max(err, abs(Z[k, l] - np.trace(X[k] @ Lam @ Y[l].conj().T @ Lam)), abs(EA(nus[k], nvs[l]) - fro2(Xh[k] @ Lam @ Yh[l])))
    err = max(err, abs(e0 - np.trace(Lam @ Lam).real))
    worst['N13'] = max(worst['N13'], err / (1 + abs(Z).max()))
    # N4: items and receivers
    rlab = ['*'] + [(b, r) for b in range(2) for r in range(m)]
    def items(Yl, yl):
        out = [Lam @ tr0(Yl) @ eps @ Lam]
        for b in range(2):
            for r in range(m):
                out.append(Lam @ sym(eps @ np.eye(2)[:, [b]] @ yl[:, [r]].T) @ Lam)
        return out
    def recv_apply(Xk, xk, T):  # returns vector over rho
        out = [np.trace(Xk @ Qop(T))]
        for b in range(2):
            for r in range(m):
                out.append(xk[:, r] @ T @ np.eye(2)[:, b])
        return out
    IT = [items(Y[l], y[l]) for l in range(K)]
    N = np.array([[v for l in range(K) for T in IT[l] for v in [None]] for _ in range(0)])
    nr = len(rlab)
    N = np.zeros((K * nr, K * nr), dtype=complex)
    for k in range(K):
        for l in range(K):
            for j, T in enumerate(IT[l]):
                N[k * nr:(k + 1) * nr, l * nr + j] = recv_apply(X[k], x[k], T)
    worst['N4'] = max(worst['N4'], abs(tn(N) - tn(M) / 4) / (1 + tn(N)))
    # ---- Step 0: realisation ----
    W_, s_, Vh_ = np.linalg.svd(Z); G = Vh_.conj().T @ W_.conj().T  # Re Tr(G Z) = ||Z||_1
    Yr = [sum(np.conj(G[l, k]) * Y[l] for l in range(K)) for k in range(K)]
    yr = [sum(np.conj(G[l, k]) * y[l] for l in range(K)) for k in range(K)]
    Zr = [Lam @ Yr[k] @ Lam for k in range(K)]
    ITr = [items(Yr[l], yr[l]) for l in range(K)]
    Nr = np.zeros_like(N)
    for k in range(K):
        for l in range(K):
            for j, T in enumerate(ITr[l]):
                Nr[k * nr:(k + 1) * nr, l * nr + j] = recv_apply(X[k], x[k], T)
    W2, s2, Vh2 = np.linalg.svd(Nr); GG_opt = Vh2.conj().T @ W2.conj().T  # Re Tr(GG Nr) = ||Nr||_1
    Yhr = [np.hstack([Yr[l], yr[l]]) for l in range(K)]
    Chat = sum(Yh_ @ Yh_.conj().T for Yh_ in Yhr)
    Wm = Lam @ Chat @ Lam
    kap, fb = np.linalg.eigh(Wm); fs_ = [fb[:, 0], fb[:, 1]]
    Jm = np.outer(fs_[0], fs_[0].conj()) - np.outer(fs_[1], fs_[1].conj())
    Jc = np.linalg.inv(Lam) @ Jm @ Lam
    # D-cost identity (Lemma 1.3) with remixed family
    O = [Zr[k] - sum(np.vdot(fs_[i], Zr[k] @ fs_[i]) * np.outer(fs_[i], fs_[i].conj()) for i in range(2)) for k in range(K)]
    lhsD = sum(fro2(tr0(Yr[k])) + 0.5 * fro2(yr[k]) for k in range(K))
    rhsD = sum(fro2(O[k]) + 0.5 * abs(np.trace(Jc @ Yr[k])) ** 2 + 0.5 * fro2(Jc @ yr[k]) for k in range(K))
    worst['Dcost'] = max(worst['Dcost'], abs(lhsD - rhsD) / (1 + lhsD))
    g = [eps.T @ fs_[0], eps.T @ fs_[1]]
    Rm = np.array([[np.conj(g[cc][b]) for cc in range(2)] for b in range(2)])  # R_{bc}
    for which in ['opt', 'rand']:
        if which == 'opt':
            GG = GG_opt
        else:
            Rr = cr(K * nr, K * nr); GG = Rr / np.linalg.norm(Rr, 2) * rng.uniform(0.3, 1)
        realised = sum(np.trace(X[k] @ Zr[k].conj().T) for k in range(K)) + np.trace(GG @ Nr)
        if which == 'opt':
            worst['real'] = max(worst['real'], abs(realised.real - (tn(Z) + tn(N))) / (1 + tn(Z) + tn(N)))
        # Ttilde_{k,rho} = sum_{l,beta} GG[(l,beta),(k,rho)] T_{l,beta}
        Tflat = [T for l in range(K) for T in ITr[l]]
        Tt = [[sum(GG[q, k * nr + j] * Tflat[q] for q in range(K * nr)) for j in range(nr)] for k in range(K)]
        # receiver change: Ttilde'_{k,(c,r)} = sum_b R_{bc} Ttilde_{k,(b,r)}
        idx = {lab: j for j, lab in enumerate(rlab)}
        Ttp = [[None] * nr for _ in range(K)]
        for k in range(K):
            Ttp[k][0] = Tt[k][0]
            for cc in range(2):
                for r in range(m):
                    Ttp[k][idx[(cc, r)]] = sum(Rm[b, cc] * Tt[k][idx[(b, r)]] for b in range(2))
        Phi = [Zr[k].conj().T + Qop(Tt[k][0]) for k in range(K)]
        phi = [np.array([sum(Tt[k][idx[(b, r)]] @ np.eye(2)[:, b] for b in range(2)) for r in range(m)]).T.reshape(2, m) for k in range(K)]
        phi2 = [np.array([sum(Qop(Ttp[k][idx[(cc, r)]]) @ fs_[cc] for cc in range(2)) for r in range(m)]).T.reshape(2, m) for k in range(K)]
        worst['recv'] = max(worst['recv'], max((abs(phi[k] - phi2[k]).max() if m else 0) for k in range(K)))
        tot = sum(np.trace(Xh[k] @ np.hstack([Phi[k], phi[k]])) for k in range(K))
        worst['total'] = max(worst['total'], abs(tot - realised) / (1 + abs(realised)))
        diagf = lambda Mx: sum(np.vdot(fs_[i], Mx @ fs_[i]) * np.outer(fs_[i], fs_[i].conj()) for i in range(2))
        Ek = [O[k].conj().T + diagf(Qop(Tt[k][0])) for k in range(K)]
        eta = [np.array([sum(np.vdot(fs_[cc], Qop(Ttp[k][idx[(cc, r)]]) @ fs_[cc]) * fs_[cc] for cc in range(2)) for r in range(m)]).T.reshape(2, m) for k in range(K)]
        Dpart = sum(np.trace(X[k] @ Ek[k]) + sum(x[k][:, r] @ eta[k][:, r] for r in range(m)) for k in range(K)).real
        Nh = [np.hstack([Phi[k], phi[k]]) - np.hstack([Ek[k], eta[k]]) for k in range(K)]
        Epart = sum(np.trace(Xh[k] @ Nh[k]) for k in range(K)).real
        # claimed bounds
        bracket = sum(fro2(Ek[k]) + 2 * fro2(eta[k]) for k in range(K))
        g1=(DU * DV - Dpart) / (DU * DV); g2=(lhsD - bracket) / (lhsD)
        if min(g1,g2) < -1e-13: print('trial',trial,'type',trial%5,which,'g1',g1,'g2',g2,'DUDV',DU*DV,'lhsD',lhsD, 'cond', np.linalg.cond(Lam))
        worst['Dgap'] = min(worst['Dgap'], g1, g2)
        # energy: sum_k ||f_i^dag Nh_k||^2 <= kappa_i ||Lam f_i||^2
        for i in range(2):
            rowsum = sum(fro2(fs_[i].conj() @ Nh[k]) for k in range(K))
            if kap[i] > 1e-10*max(kap): worst['Egap'] = min(worst['Egap'], (kap[i] * fro2(Lam @ fs_[i]) - rowsum) / (1e-300 + kap[i] * fro2(Lam @ fs_[i])))
            if kap[i] < 1e-12 * max(kap): worst['zerorow'] = max(worst['zerorow'], rowsum)
        worst['Egap'] = min(worst['Egap'], (np.sqrt(e0 * e1) - Epart) / np.sqrt(e0 * e1))
for k_, v_ in worst.items(): print(f'{k_:8s} {v_: .3e}')
print('(nf,N13,N4,real,recv,Dcost,total = max relative errors; Dgap,Egap = min relative gaps, must be >= -1e-12)')
