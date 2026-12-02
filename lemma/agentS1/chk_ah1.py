"""Checks for PROOF.md Theorem 3 (four-state, pairing-averaged) and Theorem 4 (AH_tw on one-site-core one-sided
product frames).  Run from lemma/agentS1/ as  python3 -I chk_ah1.py  (output chk_ah1.out).
Frame: n = 1 + m sites, core site c = tensor axis 0; U = (|0>_c phi, |1>_c phi); V = (v0, v1) arbitrary orthonormal,
v_l = sum_i |i>_c chi_{l,i}.  For a 2x2 matrix M:  eta_{k,i} = sum_l conj(M_kl) chi_{l,i},  zeta = eta_00 + eta_11,
E(x) = <phi x|G_R - 1|phi x>,  D = chi_00 (x) chi_11 - chi_01 (x) chi_10.
 [T4id] <vec M|A^Gamma|vec M> = t sum|eta|^2 - t|zeta|^2 + (1+t) sum E(eta) - t E(zeta)
 [T4a]  <vec M|A^Gamma|vec M> >= t( |eta01|^2 + |eta10|^2 - 2|<eta00|eta11>| + 2 kappa sqrt(E00 E11) )
 [T4b]  |<eta00|eta11>| <= sqrt(s0) |Pi0(eta00 eta11)| + kappa sqrt(E00 E11)        (Theorem 2, homogeneous form)
 [T4c]  Pi0(eta00 eta11 - eta01 eta10) = conj(det M) Pi0 D
 [T4d]  sigma^V_{c} = sum_{i<i'} |Pi0(chi_0i chi_1i' - chi_0i' chi_1i)|^2 (agentOVR law)  and  sigma^U_{c} = s0
 [T4]   g(A) >= -2t sqrt(s0) |Pi0 D| >= -2t sqrt(sigma^U_c sigma^V_c) >= -2t B_t     (AH_tw)
 [T3]   four-state:  Re<phi0|phi1> Re<chi0|chi1> <= sqrt(pi^U_0 pi^V_0) + (kappa/4)(sqrt(eA eB)+sqrt(ep eq)+Re<A|A|B>+Re<p|A|q>)
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'agentOVR'))
import numpy as np
import s1lib as L
import ovr

rng = np.random.default_rng(77)
W = dict(id=0., a=np.inf, b=np.inf, c=0., dV=0., dU=0., g1=np.inf, g2=np.inf, AH=np.inf, nfr=0, nM=0)

def frames(n, d):
    m = n - 1; e = np.eye(d); out = []
    for k in range(10):
        ph = [L.zeros(m, d), L.randprod(m, d, rng), L.randstate(m, d, rng)][k % 3]
        kind = k % 5
        if kind == 0:     # random V
            v0, v1 = L.randstate(n, d, rng), L.randstate(n, d, rng)
        elif kind == 1:   # exact half-spectator
            v0 = np.kron(e[0], ph + 0.7 * L.randstate(m, d, rng)); v1 = np.kron(e[1], ph + 0.7 * L.randstate(m, d, rng))
        elif kind == 2:   # near half-spectator
            v0 = np.kron(e[0], ph + 0.4 * L.randstate(m, d, rng)) + 0.2 * L.randstate(n, d, rng)
            v1 = np.kron(e[1], ph + 0.4 * L.randstate(m, d, rng)) + 0.2 * L.randstate(n, d, rng)
        elif kind == 3:   # V entangled across the c|R cut, with W / GHZ spectator parts
            v0 = np.kron(e[0], L.wst(m, d)) + 0.6 * np.kron(e[1], L.zeros(m, d)) + (0.5 * np.kron(e[d - 1], L.ghz(m, d)) if d > 2 else 0)
            v1 = np.kron(e[1], L.wst(m, d)) - 0.5 * np.kron(e[0], L.ghz(m, d)) + 0.1 * L.randstate(n, d, rng)
        else:             # product-cut F1-W type (U = core (x) 0, V = core (x) W): near tight at t = 1/sqrt2
            ph = L.zeros(m, d); v0 = np.kron(e[0], L.wst(m, d)); v1 = np.kron(e[1], L.wst(m, d))
        v0 = v0 / np.linalg.norm(v0); v1 = v1 - np.vdot(v0, v1) * v0; v1 = v1 / np.linalg.norm(v1)
        out.append((ph, v0, v1))
    return out

for n, d in [(2, 2), (3, 2), (4, 2), (5, 2), (2, 3), (3, 3)]:
    m = n - 1; e = np.eye(d)
    for ph, v0, v1 in frames(n, d):
        u0, u1 = np.kron(e[0], ph), np.kron(e[1], ph)
        Q, sU, sV = ovr.law_np(u0, u1, v0, v1, n, d)
        chi = [[(np.kron(e[i][None, :], np.eye(d ** m)) @ v).reshape(-1) for i in range(d)] for v in (v0, v1)]
        s0 = L.self_s0(ph, m, d)
        sigc = sum(np.linalg.norm(L.Pi_empty(L.doubled(chi[0][i], chi[1][j], m, d) - L.doubled(chi[0][j], chi[1][i], m, d), m)) ** 2
                   for i in range(d) for j in range(i + 1, d))
        W['dV'] = max(W['dV'], abs(sV[1] - sigc)); W['dU'] = max(W['dU'], abs(sU[1] - s0))
        D = L.doubled(chi[0][0], chi[1][1], m, d) - L.doubled(chi[0][1], chi[1][0], m, d); PD = np.linalg.norm(L.Pi_empty(D, m))
        W['nfr'] += 1
        for t in [0.5, 2 / 3, 1 / np.sqrt(2)]:
            kap = (1 - t) / t
            A = ovr.Aop(Q, n, t); AG = A.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
            Bt = ovr.Bt(sU, sV, n, t)
            g = ovr.gval(A)
            W['g1'] = min(W['g1'], g + 2 * t * np.sqrt(s0) * PD)
            W['g2'] = min(W['g2'], np.sqrt(sU[1] * sV[1]) - np.sqrt(s0) * PD)
            W['AH'] = min(W['AH'], g / (2 * t) + Bt)
            def E(x):
                X = L.doubled(ph, x, m, d); return np.vdot(X, L.G_op(X, m, t)).real - np.vdot(X, X).real
            for k in range(6):
                M = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)); M = M / np.sqrt(abs(np.linalg.det(M)))
                val = np.vdot(M.reshape(-1), AG @ M.reshape(-1)).real
                eta = [[sum(np.conj(M[kk, l]) * chi[l][i] for l in range(2)) for i in range(d)] for kk in range(2)]
                zeta = eta[0][0] + eta[1][1]
                rhs = t * sum(np.linalg.norm(eta[kk][i]) ** 2 for kk in range(2) for i in range(d)) - t * np.linalg.norm(zeta) ** 2 \
                    + (1 + t) * sum(E(eta[kk][i]) for kk in range(2) for i in range(d)) - t * E(zeta)
                W['id'] = max(W['id'], abs(val - rhs))
                E00, E11 = E(eta[0][0]), E(eta[1][1]); n01, n10 = np.linalg.norm(eta[0][1]), np.linalg.norm(eta[1][0])
                ov = abs(np.vdot(eta[0][0], eta[1][1]))
                W['a'] = min(W['a'], val - t * (n01 ** 2 + n10 ** 2 - 2 * ov + 2 * kap * np.sqrt(max(E00 * E11, 0))))
                P = np.linalg.norm(L.Pi_empty(L.doubled(eta[0][0], eta[1][1], m, d), m))
                W['b'] = min(W['b'], np.sqrt(s0) * P + kap * np.sqrt(max(E00 * E11, 0)) - ov)
                lhs = L.Pi_empty(L.doubled(eta[0][0], eta[1][1], m, d) - L.doubled(eta[0][1], eta[1][0], m, d), m)
                W['c'] = max(W['c'], np.abs(lhs - np.conj(np.linalg.det(M)) * L.Pi_empty(D, m)).max())
                W['nM'] += 1
print(f'{W["nfr"]} one-sided product frames (n = 2..5 at d = 2, n = 2,3 at d = 3; phi = |0>, random product, random;'
      f' V random / half-spectator / near / entangled across c|R / F1-W), t = 1/2, 2/3, 1/sqrt2; {W["nM"]} random M, |det M| = 1')
print(f'[T4id] max |<vec M|A^G|vec M> - (eta formula)|                              = {W["id"]:.1e}')
print(f'[T4a]  min slack of the AM-GM / C-S step                                   = {W["a"]:+.2e}  (>= 0)')
print(f'[T4b]  min slack of Theorem 2 (homogeneous) on (eta00, eta11)              = {W["b"]:+.2e}  (>= 0)')
print(f'[T4c]  max |Pi0(eta00 eta11 - eta01 eta10) - conj(det M) Pi0 D|           = {W["c"]:.1e}')
print(f'[T4d]  max |sigma^V_c(law) - sum_i<i\' |Pi0(..)|^2|, |sigma^U_c - s0|       = {W["dV"]:.1e}, {W["dU"]:.1e}')
print(f'[T4]   min (g(A) + 2t sqrt(s0)|Pi0 D|)                                     = {W["g1"]:+.2e}  (>= 0)')
print(f'[T4]   min (sqrt(sigma^U_c sigma^V_c) - sqrt(s0)|Pi0 D|)                   = {W["g2"]:+.2e}  (>= 0)')
print(f'[T4]   min (g(A)/(2t) + B_t)  = -(AH_tw excess)                            = {W["AH"]:+.2e}  (>= 0)')

# [T3] four-state pairing-averaged inequality
w3 = np.inf; cnt = 0
for m, d in [(2, 2), (3, 2), (4, 2), (2, 3)]:
    for k in range(30):
        t = [0.5, 2 / 3, 1 / np.sqrt(2)][k % 3]; kap = (1 - t) / t
        base = L.zeros(m, d) if k % 2 else L.randstate(m, d, rng)
        eps = [0.1, 0.5, 2.0][k % 3]
        v = [base + eps * L.randstate(m, d, rng) for _ in range(4)]; v = [x / np.linalg.norm(x) for x in v]
        f0, f1, c0, c1 = v
        f1 = f1 * np.exp(-1j * np.angle(np.vdot(f0, f1))); c1 = c1 * np.exp(-1j * np.angle(np.vdot(c0, c1)))
        oU, oV = np.vdot(f0, f1).real, np.vdot(c0, c1).real
        pU = np.linalg.norm(L.Pi_empty(L.doubled(f0, f1, m, d), m)) ** 2; pV = np.linalg.norm(L.Pi_empty(L.doubled(c0, c1, m, d), m)) ** 2
        Ab = lambda x, y: np.vdot(x, L.G_op(y, m, t)) - np.vdot(x, y)
        A_, B_, p, q = L.doubled(f0, c0, m, d), L.doubled(f1, c1, m, d), L.doubled(f0, c1, m, d), L.doubled(f1, c0, m, d)
        eA, eB, ep, eq = [Ab(x, x).real for x in (A_, B_, p, q)]
        rhs = np.sqrt(pU * pV) + kap / 4 * (np.sqrt(eA * eB) + np.sqrt(ep * eq) + Ab(A_, B_).real + Ab(p, q).real)
        w3 = min(w3, rhs - oU * oV); cnt += 1
print(f'[T3]   {cnt} quadruples (m = 2,3,4 at d = 2; m = 2 at d = 3): min slack of the four-state inequality = {w3:+.2e}  (>= 0)')
