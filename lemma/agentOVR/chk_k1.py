"""Checks for PROOF.md Corollary 2 (anchored core (x) spectator), Proposition 4 (K1 Y/Z split, anchored part) and
Proposition 5 (orthogonal-site class O1: AH_tw is exactly the four-state inequality).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
import ovr, twb
rng = np.random.default_rng(5)
t = 2 / 3; lam = 1 + 2 * t

def cvec(D):
    x = rng.standard_normal(D) + 1j * rng.standard_normal(D); return x / np.linalg.norm(x)

def rand_unitary(d):
    Z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)); Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / abs(np.diag(R)))

# ---------------- Corollary 2: anchored core (x) arbitrary spectator pair ----------------
worst = (1e9, 1e9)
for nc, m in [(2, 1), (2, 2), (3, 1), (3, 2), (2, 3), (4, 2)]:
    for trial in range(4):
        n = nc + m; Dc = 2 ** nc
        W = rand_unitary(2)
        for _ in range(nc - 1): W = np.kron(W, rand_unitary(2))
        e0 = np.zeros(Dc, complex); e0[0] = 1
        c1 = cvec(Dc); c1[0] = 0; c1 /= np.linalg.norm(c1)
        d1 = cvec(Dc); d1[0] = 0; d1 /= np.linalg.norm(d1)
        phi, chi = cvec(2 ** m), cvec(2 ** m)
        if trial == 3:   # W-core core (x) (W_m, 0^m): tight-type
            c1 = d1 = W @ np.array([1.0 if bin(i).count('1') == 1 else 0 for i in range(Dc)], complex) / np.sqrt(nc); W = np.eye(Dc)
            phi = ovr.wst(m) if m > 1 else ovr.ket('1'); chi = ovr.zeros(m)
        fr = (np.kron(W @ e0, phi), np.kron(W @ c1, phi), np.kron(W @ e0, chi), np.kron(W @ d1, chi))
        U, V = twb.frame_np(*fr, n, 2); P, DU, DV = twb.fast(U, V, n)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        B = ovr.Bt(sU, sV, n, t)
        F = sum(t ** (len(S) - 1) * ovr.gval(P[S].numpy()) for S in twb.nonempty(n))
        gA = ovr.gval(ovr.Aop(Q, n, t)) / t
        worst = (min(worst[0], F + 2 * B), min(worst[1], gA + 2 * B))
print(f'[C2] anchored core (2..4 sites) (x) random spectator (1..3 sites), t=2/3, 24 frames: '
      f'min CGSL_tw slack {worst[0]:+.2e}, min AH_tw slack {worst[1]:+.2e}  (>= 0)')

# ---------------- Proposition 4: K1 split  A = A_Y + A_Z, A_Z |00> = 0 ----------------
def K1_frame(n, d):
    Dr = d ** (n - 1); e0 = np.zeros(d, complex); e0[0] = 1
    phi, chi = cvec(Dr), cvec(Dr)
    u0 = np.kron(e0, phi); v0 = np.kron(e0, chi)
    u1 = cvec(d ** n); u1 -= np.vdot(u0, u1) * u0; v1 = cvec(d ** n); v1 -= np.vdot(v0, v1) * v0
    return u0, u1 / np.linalg.norm(u1), v0, v1 / np.linalg.norm(v1)

wz = 0; wzf = 0; chain = -1e9
for n, d in [(3, 2), (4, 2), (5, 2), (6, 2), (3, 3)]:
    for trial in range(5):
        fr = K1_frame(n, d)
        U, V = twb.frame_np(*fr, n, d)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        pc = ovr.popcount(n); pcR = pc - np.array([T & 1 for T in range(1 << n)])
        AY = ((lam ** pcR - 1)[:, None, None] * Q).sum(0); AZ = ovr.Aop(Q, n, t) - AY
        wz = max(wz, np.abs(AZ[0]).max(), np.abs(AZ[:, 0]).max())
        # (A_Z)_{01,10} = -t sum_{f != 0} <phi chi_f| G |phi_f chi>
        u0, u1, v0, v1 = [x.reshape(d, -1) for x in fr]
        phi, chi = u0[0], v0[0]
        Gm = None
        def Gapply(x, y):   # G = (x)_j (1 + 2t P^a_j) on two copies of n-1 sites, applied to x(x)y
            m = n - 1; T = np.einsum('a,b->ab', x, y).reshape((d,) * m + (d,) * m)
            for j in range(m):
                Ts = np.swapaxes(T, j, m + j)
                T = T + t * (T - Ts)
            return T.reshape(-1)
        pred = -t * sum(np.vdot(np.kron(phi, v1[f]), Gapply(u1[f], chi)) for f in range(1, d))
        wzf = max(wzf, abs(AZ[1, 2] - pred))
        B = ovr.Bt(sU, sV, n, t)
        chain = max(chain, -(ovr.gval(AY) - 2 * abs(AZ[1, 2])) / (2 * t) - B)
print(f'[P4a] max |row/col 00 of A_Z| on random K1 frames            = {wz:.2e}')
print(f'[P4b] max |(A_Z)_01,10 + t sum_f <phi chi_f|G|phi_f chi>|      = {wzf:.2e}')
print(f'[P4c] K1 chain excess  -(g(A_Y) - 2|(A_Z)_01,10|)/(2t) - B_t, max on 25 random K1 frames = {chain:+.3e}  (NUMERICAL, <= 0)')

# ---------------- Proposition 5: orthogonal-site class O1 ----------------
w5 = 0; nneg = 0; ntot = 0
for n, d in [(3, 2), (4, 2), (5, 2), (3, 3)]:
    for trial in range(30):
        Dr = d ** (n - 1); e = np.eye(d)
        base = np.zeros(Dr, complex); base[0] = 1
        eps = [0.0, 0.1, 0.3, 1.0, 3.0][trial % 5]
        ph = [base + eps * cvec(Dr) for _ in range(4)]; ph = [x / np.linalg.norm(x) for x in ph]
        fr = (np.kron(e[0], ph[0]), np.kron(e[1], ph[1]), np.kron(e[0], ph[2]), np.kron(e[1], ph[3]))
        U, V = twb.frame_np(*fr, n, d)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        A = ovr.Aop(Q, n, t)
        xform = 2 * np.sqrt(A[0, 0].real * A[3, 3].real) - 2 * abs(A[1, 2])
        w5 = max(w5, abs(min(xform, 0) - min(ovr.gval(A), 0)), np.abs(A[0, 1:3]).max(), abs(A[0, 3]), np.abs(A[3, 1:3]).max())
        ntot += 1; nneg += ovr.gval(A) < -1e-9
print(f'[P5] O1 frames ({ntot}, of which {nneg} with g(A) < 0): A is an X-state and min(g(A),0) = min(2 sqrt(a b) - 2|z|, 0): max error {w5:.2e}')
