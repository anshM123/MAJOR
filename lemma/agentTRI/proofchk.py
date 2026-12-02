"""Numerical checks of every step in agentTRI/PROOF.md.  Run: python3 -I proofchk.py  (from lemma/agentTRI/)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(2026)
def perp(n):
    Q, _ = np.linalg.qr(np.column_stack([n, np.eye(3)])); return Q[:, 1:3]
def h_direct(P, n): return C4(compF(sigma(P), perp(n/np.linalg.norm(n))))**2
sy = np.array([[0, -1j], [1j, 0]])
# ---- Step T: tau(n) = n.M gives the Wootters lambdas of sigma_{n perp} ----
err = 0
for t in range(200):
    r = int(rng.integers(1, 7)); P = rand_psi(r, rng); Ms = Mmats(P); n = rng.standard_normal(3)+1j*rng.standard_normal(3); n /= np.linalg.norm(n)
    F = perp(n); W = np.einsum('ai,lac->lic', F.conj(), P).reshape(4, -1); tw = W.T @ np.kron(sy, sy) @ W
    s1 = np.sort(np.linalg.svd(tw, compute_uv=False))[::-1]; s2 = np.sort(np.linalg.svd(np.einsum('j,jkl->kl', n, Ms), compute_uv=False))[::-1]
    err = max(err, np.abs(s1 - s2).max(), abs(hn(Ms, n) - h_direct(P, n)))
print(f'Step T   (tau(n) = n.M is linear; Takagi values = Wootters lambdas of sigma_(n perp)): max err {err:.1e}')
# ---- Step B: pure y in C2xC3: |m(y)| = C(y) (Cauchy-Binet) and C(P_(n perp) y) = |n.m(y)| ----
e1 = e2 = 0
for t in range(500):
    y = rng.standard_normal((2, 3, 1)) + 1j*rng.standard_normal((2, 3, 1)); Ms = Mmats(y); m = Ms[:, 0, 0]
    Cy = 2*np.sqrt(max(0, np.real(np.linalg.det(rhoL(y)))))
    n = rng.standard_normal(3)+1j*rng.standard_normal(3); n /= np.linalg.norm(n)
    e1 = max(e1, abs(np.linalg.norm(m) - Cy)); e2 = max(e2, abs(abs(n @ m) - np.sqrt(h_direct(y, n))))
print(f'Step B   (|m(y)| = C(y) = 2 sqrt det rho_L(y): err {e1:.1e};  C(P_(n perp) y) = |n.m(y)|: err {e2:.1e})')
# ---- Step R: convex-roof step C(sigma_(n perp)) <= sum_k |n.m(y_k)| for random decompositions ----
worst = -9
for t in range(300):
    r = int(rng.integers(2, 6)); P = rand_psi(r, rng); K = r + int(rng.integers(0, 4))
    Q = np.linalg.qr(rng.standard_normal((K, r)) + 1j*rng.standard_normal((K, r)))[0]   # K x r isometry: y_k = sum_c Q[k,c] w_c
    Y = np.einsum('lac,kc->lak', P, Q); MY = Mmats(Y); ms = np.array([MY[:, k, k] for k in range(K)])
    n = rng.standard_normal(3)+1j*rng.standard_normal(3); n /= np.linalg.norm(n)
    worst = max(worst, Cn(Mmats(P), n) - np.sum(np.abs(ms @ n)))
    assert np.allclose(sigma(Y), sigma(P))
print(f'Step R   (C(sigma_(n perp)) - sum_k |n.m_k| <= 0 over 300 decompositions): max {worst:.1e}')
# ---- Step L2: frame CAF bound  sum_j w_j h(e_j) <= (sum_k C(y_k))^2  for random POVMs and decompositions ----
worst = -9; worstQ = -9
for t in range(300):
    r = int(rng.integers(2, 6)); P = rand_psi(r, rng); Ms = Mmats(P); K = r + int(rng.integers(0, 3))
    Q = np.linalg.qr(rng.standard_normal((K, r)) + 1j*rng.standard_normal((K, r)))[0]; Y = np.einsum('lac,kc->lak', P, Q)
    MY = Mmats(Y); ms = np.array([MY[:, k, k] for k in range(K)]); sC = np.sum(np.linalg.norm(ms, axis=1))
    J = int(rng.integers(3, 8)); E = np.linalg.qr(rng.standard_normal((J, 3)) + 1j*rng.standard_normal((J, 3)))[0]  # rows: sqrt(w_j) e_j^dag... 
    # POVM elements E_j = v_j v_j^dag with v_j = conj(E[j,:])  (sum_j v_j v_j^dag = (E^dag E)^T = I)
    lhsF = sum(np.linalg.norm(E[j])**2 * hn(Ms, E[j].conj()) for j in range(J))
    q = np.linalg.norm(ms, axis=1)/sC; quad = sum(np.linalg.norm(E[j])**2*np.sum(np.abs(ms @ (E[j].conj()/np.linalg.norm(E[j])))**2/q) for j in range(J))
    worst = max(worst, lhsF - sC**2); worstQ = max(worstQ, abs(quad - sC**2))
print(f'Step L2  (sum_j w_j h(e_j) - (sum_k C(y_k))^2 <= 0, random POVMs x decompositions): max {worst:.1e};  |frame trace of majorant - (sum C)^2| {worstQ:.1e}')
# ---- Step OV2: rank <= 2:  Croof^2 <= tau_roof(rho_LB) <= T - C(rho_LC)^2 = V ----
worst = -9; worstV = 0
for t in range(40):
    P = normP(rand_psi(2, rng)); rLC = np.einsum('lac,mad->lcmd', P, P.conj()).reshape(4, 4)
    Vex = Tval(P) - C4(rLC)**2; c, _ = Croof(P, rng, K=4, starts=3); v, _ = Vlow(P, rng, starts=2)
    worst = max(worst, c*c - Vex); worstV = max(worstV, abs(v - Vex))
print(f'Step OV2 (rank 2: Croof_found^2 - (T - C(rho_LC)^2) <= 0): max {worst:.1e};  |V_found - (T - C(rho_LC)^2)| max {worstV:.1e}')
# ---- Step P3: Prop-3 bound P3(n) <= V and P3 == T for pure sigma ----
e = 0
for t in range(100):
    P = normP(rand_psi(1, rng)); Pt = torch.tensor(P); Mt = MmatsT(Pt)
    n = torch.tensor(rng.standard_normal(3)+1j*rng.standard_normal(3)); e = max(e, abs(P3(Pt, Mt, n).item() - Tval(P)))
print(f'Step P3  (pure sigma: P3(n) = T for every n): max err {e:.1e}')
# ---- Step N3: rank-3 normal form psi = sum_i a_i x b_i x c_i ;  tau(n) = R^T D(x) R,  D_ij = det(a_i,a_j) det(n,b_i,b_j) ----
err = 0; err2 = 0
for t in range(100):
    a = rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)); b = rng.standard_normal((3, 3)) + 1j*rng.standard_normal((3, 3))
    c = rng.standard_normal((3, 3)) + 1j*rng.standard_normal((3, 3))     # rows a_i, b_i, c_i
    P = np.einsum('il,ia,ic->lac', a, b, c); n = rng.standard_normal(3)+1j*rng.standard_normal(3); n /= np.linalg.norm(n)
    D = np.zeros((3, 3), complex)
    for i in range(3):
        for j in range(3):
            if i != j: D[i, j] = (a[i, 0]*a[j, 1] - a[i, 1]*a[j, 0])*np.linalg.det(np.array([n, b[i], b[j]]))
    s1 = np.sort(np.linalg.svd(c.T @ D @ c, compute_uv=False)); s2 = np.sort(np.linalg.svd(np.einsum('j,jkl->kl', n, Mmats(P)), compute_uv=False))
    err = max(err, np.abs(s1 - s2).max()/max(1, s2.max()))
    # orthonormal b_i = coordinate basis: C_pi = 2 |det(a_i,a_j)| |<c_i,c_j>| and rho_LC separable (V = T)
    P2 = np.einsum('il,ia,ic->lac', a, np.eye(3), c)
    for (i, j) in PL:
        err2 = max(err2, abs(conc(P2, (i, j)) - 2*abs(a[i, 0]*a[j, 1]-a[i, 1]*a[j, 0])*abs(np.vdot(c[j], c[i]))))
print(f'Step N3  (rank-3 normal form: Takagi(c^T D c) = Takagi(tau(n)): rel err {err:.1e};  b orthonormal: C_pi = 2|det(a_i,a_j)||<c_i,c_j>|: err {err2:.1e})')
