"""agentMON2 proof checks.  Run: python3 -I chk.py > chk.out   (tags [..] referenced in PROOF.md)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools, math
from fractions import Fraction as Fr
from olib import rdm_mixed, embed, eta, wMON, wT1, c1
rng = np.random.default_rng(20261202)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def rand_state(D, r):
    A = rng.standard_normal((D, r)) + 1j*rng.standard_normal((D, r)); rho = A @ A.conj().T; return rho/np.trace(rho).real
def M_star(phi, dims, sites):
    """sum_{k in sites} (2 phi_kL - phi_k - phi_L), L = last factor"""
    L = len(dims)-1; out = np.zeros((np.prod(dims),)*2, complex)
    for k in sites:
        out += 2*embed(rdm_mixed(phi, dims, [k, L]), [k, L], dims) - embed(rdm_mixed(phi, dims, [k]), [k], dims) - embed(rdm_mixed(phi, dims, [L]), [L], dims)
    return out
def steered(phi, dims, k, b):
    """X^b_k = Tr_{L, others}[phi sigma_b^L]  (operator on site k), r_b = Tr[phi sigma_b^L]"""
    L = len(dims)-1; rkL = rdm_mixed(phi, dims, [k, L]); dk = dims[k]
    X = np.einsum('iajb,ba->ij', rkL.reshape(dk, 2, dk, 2), sig[b]); r = np.trace(X)
    return X, r
print('=== Operator star (Conjecture M) for arbitrary site dimensions ===')
# [OS1] Bloch identity
err = 0
for dims in [[3, 3, 3, 2], [2, 4, 3, 2], [3, 2, 2, 2]]:
    for _ in range(3):
        phi = rand_state(int(np.prod(dims)), rng.integers(1, 5)); D = int(np.prod(dims)); L = 3
        lhs = M_star(phi, dims, [0, 1, 2])
        rhs = -1.5*np.eye(D).astype(complex)
        r = [steered(phi, dims, 0, b)[1] for b in range(3)]
        for b in range(3):
            Z = sum(embed(steered(phi, dims, k, b)[0], [k], dims) for k in range(3)) - 1.5*r[b]*np.eye(D)
            rhs += embed(sig[b], [L], dims) @ Z
        err = max(err, np.abs(lhs-rhs).max())
print(f'[OS1] M(phi) = sum_b sigma_b^L (x) (sum_k X^b_k - 3/2 r_b) - 3/2 : max err {err:.1e}')
# [OS2] Latin-square families and Clifford square identity
err2 = 0; err3 = 0; worst_fam = 0
for dims in [[3, 3, 3, 2], [2, 4, 3, 2]]:
    for _ in range(3):
        D = int(np.prod(dims)); phi = rand_state(D, rng.integers(1, 4)); L = 3
        r = [steered(phi, dims, 0, b)[1] for b in range(3)]
        tot = np.zeros((D, D), complex); fams = []
        for m in range(3):
            O = [embed(steered(phi, dims, (b+m) % 3, b)[0], [(b+m) % 3], dims) - 0.5*r[b]*np.eye(D) for b in range(3)]
            Om = sum(embed(sig[b], [L], dims) @ O[b] for b in range(3)); tot += Om
            err3 = max(err3, np.abs(Om @ Om - sum(o @ o for o in O)).max())
            # norm of family vs sum of op-norms^2
            nrm = np.linalg.norm(Om, 2); s2 = sum(np.linalg.norm(o, 2)**2 for o in O)
            err3 = max(err3, abs(nrm**2 - s2)); worst_fam = max(worst_fam, s2)
        target = sum(embed(sig[b], [L], dims) @ (sum(embed(steered(phi, dims, k, b)[0], [k], dims) for k in range(3)) - 1.5*r[b]*np.eye(D)) for b in range(3))
        err2 = max(err2, np.abs(tot-target).max())
print(f'[OS2] sum of the 3 Latin-square families = L-correlated part: err {err2:.1e};  Omega_m^2 = 1 (x) sum_b O_b^2 and ||Omega_m||^2 = sum_b ||O_b||^2: err {err3:.1e}')
print(f'      max over random states of sum_b ||O_b||^2 = {worst_fam:.4f}  (claim <= 1/4)')
# [OS3] reflection family: <x|O_b|x> = (1/2) Tr[phi sigma_b (x) R_x],  R_x = 2|x><x|-1 ; the three sigma_b (x) R_{x_b} anticommute
err4 = 0; err5 = 0
for _ in range(5):
    dims = [3, 4, 2, 2]; D = int(np.prod(dims)); phi = rand_state(D, 2); L = 3
    r = [steered(phi, dims, 0, b)[1] for b in range(3)]
    ops = []
    for b, k in enumerate([0, 1, 2]):
        Xb, _ = steered(phi, dims, k, b); Ob = Xb - 0.5*r[b]*np.eye(dims[k])
        x = rng.standard_normal(dims[k])+1j*rng.standard_normal(dims[k]); x /= np.linalg.norm(x)
        R = 2*np.outer(x, x.conj()) - np.eye(dims[k])
        full = embed(sig[b], [L], dims) @ embed(R, [k], dims); ops.append(full)
        err4 = max(err4, abs(np.vdot(x, Ob @ x) - 0.5*np.trace(phi @ full)))
    for a in range(3):
        for c in range(3):
            if a != c: err5 = max(err5, np.abs(ops[a] @ ops[c] + ops[c] @ ops[a]).max())
        err5 = max(err5, np.abs(ops[a] @ ops[a] - np.eye(D)).max())
print(f'[OS3] <x|O_b|x> = (1/2)Tr[phi sigma_b^L (x) R_x]: err {err4:.1e};  {{sigma_b(x)R_b}} anticommuting reflections: err {err5:.1e}')
# [OS4] conclusion: lambda_max(M) <= 0 on random states, several dims, and m-site version
mx = -9
for dims, sites in [([3, 3, 3, 2], [0, 1, 2]), ([4, 2, 3, 2], [0, 1, 2]), ([2, 3, 2, 3, 2], [0, 1, 2, 3])]:
    for _ in range(20):
        D = int(np.prod(dims)); phi = rand_state(D, rng.integers(1, 6))
        mx = max(mx, np.linalg.eigvalsh(M_star(phi, dims, sites))[-1])
print(f'[OS4] max eigenvalue of sum_k(2phi_kL - phi_k - phi_L) over random states (3 and 4 sites, mixed dims): {mx:.4f} (<= 0)')
# [OS5] tight cases: GHZ_3 qutrit-embedded and one-site (x) product give lambda_max = 0
def pure(v): return np.outer(v, v.conj())
dims = [3, 3, 3, 2]; D = 54
v = np.zeros(D, complex); idx = lambda a, b, c, l: ((a*3+b)*3+c)*2+l
v[idx(0, 0, 0, 0)] = 1/np.sqrt(2); v[idx(1, 1, 1, 1)] = 1/np.sqrt(2)
w = np.zeros(D, complex); w[idx(0, 0, 0, 0)] = 1/np.sqrt(2); w[idx(2, 0, 0, 1)] = 1/np.sqrt(2)
print(f'[OS5] lambda_max(M) at GHZ_3(x)L: {np.linalg.eigvalsh(M_star(pure(v), dims, [0,1,2]))[-1]:.2e}; at Bell(site1,L)(x)|00>: {np.linalg.eigvalsh(M_star(pure(w), dims, [0,1,2]))[-1]:.2e}')
# [OS6] STAR identity  P_2 - 3P_3 = 1/4 sum_k [Tr rho_k^2 + Tr rho_L^2 - 2 Tr rho_kL^2]  (pure purification, Tr C = 1), d = 3
def pats(V, n, d):
    X = V.reshape((d,)*n+(V.shape[1],)); f = []
    for R in range(2**n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M = np.transpose(X, keep+rest+[n]).reshape(d**len(keep), -1); G = M @ M.conj().T; f.append(np.sum(np.abs(G)**2))
    f = np.array(f); p = np.array([sum((-1)**bin(R & T).count('1')*f[R] for R in range(2**n)) for T in range(2**n)])/2**n
    return f, p, np.array([p[[T for T in range(2**n) if bin(T).count('1') == k]].sum() for k in range(n+1)])
err6 = 0
for _ in range(5):
    V = rng.standard_normal((27, 2))+1j*rng.standard_normal((27, 2)); V /= np.linalg.norm(V)
    f, p, P = pats(V, 3, 3)
    psi = V.reshape(27*2); dims = [3, 3, 3, 2]; phi = np.outer(psi, psi.conj())
    pr = lambda X: np.trace(np.linalg.matrix_power(rdm_mixed(phi, dims, X), 2)).real
    rhs = 0.25*sum(pr([k])+pr([3])-2*pr([k, 3]) for k in range(3))
    err6 = max(err6, abs(P[2]-3*P[3]-rhs))
print(f'[OS6] P2 - 3P3 = (1/4) sum_k [f_k + f_L - 2 f_kL] (purified, d=3): err {err6:.1e}  => STAR_d, T1_3, MON_3d for every d')
# [OS7] T1_3 and MON_3d from STAR (exact rationals)
for d in [2, 3, 4, 7]:
    a = [c1(k)*1 for k in range(4)]; m = [wMON(k, 3, d) for k in range(4)]
    # T1_3 = 40/9 (P2 - 7/3 P3) = 40/9 (P2-3P3) + 40/9*(2/3) P3 ;  MON_3d = 40/9[(3d+1)(P2-3P3) + (2d-4)P3]
    ok1 = (a[2] == Fr(40, 9) and a[3] == -Fr(40, 9)*Fr(7, 3))
    ok2 = (m[2] == Fr(40, 9)*(3*d+1) and m[3] == Fr(40, 9)*(-3*(3*d+1)+(2*d-4)))
    print(f'[OS7] d={d}: T1_3 = 40/9[(P2-3P3) + (2/3)P3]: {ok1};  MON_3d = 40/9[(3d+1)(P2-3P3) + (2d-4)P3]: {ok2}')
