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

print('\n=== Generalised star GS_n = sum_k (-1)^k C(k,2) P_k ===')
def purity(phi, dims, X): r = rdm_mixed(phi, dims, list(X)); return np.trace(r @ r).real
def GSP(P): return sum((-1)**k*math.comb(k, 2)*P[k] for k in range(len(P)))
# [GS1] identities
err = 0
for (n, d) in [(4, 2), (3, 3), (5, 2)]:
    V = rng.standard_normal((d**n, 2))+1j*rng.standard_normal((d**n, 2)); V /= np.linalg.norm(V)
    f, p, P = pats(V, n, d)
    psi = V.reshape(-1); dims = [d]*n+[2]; phi = np.outer(psi, psi.conj()); L = n
    lf = 0.25*sum(purity(phi, dims, [i, j, L])-purity(phi, dims, [i, L])-purity(phi, dims, [j, L])+purity(phi, dims, [L]) for i, j in itertools.combinations(range(n), 2))
    b = [np.mean([purity(phi, dims, list(Q)+[L]) for Q in itertools.combinations(range(n), k)]) for k in range(3)]
    conv = math.comb(n, 2)/4*(b[2]-2*b[1]+b[0])
    # h_S form: sum_{|S|=2} sum_{T>=S} (-1)^{|T\S|} p_T
    hs = sum(sum((-1)**(bin(T).count('1')-2)*p[T] for T in range(2**n) if (T & S) == S) for S in [(1 << i) | (1 << j) for i, j in itertools.combinations(range(n), 2)])
    err = max(err, abs(GSP(P)-lf), abs(GSP(P)-conv), abs(GSP(P)-hs))
print(f'[GS1] GS = sum_(i<j) h_ij = (1/4) sum_(i<j)[f(ijL)-f(iL)-f(jL)+f(L)] = C(n,2)/4 (b2-2b1+b0): err {err:.1e}')
# [GS2] Phi1 = sum_{m>=2} 2^m (t + (-t)^m) H_m  (exact)
t = Fr(2, 3); ok = True
for n in range(2, 11):
    for k in range(n+1):
        rhs = sum(2**m*(t+(-t)**m)*(-1)**(k-m)*math.comb(k, m) for m in range(2, k+1))
        ok &= (rhs == c1(k))
print(f'[GS2] c1(k) = sum_(m>=2) 2^m (t+(-t)^m) (-1)^(k-m) C(k,m)  (n<=10, exact): {ok}')
# [GS3] GS_4 => T1_4 and MON_{4,d}
ok1 = all(c1(k) == Fr(40, 9)*(-1)**k*math.comb(k, 2) + [0, 0, 0, Fr(80, 27), Fr(160, 81)][k] for k in range(5))
ok2 = True
for d in range(2, 12):
    x = 4*(d-1)
    for k in range(5):
        rest = [0, 0, 0, Fr(80*(x-3), 27), Fr(160*x+9920, 81)][k]
        ok2 &= (wMON(k, 4, d) == Fr(40, 9)*(x+4)*(-1)**k*math.comb(k, 2) + rest)
print(f'[GS3] T1_4 = 40/9 GS_4 + 80/27 P3 + 160/81 P4: {ok1};  MON_4d = 40/9(x+4) GS_4 + 80(x-3)/27 P3 + (160x+9920)/81 P4, x=4(d-1), d=2..11: {ok2}')
# [GS4] thinning weights and class P
gw = [Fr(sum(math.comb(m, k)*(-1)**k*math.comb(k, 2) for k in range(m+1)), 2**m) for m in range(9)]
print(f'[GS4] g_GS(m) = 2^-m sum_k C(m,k)(-1)^k C(k,2) = {[str(x) for x in gw]}  (= 1/4 [m=2])')
err = 0
for (n, d) in [(4, 2), (3, 3)]:
    pi = np.zeros(d**n, complex); pi[0] = 1; w = rng.standard_normal(d**n)+1j*rng.standard_normal(d**n); gam = 0.7
    V = np.stack([np.sqrt(gam)*pi, w], 1); _, _, P = pats(V, n, d); _, _, Pw = pats(w[:, None], n, d)
    exc = [sum(1 for c in np.base_repr(x, d).zfill(n) if c != '0') for x in range(d**n)]
    pred = 2*gam*0.25*sum(abs(w[x])**2 for x in range(d**n) if exc[x] == 2) + GSP(Pw)
    err = max(err, abs(GSP(P)-pred))
print(f'[GS4] GS(gamma pi pi^+ + w w^+) = (gamma/2) sum_(|E(x)|=2)|w_x|^2 + GS(ww^+), GS(ww^+)>=0: err {err:.1e}  => GS on class P')
# [GS5] GHZ_m tightness
print('[GS5] sum_k (-1)^k C(k,2) C(m,k) for m=1..8:', [sum((-1)**k*math.comb(k, 2)*math.comb(m, k) for k in range(m+1)) for m in range(1, 9)], '(GS = 0 on GHZ_m(x)product diag planes, m != 2)')
# [GS6] qubit spin-flip form GS = 1/4 sum_(i<j) [tau_ij - tau_ijL],  tau_S = Tr(rho_S rho~_S)
def tau(rho, k):
    Y = sig[1]; U = Y
    for _ in range(k-1): U = np.kron(U, Y)
    return np.trace(rho @ U @ rho.conj() @ U).real
err = 0
for n in [3, 4, 5]:
    V = rng.standard_normal((2**n, 2))+1j*rng.standard_normal((2**n, 2)); V /= np.linalg.norm(V); _, _, P = pats(V, n, 2)
    psi = V.reshape(-1); dims = [2]*n+[2]; phi = np.outer(psi, psi.conj())
    val = 0.25*sum(tau(rdm_mixed(phi, dims, [i, j]), 2)-tau(rdm_mixed(phi, dims, [i, j, n]), 3) for i, j in itertools.combinations(range(n), 2))
    err = max(err, abs(val-GSP(P)))
print(f'[GS6] qubits: GS = (1/4) sum_(i<j) [Tr(rho_ij rho~_ij) - Tr(rho_ijL rho~_ijL)]: err {err:.1e}')
# [GS7] rank 3 fails (exact): C = 1_3/3 (x) Phi_3, n=3, d=3
V = np.zeros((27, 3), complex)
for a in range(3):
    for b in range(3): V[a*9+b*3+b, a] = 1/3
_, _, P = pats(V, 3, 3); print(f'[GS7] rank 3: C = 1/3 (x) Phi_3: GS_3 = P2 - 3P3 = {Fr(GSP(P)).limit_denominator(1000)}  (< 0; rank 2 essential)')
# [GS8] mixed-state L-form fails (purity essential): phi = Phi+_{1L} (x) 1/2_2
B = np.zeros(4); B[0] = B[3] = 1/np.sqrt(2); phiB = np.outer(B, B)  # order (1,L)
phi = np.kron(phiB, np.eye(2)/2).reshape(2, 2, 2, 2, 2, 2).transpose(0, 2, 1, 3, 5, 4).reshape(8, 8)  # order (1,2,L)
dims = [2, 2, 2]
val = purity(phi, dims, [0, 1, 2])-purity(phi, dims, [0, 2])-purity(phi, dims, [1, 2])+purity(phi, dims, [2])
print(f'[GS8] mixed phi = Phi+_(1L) (x) 1/2: f(12L)-f(1L)-f(2L)+f(L) = {val:.4f} (= -1/4; GS needs purity of sites+L)')
# [GS9] [[5,1,3]]: H_4 = P4 - 5P5 = -5/64 ; T1_5 - 40/9 GS_5 = -85/243
P513 = [Fr(9, 32), Fr(15, 64), Fr(15, 32), 0, 0, Fr(1, 64)]
H4 = P513[4]-5*P513[5]; rest5 = sum((c1(k)-Fr(40, 9)*(-1)**k*math.comb(k, 2))*P513[k] for k in range(6))
print(f'[GS9] [[5,1,3]] (P_k from gsnum.py/gs_fam.out): H_4 = {H4};  T1_5 - (40/9)GS_5 = {rest5}  (so GS_5 alone does not give T1_5)')
# [GS10] natural operator gauge sum_(i<j) P^a_i P^a_j F_L is not block positive
def ket2(*bits):
    v = np.zeros(2**len(bits)); v[int(''.join(map(str, bits)), 2)] = 1; return v
for n in [2, 3, 4]:
    # factor order: sites 0..n-1, L last
    ph = (np.kron(np.kron(ket2(0), ket2(*([0]*(n-1)))), ket2(0))+np.kron(np.kron(ket2(1), ket2(*([0]*(n-1)))), ket2(1)))/np.sqrt(2)
    ch = (np.kron(np.kron(ket2(0), ket2(*([1]+[0]*(n-2)))), ket2(0))+np.kron(np.kron(ket2(1), ket2(*([1]+[0]*(n-2)))), ket2(1)))/np.sqrt(2)
    dims = [2]*(n+1); P1 = np.outer(ph, ph); P2 = np.outer(ch, ch)
    T = lambda X: np.trace(rdm_mixed(P1, dims, X) @ rdm_mixed(P2, dims, X)).real
    Bv = 0.25*sum(T([n])-T([i, n])-T([j, n])+T([i, j, n]) for i, j in itertools.combinations(range(n), 2))
    print(f'[GS10] n={n}: B(phi,chi) for G = sum P^a_iP^a_j F_L at phi=Phi+_(1L)|0..>, chi=Phi+_(1L)|1 0..>: {Bv:.4f} (= -1/8)')
# [GS11] full convexity of the averaged purity sequence is FALSE for qutrits: C = Phi_3 (x) Phi_3 (rank 1), n=4, d=3
phi3 = np.zeros(9); phi3[[0, 4, 8]] = 1/np.sqrt(3)
v = np.kron(phi3, phi3)[:, None].astype(complex)
f, p, P = pats(v, 4, 3)
a = [Fr(np.mean([f[R] for R in range(16) if bin(R).count('1') == m])).limit_denominator(1000) for m in range(5)]
print(f'[GS11] Phi_3(x)Phi_3: a_m = {[str(x) for x in a]};  a_3-2a_2+a_1 = {a[3]-2*a[2]+a[1]} (<0: middle convexity fails at d=3);  top GS_4 = a_4-2a_3+a_2 = {a[4]-2*a[3]+a[2]}')
