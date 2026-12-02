"""Checks for PROOF.md (run: python3 -I checks.py)."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
rng = np.random.default_rng(2026)
def rnd(*s): return rng.standard_normal(s) + 1j*rng.standard_normal(s)
# [M1] magic basis: F computed from principal blocks equals F from W_S bases; E -> I_4; T symmetric
for n in (1, 2, 3):
    B = basis(n); P = rand_psi(n, rng); T = to_magic(P, n)
    Mg = magic(n); print(f'[M1] n={n}: unitary err {np.abs(Mg.conj().T@Mg-np.eye(4**n)).max():.1e}, |F_WS - F_magic| = {abs(F(P,B,n)-Fm(T,n)):.1e}, sym err {np.abs(T-T.T).max():.1e}')
eps = np.array([[0,1],[-1,0]]); E = np.einsum('ab,cd->acbd', eps, eps).reshape(4,4)
print('[M1] magic(E) - I_4 :', np.abs(to_magic(E,1)-np.eye(4)).max())
# [M2] u-swap tau in magic basis: tau(k) = sym(k) - Tr(k)/2 I + *alt(k)
Mg = magic(1)
def tau_true(K):
    Psi = Mg.conj() @ K @ Mg.conj().T; Y = toY(Psi).transpose(1,0,2,3); return Mg.T @ Y.transpose(0,2,1,3).reshape(4,4) @ Mg
def hodge(A):
    H = np.zeros((4,4), complex)
    for (a,b,c,d) in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[[a,b,c,d]])
        H[a,b] += 0.5*sgn*A[c,d]
    return H
err = 0
for _ in range(20):
    K = rnd(4,4); sym = (K+K.T)/2; alt = (K-K.T)/2
    err = max(err, np.abs(tau_true(K) - (sym - np.trace(K)/2*np.eye(4) + hodge(alt))).max())
print('[M2] tau formula error:', err)
# [M3] n=2 block form T = I(x)P + Q(x)I - cI + Omega, c = P00 = Q00 = (TrP+TrQ)/4, Omega antisym(x)antisym
e3 = 0
for _ in range(20):
    T = to_magic(rand_psi(2, rng), 2); T4 = T.reshape(4,4,4,4); P = T4[0,:,0,:]; Q = T4[:,0,:,0]; c = T[0,0]
    Om = T - np.kron(np.eye(4),P) - np.kron(Q,np.eye(4)) + c*np.eye(16); O4 = Om.reshape(4,4,4,4)
    e3 = max(e3, abs(c-(np.trace(P)+np.trace(Q))/4), np.abs(O4 + O4.transpose(2,1,0,3)).max(), np.abs(O4 + O4.transpose(0,3,2,1)).max())
print('[M3] n=2 block-form error:', e3)
# [L1] 4C2 lemma with the explicit certificate Z
def certZ(x, D):
    X = x.reshape(D, D); U, lam, Vh = np.linalg.svd(X)       # X = U diag(lam) Vh ; x = sum lam_i u_i (x) conj(v_i)
    a = U.T; b = Vh                                           # a_i = U[:,i], b_i = Vh[i,:]
    e = lambda i, j: np.kron(a[i], b[j])
    Z = np.zeros((D*D, D*D), complex)
    for i in range(D):
        for j in range(D):
            Z += (2*lam[i]*lam[j] - (i==j))*np.outer(e(i,i), e(j,j))
            if i != j: Z += -2*lam[i]*lam[j]*np.outer(e(i,j), e(j,i))
    return Z
for n in (2, 3):
    D = 2**n; worst = 0; nz = 0; ratio = 9
    for _ in range(10):
        x = rnd(D*D); x /= np.linalg.norm(x); Z = certZ(x, D); nz = max(nz, np.linalg.norm(Z, 2)); 
        P = rand_psi(n, rng); worst = max(worst, abs(np.trace(P@Z) - 4*x@P@x))
        sv = np.linalg.svd(P, compute_uv=False); ratio = min(ratio, sv.sum()/sv[0])
    print(f'[L1] n={n}: max||Z|| = {nz:.12f}, max|Tr(Psi Z) - 4x^T Psi x| = {worst:.1e}, min ||Psi||_1/||Psi|| (random) = {ratio:.3f}')
# [X1] G-Strong is false: T = I(x)vv^T, v isotropic
v = np.array([1, 1j, 0, 0])/np.sqrt(2); T = np.kron(np.eye(4), np.outer(v, v))
tot, det = Fm(T, 2, True)
lhs = np.linalg.svd(T, compute_uv=False).sum(); rhs = sum(2**len(S)*(2 if len(S)==0 else 1)*np.linalg.norm(T[np.ix_(sector_idx(S,2),sector_idx(S,2))],2) for S in subsets(2))
print(f'[X1] T in V: {np.abs(to_magic(from_magic(T,2),2)-T).max() < 1e-12 and np.abs(to_magic(projV(toY(from_magic(T,2))),2)-T).max()<1e-12}; F = {tot:.2e}; ||T||_1 = {lhs:.3f} < 2||T|| + sum_(S!=0) 2^|S| ||T_S|| = {rhs:.3f}')
# [X2] exact rational diagonal tight point at n=2
t = np.full((4,4), 1/3); t[0,:] = -1/3; t[:,0] = -1/3; t[0,0] = -1; T = np.diag(t.ravel()).astype(complex)
inV = np.abs(to_magic(projV(toY(from_magic(T,2))),2)-T).max()
Mm = toY(from_magic(T,2)).reshape(16,16); print(f'[X2] in V err {inV:.1e}; F = {Fm(T,2):.2e}; Pluecker rank (rank of Y as 16x16) = {np.linalg.matrix_rank(Mm, 1e-9)}')
# [X3] common-Z (Schur) relaxation fails at agentG3Q tight points
g = np.ones((4,4)); g[0,0] = 3; G = np.kron(g, g)
for Psi in np.load('../agentG3Q/n2_tight.npy')[:2]:
    T = to_magic(Psi, 2); rhs = sum(2**len(S)*2*np.linalg.norm(T[np.ix_(sector_idx(S,2),sector_idx(S,2))],2) for S in subsets(2))
    print(f'[X3] F = {Fm(T,2):.1e}, ||T o G||_1 - 2 sum 2^|S| ||T_S|| = {np.linalg.svd(T*G, compute_uv=False).sum()-rhs:.4f}')
# [L2] top-point inequality: H = diag(-1,1/3,1/3,1/3) per site; Tr(T H^{(x)n}) = 0 on V_n;
#      C = E00^{(x)n} + (eta/2) H^{(x)n} has |C_k| = 3^{z(k)-n}/2;  2*3^n |T_0| <= sum_k 3^{z(k)}|T_kk| <= N(T)
H = np.diag([-1, 1/3, 1/3, 1/3])
for n in (1, 2, 3):
    Hn = np.array([[1.0]]); E0 = np.array([[1.0]])
    for _ in range(n): Hn = np.kron(Hn, H); E0 = np.kron(E0, np.diag([1.,0,0,0]))
    eta = (-1)**(n-1); C = E0 + eta/2*Hn
    z = np.array([sum(1 for a in idx if a==0) for idx in itertools.product(range(4), repeat=n)])
    e1 = np.abs(np.abs(np.diag(C)) - 3.0**(z-n)/2).max(); e2 = 0; slack = 9
    for _ in range(20):
        T = to_magic(rand_psi(n, rng), n); e2 = max(e2, abs(np.trace(T@Hn)))
        N = sum(2**len(S)*np.linalg.svd(T[np.ix_(sector_idx(S,n),sector_idx(S,n))], compute_uv=False).sum() for S in subsets(n))
        D = np.sum(3.0**z*np.abs(np.diag(T)))
        slack = min(slack, N - D, D - 2*3**n*abs(T[0,0]))
    print(f'[L2] n={n}: ||C_k| - 3^(z-n)/2| = {e1:.1e}, max|Tr(T H^n)| = {e2:.1e}, min slack of the two inequalities (random) = {slack:.3f}')
# [L3] diagonal pinching stays in V (Klein group): diag(T) in V_diag
for n in (2, 3):
    T = to_magic(rand_psi(n, rng), n); Td = np.diag(np.diag(T))
    print(f'[L3] n={n}: diag(T) in V err = {np.abs(to_magic(projV(toY(from_magic(Td,n))),n) - Td).max():.1e}')
