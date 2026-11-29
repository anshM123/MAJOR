"""Non-covariant search, d=3, middle dimension k: alternating SDP over (J_L, Q) and (J_M, Q).
L, M : M_k -> M_d CP, (L(x)M)(u_k u_k^T) = I + alpha F on C^d x C^d.
Systems of J,Q: (A_in, B_in, A_out, B_out) dims (k,k,d,d).  No symmetry assumed on Q.
Maximise t: J+Q >= tI, Q^{Gamma_in} >= tI, J-Q >= 0, (J-Q)(u_k x I)=0."""
import numpy as np, cvxpy as cp, sys, warnings
warnings.filterwarnings('ignore')
d = 3
k = int(sys.argv[1]); alpha = float(sys.argv[2]); iters = int(sys.argv[3]) if len(sys.argv) > 3 else 10
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
D = k*k*d*d
I_d = np.eye(d); F = np.eye(d*d).reshape(d, d, d, d).transpose(0, 1, 3, 2).reshape(d*d, d*d)
rho = np.eye(d*d) + alpha*F

def blk(Jx, i, j):  # Jx on (in k)(out d): block i,j = L(|i><j|)
    return Jx[i*d:(i+1)*d, j*d:(j+1)*d]

def full_J(JL, JM, mod):
    # J on (A_in,B_in,A_out,B_out) from JL (A_in,A_out) and JM (B_in,B_out)
    K = mod.kron(JL, JM)  # (A_in,A_out,B_in,B_out)
    return K

def perm_matrix():
    # P maps (A_in,A_out,B_in,B_out) -> (A_in,B_in,A_out,B_out)
    P = np.zeros((D, D))
    for ai in range(k):
        for ao in range(d):
            for bi in range(k):
                for bo in range(d):
                    src = ((ai*d+ao)*k+bi)*d+bo; dst = ((ai*k+bi)*d+ao)*d+bo
                    P[dst, src] = 1
    return P
P = perm_matrix()

def pt_in(X):
    # partial transpose on A_in,B_in: (k k)(d d) layout; cvxpy-friendly via index permutation matrices
    return cp.partial_transpose(X, dims=[k*k, d*d], axis=0) if isinstance(X, cp.Expression) else \
        X.reshape(k*k, d*d, k*k, d*d).transpose(2, 1, 0, 3).reshape(D, D)

u = np.eye(k).reshape(-1)
U_in = np.kron(u.reshape(-1, 1), np.eye(d*d))  # (k k d d) x (d d)

def rho_of(JL, JM):
    return sum(np.kron(blk(JL, i, j), blk(JM, i, j)) for i in range(k) for j in range(k))

def step(fixed, which):
    Jv = cp.Variable((k*d, k*d), symmetric=True)
    Q = cp.Variable((D, D), symmetric=True); t = cp.Variable()
    if which == 'L':
        JL, JM = Jv, fixed
        rho_e = sum(cp.kron(Jv[i*d:(i+1)*d, j*d:(j+1)*d], blk(JM, i, j)) for i in range(k) for j in range(k))
        Jfull = P @ cp.kron(Jv, JM) @ P.T
    else:
        JL, JM = fixed, Jv
        rho_e = sum(cp.kron(blk(JL, i, j), Jv[i*d:(i+1)*d, j*d:(j+1)*d]) for i in range(k) for j in range(k))
        Jfull = P @ cp.kron(JL, Jv) @ P.T
    Jfull = (Jfull + Jfull.T)/2
    cons = [Jv >> 0, rho_e == rho, (Jfull - Q) @ U_in == 0,
            Jfull + Q >> t*np.eye(D), Jfull - Q >> 0,
            pt_in(Q) >> t*np.eye(D), t <= 1]
    pr = cp.Problem(cp.Maximize(t), cons)
    pr.solve(solver='SCS', max_iters=20000, eps=1e-7)
    return t.value, Jv.value, Q.value, pr.status

def covariant_start(b):
    e = alpha*(d+b)/(b-alpha)
    JL = np.eye(d*d) + b*F; JM = np.eye(d*d) + e*np.outer(np.eye(d).reshape(-1), np.eye(d).reshape(-1))
    return JL, JM

if __name__ == '__main__':
    rng = np.random.default_rng(seed)
    if k == d and seed == 0:
        JL, JM = covariant_start(-0.545)
    else:
        b0 = rng.uniform(-0.9, max(-0.3, alpha-0.05)); JL0, JM0 = covariant_start(b0)
        if k > d:
            E = np.zeros((k*d, d*d)); E[:d*d, :] = np.eye(d*d)  # embed M_d -> M_k (first d basis states)
            JM0 = np.zeros((k*d, k*d)); JM0[:d*d, :d*d] = covariant_start(b0)[1]
        G = rng.normal(size=(k*d, k*d)); JM = JM0 + 0.3*G@G.T/(k*d)
        JL = None
    if JL is None:
        # first solve for L given random M
        t, JL, Q, st = step(JM, 'L'); print("init L-step", t, st, flush=True)
        if JL is None: print("init infeasible"); sys.exit()
    for it in range(iters):
        t, JM, Q, st = step(JL, 'M'); print(it, "M-step t=%s %s" % (t, st), flush=True)
        if JM is None: break
        t, JL, Q, st = step(JM, 'L'); print(it, "L-step t=%s %s" % (t, st), flush=True)
        if JL is None: break
        # renormalise the gauge: scale JL up, JM down so both have trace ~ same
        s = np.sqrt(np.trace(JM)/np.trace(JL)); JL, JM = JL*s, JM/s
    np.save('alt_k%d_a%.3f_s%d.npy' % (k, alpha, seed), np.array([JL, JM], dtype=object), allow_pickle=True)
