"""Agent X core: single-product Faisal certificate search, output 3x3, middle dims DA, DB (u = sum_{i<D}|ii>, D=min).
Index ordering for J, Q: (A_in, A_out, B_in, B_out), dims (DA, 3, DB, 3).  J = kron(J_L, J_M).
Conditions: J+Q >= 0, J-Q >= 0, Q^{Gamma_in} >= 0 (transpose on A_in and B_in), (J-Q)(u (x) I_out) = 0.
(Verifier ordering (A_in, B_in, A_out, B_out) is obtained by perm_to_verifier.)"""
import numpy as np, cvxpy as cp

d = 3

def umat(DA, DB):
    """U[(a,al,b,be),(al,be)] = u_{ab};  u = sum_{i<min} |ii>."""
    N = DA * d * DB * d
    U = np.zeros((N, d * d))
    for i in range(min(DA, DB)):
        for al in range(d):
            for be in range(d):
                U[((i * d + al) * DB + i) * d + be, al * d + be] = 1
    return U

def ptB(R):
    return R.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)

def gamma_in(Q, DA, DB):
    T = Q.reshape(DA, d, DB, d, DA, d, DB, d)
    return T.transpose(4, 1, 6, 3, 0, 5, 2, 7).reshape(Q.shape)

def sigma_of(JL, JM, DA, DB):
    U = umat(DA, DB)
    return U.T @ np.kron(JL, JM) @ U

def F3():
    return np.eye(9).reshape(3, 3, 3, 3).transpose(0, 1, 3, 2).reshape(9, 9)

def pt_lin(N, DA, DB):
    """permutation P (as index array) with vec(Gamma_in(Q)) = vec(Q)[P] (row-major flatten)."""
    idx = np.arange(N * N).reshape(N, N)
    return gamma_in(idx, DA, DB).reshape(-1)

def step(Jfix, which, W, DA, DB, cplx=False, margin=0.0, trbound=1e3, extra=None, solver='CLARABEL', verbose=False):
    """Fix one factor's Choi; optimise the other (X) and Q.  minimise Tr(W sigma), Tr sigma = 1.
    which='L': X = J_L (DA*3), Jfix = J_M.  which='M': X = J_M, Jfix = J_L.
    margin: require J+Q >= margin*I, Q^Gin >= margin*I (scaled by trace of sigma normalisation)."""
    mL, mM = DA * d, DB * d
    N = mL * mM
    m = mL if which == 'L' else mM
    if cplx:
        X = cp.Variable((m, m), hermitian=True)
        Q = cp.Variable((N, N), hermitian=True)
    else:
        X = cp.Variable((m, m), symmetric=True)
        Q = cp.Variable((N, N), symmetric=True)
    J = cp.kron(X, Jfix) if which == 'L' else cp.kron(Jfix, X)
    U = umat(DA, DB)
    sig = U.T @ J @ U
    P = pt_lin(N, DA, DB)
    QG = cp.reshape(cp.reshape(Q, (N * N,), order='C')[P], (N, N), order='C')
    I = np.eye(N)
    cons = [X >> 0, J + Q >> margin * I, J - Q >> 0, QG >> margin * I, (J - Q) @ U == 0,
            cp.real(cp.trace(sig)) == 1, cp.real(cp.trace(X)) <= trbound]
    if extra is not None:
        cons += extra(X)
    obj = cp.Minimize(cp.real(cp.trace(W @ sig)))
    pr = cp.Problem(obj, cons)
    try:
        pr.solve(solver=solver, verbose=verbose)
    except Exception as ex:
        return None, None, 'err ' + str(ex)[:100]
    if pr.status not in ('optimal', 'optimal_inaccurate'):
        return None, None, pr.status
    Xv = X.value
    Xv = (Xv + Xv.conj().T) / 2
    return Xv, Q.value, pr.status

def lmin_pt(sig):
    w, V = np.linalg.eigh(ptB(sig))
    return w[0], V[:, 0]

def feas_margin(JL, JM, DA, DB, cplx=True, solver='CLARABEL'):
    """for fixed (JL, JM): max t s.t. J+Q >= t I, Q^Gin >= t I, J-Q >= 0, (2d).  normalised Tr sigma = 1."""
    sig = sigma_of(JL, JM, DA, DB)
    s = np.trace(sig).real
    J = np.kron(JL, JM) / s
    N = J.shape[0]
    Q = cp.Variable((N, N), hermitian=True) if cplx else cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    U = umat(DA, DB)
    P = pt_lin(N, DA, DB)
    QG = cp.reshape(cp.reshape(Q, (N * N,), order='C')[P], (N, N), order='C')
    I = np.eye(N)
    cons = [J + Q >> t * I, J - Q >> 0, QG >> t * I, (J - Q) @ U == 0, t <= 1]
    pr = cp.Problem(cp.Maximize(t), cons)
    pr.solve(solver=solver)
    return t.value, Q.value, pr.status

def covariant(b, e, DA=3, DB=3):
    """J_L = I + b F (L = Tr I + b T), J_M = I + e uu^T on the first 3 middle levels, identity padding."""
    JL = np.eye(9) + b * F3()
    u3 = np.eye(3).reshape(-1)
    JM = np.eye(9) + e * np.outer(u3, u3)
    def pad(J0, D):
        J = np.eye(D * d); J[:9, :9] = J0; return J
    return pad(JL, DA), pad(JM, DB)
