# Dual of the trace-norm slice inequality at n=3: min_{W in V>=2} ||Z + W||_op vs ||Y||_2, Z = sum_i I_i (x) Y_i.
import numpy as np, cvxpy as cp, sys
d = int(sys.argv[1]); trials = int(sys.argv[2]); herm = len(sys.argv) > 3
I = np.eye(d)
def ft(Y):  # project a d^2 x d^2 operator (2 sites) to fully traceless
    T = Y.reshape(d,d,d,d)
    for ax in range(2):
        tr = np.trace(T, axis1=ax, axis2=ax+2)/d
        T = T - np.expand_dims(np.expand_dims(tr, ax), ax+2)*np.eye(d).reshape([d if a in (ax,ax+2) else 1 for a in range(4)])
    return T.reshape(d*d, d*d)
def place(i, Y):  # I on site i, Y on the other two sites (in order)
    if i == 0: return np.kron(I, Y)
    if i == 2: return np.kron(Y, I)
    # i=1: Y acts on sites 0,2
    T = np.einsum('ac,bd->abcd', np.eye(1), np.eye(1))
    Y4 = Y.reshape(d,d,d,d)  # (s0,s2,s0',s2')
    M = np.einsum('ikjl,mn->imkjnl', Y4, I)  # s0 s1 s2 , s0' s1' s2'
    return M.reshape(d**3, d**3)
rng = np.random.default_rng(0)
for t in range(trials):
    Ys = []
    for i in range(3):
        Y = rng.standard_normal((d*d,d*d)) + (0 if herm else 1j*rng.standard_normal((d*d,d*d)))
        if herm: Y = Y + Y.T
        Ys.append(ft(Y))
    nrm = np.sqrt(sum(np.linalg.norm(Y)**2 for Y in Ys))
    Z = sum(place(i, Ys[i]) for i in range(3)) / nrm
    ws = [cp.Variable((d,d), complex=True) for _ in range(3)]
    W = cp.kron(np.eye(d*d), ws[2]) + cp.kron(cp.kron(I, ws[1]), I) + cp.kron(ws[0], np.eye(d*d))
    prob = cp.Problem(cp.Minimize(cp.sigma_max(Z + W)))
    prob.solve(solver='SCS', eps=1e-7, max_iters=20000)
    print(f"trial {t}: ||Z||_op={np.linalg.norm(Z,2):.4f}  min_W ||Z+W||_op = {prob.value:.4f}   (need <= 1)", flush=True)
