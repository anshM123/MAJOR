"""Statement A search: C : M_N(x)M_N -> M_2(x)M_2 with certificate Q ((2a)-(2d)),
C separable relaxed to PPT across (Ain Aout)|(Bin Bout).  Maximise Bell fidelity of
rho = C(uu^T)/Tr.  Lemma (general sums) true  =>  max <= 1/2."""
import numpy as np, cvxpy as cp, sys, itertools
def ptrans(X, dims, sys_):
    # partial transpose of cvxpy expr X over subsystems in sys_ (list of indices)
    for s in sys_:
        X = cp.partial_transpose(X, dims, s)
    return X
def run(N, sep='ppt', solver='CLARABEL'):
    dims = [N, N, 2, 2]  # Ain Bin Aout Bout
    D = N*N*4
    J = cp.Variable((D, D), symmetric=True)
    Q = cp.Variable((D, D), symmetric=True)
    u = np.zeros(N*N); 
    for i in range(N): u[i*N+i] = 1
    U = np.kron(u.reshape(-1, 1), np.eye(4))      # (u (x) I_out)
    cons = [J + Q >> 0, J - Q >> 0, ptrans(Q, dims, [0, 1]) >> 0,
            (J - Q) @ U == 0]
    if sep == 'ppt':
        cons.append(ptrans(J, dims, [1, 3]) >> 0)
    rho = U.T @ J @ U
    phi = np.zeros(4); phi[0] = phi[3] = 1/np.sqrt(2)
    cons.append(cp.trace(rho) == 1)
    pr = cp.Problem(cp.Maximize(phi @ rho @ phi), cons)
    pr.solve(solver=solver)
    return pr.value, J.value, Q.value, pr.status
if __name__ == '__main__':
    for N in [int(x) for x in sys.argv[1].split(',')]:
        for sep in ['none', 'ppt']:
            v, J, Q, st = run(N, sep)
            print(N, sep, v, st, flush=True)
