import numpy as np, h4lib as h, sys
def supports(C, N, tol=1e-8):
    U, S, Vh = np.linalg.svd(C); k = (S > tol*S[0]).sum(); A = U[:, :k]; B = Vh[:k].conj().T
    out = []
    for i in range(N):
        def loc(X):
            T = X.reshape([3]*N + [k]); T = np.moveaxis(T, i, 0).reshape(3, -1)
            rho = T @ T.conj().T; w, v = np.linalg.eigh(rho); return v[:, w > tol*w.max()]
        P, Q = loc(A), loc(B); out.append(np.real(np.trace(P@P.conj().T@Q@Q.conj().T)))
    return out
for f in sys.argv[1:]:
    Cs = np.load(f); Cs = Cs if Cs.ndim == 3 else Cs[None]
    for C in Cs[:3]:
        N = int(round(np.log(C.shape[0])/np.log(3)))
        ps = [np.real(np.vdot(T, T))/3/np.real(np.vdot(C, C)) for T in [h.ptrace(C, [i], N) for i in range(N)]]
        print(f, "tau_i=", np.round(supports(C, N), 3), "p_i=", np.round(ps, 3))
