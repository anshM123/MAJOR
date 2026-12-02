import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
from scipy.optimize import minimize
n = 2; B = basis(n); D = 4
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F(psi_from(p, n), B, n); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(13); pts = []
for st in range(4):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B', options={'maxiter':8000, 'ftol':1e-15, 'gtol':1e-12})
    if r.fun > 1e-10: continue
    Psi = psi_from(torch.tensor(r.x), n).numpy(); pts.append(Psi)
    top = {}; sig = {}
    for S in subsets(n):
        Bs = B[S].numpy(); M = Bs.T @ Psi @ Bs; Uu, sv, Vh = np.linalg.svd(M)
        top[S] = Bs @ Vh[0].conj(); sig[S] = sv
    x0 = top[()]
    out = []
    for S in subsets(n)[1:]:
        Bs = B[S].numpy(); p = Bs @ (Bs.T.conj() @ x0); out.append(round(abs(np.vdot(top[S], p))/np.linalg.norm(p),4))
    # check: sigma1(S) vs |Psi(P_S x0, P_S x0)|/|P_S x0|^2
    print(f'F={r.fun:.1e} |<x_S, P_S x_0>|/|P_S x0| =', out, ' sig1', [round(sig[S][0],4) for S in subsets(n)])
np.save('n2_tight.npy', np.array(pts))
