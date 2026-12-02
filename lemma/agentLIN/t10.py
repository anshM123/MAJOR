"""Diagonal tight points (CCP) at n, then local test in full V: min_delta [F(T0+s d)-F(T0)]/s."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, cvxpy as cp, torch
from tlin import Mag
from scipy.optimize import minimize
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); nstart = int(sys.argv[3])
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
pts = list(itertools.product(range(4), repeat=n)); N = len(pts)
w = np.array([3.0**sum(1 for a in p if a==0) for p in pts])
R1 = 0.5*np.ones((4,4)) - np.eye(4); Rn = np.array([[1.0]])
for _ in range(n): Rn = np.kron(Rn, R1)
eta = (-1)**(n-1); ev, evec = np.linalg.eigh((np.eye(N)+eta*Rn)/2); Bv = evec[:, ev > 0.5]
IS = {S: [k for k,p in enumerate(pts) if all(p[j]==0 for j in S)] for S in subs}
def Fd(t):
    a = np.abs(t); return sum(2**len(S)*(a[IS[S]].sum() - 2*a[IS[S]].max()) for S in subs)
def ccp(real):
    c = rng.standard_normal(Bv.shape[1]) + (0 if real else 1j*rng.standard_normal(Bv.shape[1])); t = Bv @ c
    for it in range(30):
        ell = np.zeros(N, complex)
        for S in subs:
            I = IS[S]; k = I[np.argmax(np.abs(t[I]))]; ell[k] += 2*2**len(S)*np.exp(-1j*np.angle(t[k]))
        x = cp.Variable(Bv.shape[1]); tt = Bv @ x
        cp.Problem(cp.Maximize(ell.real @ tt), [w @ cp.abs(tt) <= 1]).solve()
        tn = Bv @ x.value
        if np.linalg.norm(tn - t/np.sum(w*np.abs(t))) < 1e-10: break
        t = tn
    return t/np.abs(t).max()
M = Mag(n); D = 2**n; m = D**4
found = []
for st in range(nstart):
    t = ccp(True); f = Fd(t)
    print("ccp F", f, flush=True)
    if f > 1e-8: continue
    T0 = torch.tensor(np.diag(t).astype(complex)); F0 = M.F(T0).item()
    print(f'diag tight point: F0={F0:.2e} support={np.sum(np.abs(t)>1e-6)} values={np.round(np.unique(np.round(t[np.abs(t)>1e-6],4)),4)}', flush=True)
    found.append(t)
    for s in [1e-2, 1e-3]:
        def fg(x):
            p = torch.tensor(x, requires_grad=True); d = M.T_from_p(p); d = d/torch.linalg.norm(d)
            v = (M.F(T0 + s*d) - F0)/s; v.backward(); return v.item(), np.nan_to_num(p.grad.numpy())
        best = 9
        for k in range(int(os.environ.get("NLB","2"))):
            r = minimize(fg, rng.standard_normal(2*m), jac=True, method='L-BFGS-B', options={'maxiter':600}); best = min(best, r.fun)
        print(f'   s={s}: min directional quotient {best:.4e}', flush=True)
np.save(f'diag_tight_n{n}.npy', np.array(found))
