"""Diagonal sub-family, convex-concave procedure: maximize linear functional over {t in V_diag, sum_k 3^z(k)|t_k| <= 1}."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, cvxpy as cp
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); real = len(sys.argv)>4 and sys.argv[4]=='real'
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
pts = list(itertools.product(range(4), repeat=n)); N = len(pts)
w = np.array([3.0**sum(1 for a in p if a==0) for p in pts])
R1 = 0.5*np.ones((4,4)) - np.eye(4); Rn = np.array([[1.0]])
for _ in range(n): Rn = np.kron(Rn, R1)
eta = (-1)**(n-1); Pi = (np.eye(N) + eta*Rn)/2
# basis of V_diag
ev, evec = np.linalg.eigh(Pi); Bv = evec[:, ev > 0.5]
IS = {S: [k for k,p in enumerate(pts) if all(p[j]==0 for j in S)] for S in subs}
def Fd(t):
    a = np.abs(t); return sum(2**len(S)*(a[IS[S]].sum() - 2*a[IS[S]].max()) for S in subs)
best = 9
for st in range(int(sys.argv[3])):
    c = rng.standard_normal(Bv.shape[1]) + (0 if real else 1j*rng.standard_normal(Bv.shape[1]))
    t = Bv @ c
    for it in range(30):
        ell = np.zeros(N, complex)
        for S in subs:
            I = IS[S]; k = I[np.argmax(np.abs(t[I]))]; ell[k] += 2*2**len(S)*np.exp(-1j*np.angle(t[k]))
        if real:
            x = cp.Variable(Bv.shape[1]); tt = Bv @ x
            prob = cp.Problem(cp.Maximize(ell.real @ tt), [w @ cp.abs(tt) <= 1])
        else:
            x = cp.Variable(Bv.shape[1], complex=True); tt = Bv @ x
            prob = cp.Problem(cp.Maximize(cp.real(ell @ tt)), [w @ cp.abs(tt) <= 1])
        prob.solve()
        tn = Bv @ x.value
        if np.linalg.norm(tn - t/np.sum(w*np.abs(t))) < 1e-9: break
        t = tn
    f = Fd(t)/np.abs(t).max(); best = min(best, f)
print('n', n, 'min normalized diag F (CCP)', best, 'last LP value', prob.value)
