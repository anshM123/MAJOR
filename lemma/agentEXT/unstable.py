"""Follow the unstable directions of the non-class saddles: perturb along each ascent eigenvector of the Hessian (both signs),
then ascend r with L-BFGS; report where the ascent ends (value, class).  d = 2."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
rng = np.random.default_rng(3)
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
def run(U, n, name, kmax=4):
    D = 2 ** n; om = om_c1(n)
    def rf(x):
        S, S2, Q = SSQ_fast(frame_from(x, D), n, 2, om); return -Q / torch.sqrt(S * S2 + 1e-300)
    def fg(x):
        xt = torch.tensor(x, requires_grad=True); v = -rf(xt); g, = torch.autograd.grad(v, xt); return v.item(), g.numpy().copy()
    x0 = np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)])
    H = torch.autograd.functional.hessian(rf, torch.tensor(x0)).numpy(); w, V = np.linalg.eigh((H + H.T) / 2)
    asc = [i for i in range(len(w)) if w[i] > 1e-7][::-1][:kmax]
    r0 = rf(torch.tensor(x0)).item()
    for i in asc:
        for sgn in (1, -1):
            x = x0 + sgn * 0.05 * V[:, i]
            res = minimize(fg, x, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-15, 'gtol': 1e-11})
            Uf = frame_from(torch.tensor(res.x), D).detach()
            eps, _ = eps_plane(Uf, n, 2); sp = spectator_profile(Uf, n, 2)
            big = max([popc(B) for B, val in sp.items() if val < 1e-6], default=0)
            print(f'{name}: r={r0:.6f}, ascent eig {w[i]:+.4f} sign {sgn:+d} -> r_end = {-res.fun:.8f}, eps_end = {eps:.1e}, spect = {big}, '
                  f'class {"P" if eps < 1e-7 else ("SPEC" if big else "OUT")}', flush=True)
run(np.stack([dicke(3, 1), dicke(3, 2)]), 3, 'n=3 (D1,D2)')
run(np.stack([dicke(4, 1), dicke(4, 2)]), 4, 'n=4 (D1,D2)')
x = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', 'nt_n4_d2_s1_0.npy'))
run(frame_from(torch.tensor(x), 16).detach().numpy(), 4, 'n=4 saddle 0.751010')
run(np.stack([dicke(5, 2), dicke(5, 3)]), 5, 'n=5 (D2,D3)')
