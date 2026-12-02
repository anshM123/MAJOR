"""Scale-free adversarial test of a pattern functional F = sum_T w(|T|) p_T on 2-planes (rank-2 PSD C).
For an orthonormal frame (u0,u1): F(a u0u0^+ + b u1u1^+) = a^2 S + b^2 S' + 2ab Q with S, S' >= 0 (w >= 0 on even k);
F >= 0 on the plane  <=>  r := -Q/sqrt(S S') <= 1.  We MAXIMISE r (does not flow to trivial product states).
usage: advratio.py n d which nst seed    which in {T1, MON, STAR}"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
from scipy.optimize import minimize
n, d, which, nst, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
D = d**n; rng = np.random.default_rng(seed); sz = torch.tensor(sizes(n))
if which == 'T1': wk = [c1(k) for k in range(n+1)]
elif which == 'MON': wk = [c1(k)*((d-1)*n+2*k) for k in range(n+1)]
elif which == 'STAR': wk = [0, 0, 1, -3]
wT = torch.tensor(wk)[sz]
def cross(x, y):
    X0 = x.reshape((d,)*n); X1 = y.reshape((d,)*n); out = []
    for R in range(2**n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M0 = X0.permute(*(keep+rest)).reshape(d**len(keep), -1); M1 = X1.permute(*(keep+rest)).reshape(d**len(keep), -1)
        if M0.shape[0] >= M0.shape[1]:
            A = M0.conj().T @ M1; out.append((A.abs()**2).sum())          # ||M0^+ M1||^2 = Tr(rho^x_R rho^y_R)
        else:
            out.append(torch.trace((M0 @ M0.conj().T) @ (M1 @ M1.conj().T)).real)
    return walsh(torch.stack(out), n)
def val(x):
    Z = torch.complex(x[:2*D], x[2*D:]).reshape(D, 2); U, _ = torch.linalg.qr(Z)
    S = (wT*cross(U[:, 0], U[:, 0])).sum(); S2 = (wT*cross(U[:, 1], U[:, 1])).sum(); Q = (wT*cross(U[:, 0], U[:, 1])).sum()
    return Q/torch.sqrt(S*S2 + 1e-30)      # minimise Q/sqrt(SS') = -r
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
def start(k):
    z = rng.standard_normal((D, 2)) + 1j*rng.standard_normal((D, 2))
    if k % 3 == 1:
        g = ghz(n, d); g = np.stack([(g[:, 0]+g[:, 1])/2**.5, (g[:, 0]-g[:, 1])/2**.5], 1); z = g + 0.1*z/np.sqrt(D)
    if k % 3 == 2:
        m = max(2, n-1); g = ghz(m, d); e = ket([0]*(n-m), d) if n > m else np.ones(1)
        g = np.stack([np.kron((g[:, 0]+g[:, 1])/2**.5, e), np.kron((g[:, 0]-g[:, 1])/2**.5, e)], 1); z = g + 0.1*z/np.sqrt(D)
    return np.concatenate([z.real.ravel(), z.imag.ravel()])
best = 1e9
for k in range(nst):
    r = minimize(fg, start(k), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if r.fun < best: best = r.fun; bx = r.x
xt = torch.tensor(bx); Z = torch.complex(xt[:2*D], xt[2*D:]).reshape(D, 2); U, _ = torch.linalg.qr(Z)
S = (wT*cross(U[:, 0], U[:, 0])).sum().item(); S2 = (wT*cross(U[:, 1], U[:, 1])).sum().item(); Q = (wT*cross(U[:, 0], U[:, 1])).sum().item()
fmin = min(a*a*S + (1-a)**2*S2 + 2*a*(1-a)*Q for a in np.linspace(0, 1, 2001))
print(f'   best frame: S={S:.3e} S2={S2:.3e} Q={Q:+.3e}; min over a of F(a,1-a) = {fmin:+.3e}')
np.save(f'ratio_{which}_n{n}_d{d}.npy', bx)
print(f'{which} n={n} d={d}: max over frames of r = -Q/sqrt(SS\') = {-best:.6f}  ({nst} starts)', flush=True)
