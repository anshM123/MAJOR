"""SV_n for C = U M U^+ with a general (non-normal) 2x2 M (u = v): (5/3)^n q_n(C) >= ||M||^2 - (4/3)|det M|.
q_n(C) = sum_J (-2/5)^{|J|} ||Tr_J C||^2.  Adversarial minimisation of the normalised slack.  usage: genM.py n d nst"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
n, d, nst = map(int, sys.argv[1:4]); D = d ** n
ratio = float(sys.argv[4]) if len(sys.argv) > 4 else None   # fix sigma2/sigma1
def qn(C):
    X = C.reshape((d,) * (2 * n)); tot = 0
    for R in range(2 ** n):      # R = kept set; J = traced = complement
        keep = [j for j in range(n) if R >> j & 1]; tr = [j for j in range(n) if not R >> j & 1]
        Y = X
        # partial trace over tr
        letters = 'abcdefghijklmnop'; up = list(letters[:n]); lo = list(letters[n:2 * n])
        for j in tr: lo[j] = up[j]
        outs = ''.join(up[j] for j in keep) + ''.join(lo[j] for j in keep)
        Y = torch.einsum(''.join(up) + ''.join(lo) + '->' + outs, X)
        tot = tot + (-0.4) ** len(tr) * (Y.abs() ** 2).sum()
    return tot
def val(x):
    z = torch.complex(x[:2 * D], x[2 * D:4 * D]).reshape(D, 2); U, _ = torch.linalg.qr(z)
    M = torch.complex(x[4 * D:4 * D + 4], x[4 * D + 4:4 * D + 8]).reshape(2, 2)
    if ratio is not None:
        W1, _ = torch.linalg.qr(M); W2, _ = torch.linalg.qr(M.conj().T)
        M = W1 @ torch.diag(torch.tensor([1.0, ratio], dtype=CT)) @ W2.conj().T
    C = U @ M @ U.conj().T
    rhs = (M.abs() ** 2).sum() - 4 / 3 * torch.linalg.det(M).abs()
    return ((5 / 3) ** n * qn(C) - rhs) / (M.abs() ** 2).sum()
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), np.nan_to_num(xt.grad.numpy().copy())
rng = np.random.default_rng(11)
b = min((minimize(fg, rng.standard_normal(4 * D + 8), jac=True, method='L-BFGS-B', options={'maxiter': 3000}) for _ in range(nst)), key=lambda q: q.fun)
x = torch.tensor(b.x); M = torch.complex(x[4 * D:4 * D + 4], x[4 * D + 4:4 * D + 8]).reshape(2, 2)
if ratio is not None: M = torch.diag(torch.tensor([1.0, ratio], dtype=CT))
print(f'general-M SV n={n} d={d}: min normalised slack = {b.fun:+.3e}; singular values of M at min: {torch.linalg.svdvals(M).numpy().round(4)}', flush=True)
