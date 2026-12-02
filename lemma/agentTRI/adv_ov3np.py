"""Adversarial near-pure search for (OV3): minimise (V - Croof^2)/(eps T).
V via rank-1 POVM (K=9) maximisation, Croof via frame (K=r) minimisation; Danskin gradients.
usage: adv_ov3np.py eps r starts seed [init.npy]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
from tri import _croof_f, _v_f
eps = float(sys.argv[1]); r = int(sys.argv[2]); S = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
n = 2*3*r*2; KV = 9; KC = r
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, r)
    a = Z[:, :, :1]/torch.linalg.norm(Z[:, :, :1]); b = Z[:, :, 1:]/torch.linalg.norm(Z[:, :, 1:])
    return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
def TT(P):
    M = torch.einsum('lac,mac->lm', P, P.conj()); return 4*torch.real(M[0, 0]*M[1, 1]-M[0, 1]*M[1, 0])
def croofT(P, q):
    Q = orthT(torch.complex(q[:KC*r], q[KC*r:]).reshape(KC, r)); Y = torch.einsum('lac,kc->kla', P, Q)
    G = Y @ Y.conj().transpose(1, 2); det = torch.real(G[:, 0, 0]*G[:, 1, 1] - G[:, 0, 1]*G[:, 1, 0]).clamp(min=0)
    return torch.sum(2*torch.sqrt(det + 1e-30))
def solve(P, wv, wc, ns):
    Pt = P.detach(); bv = None; bc = None
    for x0 in ([wv] if wv is not None else []) + [rng.standard_normal(6*KV) for _ in range(ns)]:
        o = minimize(_v_f, x0, args=(Pt, KV), jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-12})
        if bv is None or o.fun < bv.fun: bv = o
    for x0 in ([wc] if wc is not None else []) + [rng.standard_normal(2*KC*r) for _ in range(ns)]:
        o = minimize(_croof_f, x0, args=(Pt, KC, r), jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-12})
        if bc is None or o.fun < bc.fun: bc = o
    return bv, bc
st = {'v': None, 'c': None}
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    bv, bc = solve(P, st['v'], st['c'], 1); st['v'], st['c'] = bv.x, bc.x
    Q = orthT(torch.complex(torch.tensor(bv.x[:3*KV]), torch.tensor(bv.x[3*KV:])).reshape(KV, 3))
    g = (VKT(P, Q) - croofT(P, torch.tensor(bc.x))**2)/(eps*TT(P)); g.backward()
    return g.item(), np.nan_to_num(xt.grad.numpy().copy())
x0f = None
if len(sys.argv) > 5:
    Pf = np.load(sys.argv[5]); x0f = np.concatenate([Pf.real.ravel(), Pf.imag.ravel()])
best = 1e9
for s in range(S):
    st['v'] = st['c'] = None
    xs = x0f + 0.02*s*rng.standard_normal(n) if x0f is not None else rng.standard_normal(n)
    o = minimize(outer, xs, jac=True, method='L-BFGS-B', options={'maxiter': 200})
    P = P_of(torch.tensor(o.x)); bv, bc = solve(P, st['v'], st['c'], 8); T = TT(P).item()
    g = (-bv.fun - bc.fun**2)/(eps*T)
    print(f' start {s}: (V-Croof^2)/(eps T) = {g:+.5f}  V {-bv.fun:.7f} Croof^2 {bc.fun**2:.7f} sumC2 {lhs(P.numpy()):.7f} T {T:.6f}', flush=True)
    if g < best: best = g; np.save(f'ov3np_{r}_{sys.argv[1]}_{sys.argv[4]}.npy', P.numpy())
print('min', best)
