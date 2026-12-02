"""Adversarial test of (*_plane): sumC2 <= V_plane = max_x [V_coarse(x) + sum_pi Vq(K_pi sigma K_pi^+)/p_pi] (plane-element POVMs).
mode 'ratio': maximise sumC2/V_A over rank-rk states;  mode 'np': minimise (V_A - sumC2)/(eps T) at sigma=(1-eps)psi psi^+ + eps D D^+.
usage: advA.py mode rk starts seed [eps]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tl import *
mode = sys.argv[1]; rk = int(sys.argv[2]); starts = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); eps = float(sys.argv[5]) if len(sys.argv) > 5 else 0
n = 2*3*rk*2
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, rk)
    if mode == 'np':
        a = Z[:, :, :1]/torch.linalg.norm(Z[:, :, :1]); b = Z[:, :, 1:]/torch.linalg.norm(Z[:, :, 1:])
        return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
    return Z/torch.linalg.norm(Z)
def VA(P, y):
    x = torch.sigmoid(y)
    xs = [((0, 1), x[0], x[1]), ((0, 2), 1-x[0], x[2]), ((1, 2), 1-x[1], 1-x[2])]
    M = torch.einsum('lac,mbc->abl m'.replace(' ', ''), P, P.conj())  # M[a,b,l,m] = <a|sigma|b> block
    Ma = torch.stack([M[a, a] for a in range(3)]); m = torch.real(Ma[:, 0, 0] + Ma[:, 1, 1])
    sa = torch.stack([2*torch.real(Ma[:, 0, 1]), -2*torch.imag(Ma[:, 0, 1]), torch.real(Ma[:, 0, 0]-Ma[:, 1, 1])], 1)
    s = sa.sum(0); out = 0
    for k, ((a, b), xa, xb) in enumerate(xs):
        p = xa*m[a] + xb*m[b]; sp = xa*sa[a] + xb*sa[b]
        Kd = torch.zeros(3, dtype=P.dtype); Kd[a] = 1; Kd[b] = 1
        w = torch.zeros(3, dtype=torch.float64); w = w.index_put((torch.tensor(a),), torch.sqrt(xa)).index_put((torch.tensor(b),), torch.sqrt(xb))
        Pb = (P*w.to(P.dtype)[None, :, None])[:, [a, b], :]
        out = out + torch.sum((sp - p*s)**2)/p + VqT(Pb)/p
    return out
PAU = [torch.eye(2, dtype=torch.complex128), torch.tensor([[0, 1], [1, 0]], dtype=torch.complex128), torch.tensor([[0, -1j], [1j, 0]]), torch.tensor([[1, 0], [0, -1]], dtype=torch.complex128)]
def VqT(Pb):
    """qubit-B V (degree 2) of sigma_b = sum_c w_c w_c^+ with Pb (2,2,r); closed form tr^2 * lambda_max((T-ab^T)^T(T-ab^T), I-bb^T)"""
    W = Pb.reshape(4, -1); r4 = W @ W.conj().T; tot = torch.real(torch.trace(r4)); r = r4/tot
    R = torch.stack([torch.stack([torch.real(torch.trace(r @ torch.kron(PAU[i], PAU[j]))) for j in range(4)]) for i in range(4)])
    a, b, T = R[1:, 0], R[0, 1:], R[1:, 1:]; A = T - torch.outer(a, b); A = A.T @ A
    Bm = torch.eye(3) - torch.outer(b, b) + 1e-12*torch.eye(3); Lc = torch.linalg.cholesky(Bm)
    Y = torch.linalg.solve_triangular(Lc, A, upper=False); Z = torch.linalg.solve_triangular(Lc, Y.T, upper=False)
    return tot**2*torch.linalg.eigvalsh((Z + Z.T)/2)[-1]
def inner(P, y0, ns=3):
    def f(y):
        q = torch.tensor(y, requires_grad=True); v = -VA(P, q); v.backward(); return v.item(), np.nan_to_num(q.grad.numpy().copy())
    best = None
    for z in [y0] + [3*rng.standard_normal(3) for _ in range(ns)]:
        o = minimize(f, z, jac=True, method='L-BFGS-B', bounds=[(-30, 30)]*3)
        if best is None or o.fun < best.fun: best = o
    return best
st = {'y': rng.standard_normal(3)}
def obj(P, va):
    L = lhsT(P)
    return (L/va) if mode == 'ratio' else -(va - L)/(eps*TT(P))
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    o = inner(P.detach(), st['y'], 1); st['y'] = o.x
    F = obj(P, VA(P, torch.tensor(o.x))); (-F).backward(); return -F.item(), np.nan_to_num(xt.grad.numpy().copy())
best = -1e9
for s in range(starts):
    o = minimize(outer, rng.standard_normal(n), jac=True, method='L-BFGS-B', options={'maxiter': 400})
    P = P_of(torch.tensor(o.x)).detach(); oi = inner(P, st['y'], 15); va = -oi.fun
    F = obj(P, torch.tensor(va)).item()
    print(f' start {s}: objective {F:.6f}  sumC2 {lhsT(P).item():.6f}  V_plane {va:.6f}  T {TT(P).item():.5f}', flush=True)
    if F > best: best = F; np.save(f'advP_{mode}_{rk}.npy', P.numpy())
print('best objective', best, '(ratio mode: >1 violates; np mode: >0 violates)')
