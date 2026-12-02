"""u = v, common diagonal M shadow of CGSL_tw (generalises agentT23 Cor 4'):
   Sum_T c_t(|T|) p_T >= 0,  p_T = Tr[Pi_T (C (x) C)],  C = a u0u0^+ + b u1u1^+ (a,b>=0),
   c_t(k) = (-1)^k ((1+2t)^k - 1) + 2 t^k [k odd]      (c_t(1) = 0: singles cancel).
Check: identity vs direct sector sum, then adversarial minimisation of the normalised LHS. usage: shadow.py n t nst"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import twb
n, t, nst = int(sys.argv[1]), float(eval(sys.argv[2])), int(sys.argv[3])
def ct(k): return (-1) ** k * ((1 + 2 * t) ** k - 1) + (2 * t ** k if k % 2 else 0)
def pT(u0, u1, a, b):
    """p_T for C = a u0u0^+ + b u1u1^+ via Tr(rho-type) Walsh transform: p_T = 2^-n sum_R (-1)^{|R cap T|} Tr[(C_R)^2]... use fvals."""
    U = torch.stack([u0, u1]).reshape((2,) + (2,) * n)
    f, tU, _ = twb.fvals(U, U, n)   # f_R[k,l,k',l'] = <u_k u_l|F_R|u_k' u_l'>
    w = torch.tensor([a, b], dtype=twb.CT)
    # Tr[F_R (C (x) C)] = sum_{k,l} w_k w_l <u_k u_l|F_R|u_k u_l>
    tr = {R: sum(w[k] * w[l] * f[R].reshape(2, 2, 2, 2)[k, l, k, l] for k in range(2) for l in range(2)).real for R in f}
    return {T: 2.0 ** (-n) * sum((-1) ** len(set(R) & set(T)) * tr[R] for R in tr) for T in twb.subsets(n)}
def lhs(p):
    z = torch.complex(p[:2 * 2 ** n], p[2 * 2 ** n:4 * 2 ** n]).reshape(2, -1); u0, u1 = twb.orth2(z[0], z[1])
    a, b = torch.sigmoid(p[-2]), torch.sigmoid(p[-1])
    P = pT(u0, u1, a, b)
    return sum(ct(len(T)) * P[T] for T in P) / (a * b)
# identity check: t * [sum_S t^{|S|-1} l_S(C) + 2 sum_K t^{|K|-1} p_K] == sum_T c_t(|T|) p_T, with l_S(C) direct
rng = np.random.default_rng(0)
z = rng.standard_normal((2, 2 ** n)) + 1j * rng.standard_normal((2, 2 ** n)); a, b = 0.7, 0.4
u0, u1 = twb.orth2(torch.tensor(z[0]), torch.tensor(z[1]))
U = torch.stack([u0, u1]).reshape((2,) + (2,) * n)
P, DU, _ = twb.fast(U, U, n)
M = torch.tensor([a, 0, 0, b], dtype=twb.CT)
PT = lambda X: X.reshape(2, 2, 2, 2).permute(0, 3, 2, 1).reshape(4, 4)
lS = {S: torch.real(M.conj() @ PT(P[S]) @ M).item() for S in twb.nonempty(n)}
pp = pT(u0, u1, a, b)
L1 = t * (sum(t ** (len(S) - 1) * lS[S] for S in lS) + 2 * a * b * sum(t ** (len(K) - 1) * DU[K].item() for K in DU))
L2 = sum(ct(len(T)) * pp[T].item() for T in pp)
print(f'n={n} t={t:.4f}: identity check {L1:.10f} vs {L2:.10f}; p_K = ab (D^K)^2 err {max(abs(pp[K].item() - a*b*DU[K].item()) for K in DU):.1e}')
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = lhs(p); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
best = 9
for s in range(nst):
    r = minimize(fg, rng.standard_normal(4 * 2 ** n + 2), jac=True, method='L-BFGS-B', options={'maxiter': 2000}); best = min(best, r.fun)
# GHZ value
print(f'  adversarial min of sum_T c(|T|) p_T / (ab): {best:+.3e}   (GHZ value: {2*2.0**(-n)*((1+t)**n-(1-t)**n+(-2*t)**n):+.4f})')
