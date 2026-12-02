# Lemma 1.2 (a)-(d) numerically for random f, h, Lambda; affinity of Q_t/t (agentAMAH2 Prop 1) from the definitions.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, math
rng = np.random.default_rng(8)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
cr = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
Qop = lambda T: -T @ eps
sym = lambda M: (M + M.T) / 2
err = 0
for _ in range(2000):
    lam = math.exp(rng.standard_normal()); Lam = np.diag([lam, 1 / lam]).astype(complex); Li = np.linalg.inv(Lam)
    f = np.linalg.qr(cr(2, 2))[0]; h = np.linalg.qr(cr(2, 2))[0]
    J = np.outer(f[:, 0], f[:, 0].conj()) - np.outer(f[:, 1], f[:, 1].conj()); Jc = Li @ J @ Lam
    Y = cr(2, 2); y = cr(2); Y0 = Y - np.trace(Y) / 2 * np.eye(2)
    Tb = Lam @ Y0 @ eps @ Lam
    err = max(err, abs(Qop(Tb) - Lam @ Y0 @ Li).max(), abs(np.trace(J @ Qop(Tb)) - np.trace(Jc @ Y)))
    Tc = [Lam @ sym(eps @ h[:, [c]] @ y[None, :]) @ Lam for c in range(2)]
    dT = [np.trace(J @ Qop(T)) for T in Tc]
    err = max(err, max(abs(dT[c] + h[:, c] @ Jc @ y) for c in range(2)), abs(sum(abs(v) ** 2 for v in dT) - np.linalg.norm(Jc @ y) ** 2))
    for i, j in [(0, 1), (1, 0)]:
        fi, fj = f[:, i], f[:, j]
        q = [fi.conj() @ Qop(T) @ fj for T in Tc]
        err = max(err, max(abs(q[c] + (fi.conj() @ Lam @ y) * (h[:, c] @ Li @ fj)) for c in range(2)))
        err = max(err, abs(sum(abs(v) ** 2 for v in q) - np.linalg.norm(Lam @ fi) ** 2 * abs(fi.conj() @ Lam @ y) ** 2))
        err = max(err, abs(np.vdot(Lam @ fi, Li @ fj)), abs(np.linalg.norm(Lam @ fi) - np.linalg.norm(Li @ fj)))
    Tsym = sym(cr(2, 2))
    err = max(err, max(abs(Tsym @ (eps.T @ f[:, c]) - Qop(Tsym) @ f[:, c]).max() for c in range(2)))
print('Lemma 1.2 (a)-(d) and Bessel facts: max abs err', err)
# affinity: Q_t/t for fixed family, alpha, beta, unitaries U_S, from the definitions
from core import *
g = torch.Generator().manual_seed(4)
d, K = 3, 3
u0 = crandn(d, d, gen=g); v0 = crandn(d, d, gen=g); us = [crandn(d, d, gen=g) for _ in range(K)]; vs = [crandn(d, d, gen=g) for _ in range(K)]
US = {S: torch.linalg.qr(crandn(K, K, gen=g))[0] for S in SETS}
al, be = 0.7, 1.3
def Qt_over_t(t):
    w = {'A': t, 'B': t, 'AB': t * t}
    e0 = sum(w[S] * E(S, u0, v0) for S in SETS); E1 = sum(w[S] * E(S, a, b) for S in SETS for a in us for b in vs)
    cross = sum(w[S] * torch.trace(US[S] @ Zmat(S, u0, us, v0, vs)).real for S in SETS)
    DU = torch.sqrt(sum(Dsq(u0, u) for u in us)); DV = torch.sqrt(sum(Dsq(v0, v) for v in vs))
    return ((al ** 2 * e0 + be ** 2 * E1 - 2 * al * be * cross + 2 * al * be * t * DU * DV) / t).item()
ts = np.linspace(0.05, 1.0, 12); vals = np.array([Qt_over_t(t) for t in ts])
fit = np.polyfit(ts, vals, 1); print('affinity of Q_t/t: max deviation from linear fit', abs(np.polyval(fit, ts) - vals).max(), ' (scale', abs(vals).max(), ')')
