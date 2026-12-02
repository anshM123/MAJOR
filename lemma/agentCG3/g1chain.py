"""G1 at d=2 (all n) via: (i) P1-roof bound g(P_j) >= -1/2 C(rho_jL) C(sigma_jL);
(ii) CKW/Osborne-Verstraete  sum_j C(rho_jL)^2 <= 4 det rho_L; (iii) Cauchy-Schwarz.
Also tests the d=3 plane-compressed analogue."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
rng = np.random.default_rng(7)
def conc(r):   # homogeneous Wootters concurrence of 4x4 PSD (qubit x qubit)
    rt = Jnp @ r.conj() @ Jnp
    w, Q = np.linalg.eigh((r + r.conj().T) / 2); sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    l = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh(sq @ rt @ sq), 0, None)))[::-1]
    return max(0, l[0] - l[1] - l[2] - l[3])
def psi_of(U):  # U: (2,d,..,d) -> psi with L last
    n = U.ndim - 1; return np.moveaxis(U.numpy(), 0, -1)
def marg_jL(psi, j, plane=None):
    n = psi.ndim - 1; d = psi.shape[0]
    p = psi
    if plane is not None:
        p = np.tensordot(plane.conj(), p, axes=([1], [j])); p = np.moveaxis(p, 0, j)  # plane: 2 x d isometry rows
    other = [k for k in range(n) if k != j]
    M = np.moveaxis(p, [j, n], [0, 1]).reshape(p.shape[j] * 2, -1)
    return M @ M.conj().T
def rhoL(psi):
    M = psi.reshape(-1, 2); return M.T @ M.conj()
def frames(n, d, kind):
    if kind == 'rand':
        return frame_from(torch.tensor(rng.standard_normal(8 * d**n)), n, d)
    if kind == 'low':   # near product / structured
        p = rng.standard_normal(8 * d**n) * np.exp(rng.standard_normal(8 * d**n) * 2)
        return frame_from(torch.tensor(p), n, d)
worst = {}
for (n, d) in [(3, 2), (4, 2), (2, 3), (3, 3)]:
    w1 = w2 = w3 = 9; 
    for it in range(300):
        U, V = frames(n, d, 'rand' if it % 2 else 'low'); P = Pmats(U, V, n)
        ps, ph = psi_of(U), psi_of(V)
        if d == 2:
            cu = [conc(marg_jL(ps, j)) for j in range(n)]; cv = [conc(marg_jL(ph, j)) for j in range(n)]
            for j in range(n): w1 = min(w1, gval(P[(j,)]) + 0.5 * cu[j] * cv[j])
            w2 = min(w2, 4 * np.linalg.det(rhoL(ps)).real - sum(c**2 for c in cu))
            w3 = min(w3, sum(gval(P[(j,)]) for j in range(n)) + 2)
        else:
            E = np.eye(d); planes = [E[[a, b]] for a in range(d) for b in range(a + 1, d)]
            cu = [[conc(marg_jL(ps, j, pl)) for pl in planes] for j in range(n)]
            cv = [[conc(marg_jL(ph, j, pl)) for pl in planes] for j in range(n)]
            for j in range(n): w1 = min(w1, gval(P[(j,)]) + 0.5 * sum(a * b for a, b in zip(cu[j], cv[j])))
            w2 = min(w2, 4 * np.linalg.det(rhoL(ps)).real - sum(c**2 for cc in cu for c in cc))
            w3 = min(w3, sum(gval(P[(j,)]) for j in range(n)) + 2)
    print(f'n={n} d={d}: min[g_j + 1/2 CC] = {w1:.2e}   min[4det rhoL - sum C^2] = {w2:.2e}   min[G1+2] = {w3:.3e}', flush=True)
