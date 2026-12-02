"""Exact best-basis induction step for Conjecture Q (qubits).  For site j, with rho = sum_s rho_s (x) s /2:
 M_ab = <rho_a,(J-1)rho_b>, Jp_ab = <rho_a,J rho_b> - Tr rho_a Tr rho_b  (a,b in x,y,z),  J = D^{(x)(n-1)}
 best step_j = 1/4 [ (1+t) Tr M - t Jp_II + lambda_max(t Jp - (1+t) M) ];  avg step_j uses Tr/3 instead of lambda_max.
usage: step3.py n r nst mode(max|avg|avgall)"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
t = 2 / 3
PA = [torch.eye(2, dtype=CT), torch.tensor([[0, 1], [1, 0]], dtype=CT), torch.tensor([[0, -1j], [1j, 0]], dtype=CT), torch.tensor([[1, 0], [0, -1]], dtype=CT)]
def Dop(Y, m):
    Z = Y
    for j in range(m):
        Zr = Z.reshape(2 ** j, 2, 2 ** (m - j - 1), 2 ** j, 2, 2 ** (m - j - 1))
        tr = torch.einsum('aibcid->abcd', Zr)
        Z = ((1 + t) * Zr - t * torch.einsum('abcd,ij->aibcjd', tr, torch.eye(2, dtype=CT))).reshape(2 ** m, 2 ** m)
    return Z
def site_mats(rho, n, j):
    R = rho.reshape([2] * (2 * n)); perm = [k for k in range(n) if k != j] + [j]
    R = R.permute(perm + [n + k for k in perm]).reshape(2 ** (n - 1), 2, 2 ** (n - 1), 2)
    rs = [torch.einsum('aibj,ji->ab', R, s) for s in PA]     # rho_s = Tr_j[(I(x)s) rho]
    m = n - 1; Drs = [Dop(x, m) for x in rs]
    G = torch.stack([torch.stack([torch.einsum('ij,ij->', rs[a].conj(), Drs[b]).real for b in range(4)]) for a in range(4)])
    H = torch.stack([torch.stack([torch.einsum('ij,ij->', rs[a].conj(), rs[b]).real for b in range(4)]) for a in range(4)])
    tr = torch.stack([torch.trace(x).real for x in rs])
    M = (G - H)[1:, 1:]; Jp = G - torch.outer(tr, tr)
    return M, Jp
def step(rho, n, j, mode):
    M, Jp = site_mats(rho, n, j)
    X = t * Jp[1:, 1:] - (1 + t) * M
    top = torch.linalg.eigvalsh(X)[-1] if mode == 'max' else torch.trace(X) / 3
    return 0.25 * ((1 + t) * torch.trace(M) - t * Jp[0, 0] + top)
if __name__ == '__main__':
    n, r, nst, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    def obj(x):
        V = torch.complex(x[:2 ** n * r], x[2 ** n * r:]).reshape(2 ** n, r); rho = V @ V.conj().T; rho = rho / torch.trace(rho).real
        s = torch.stack([step(rho, n, j, 'avg' if mode == 'avgall' else mode) for j in range(n)])
        if mode == 'avgall': return s.mean()
        return torch.logsumexp(300 * s, 0) / 300
    def fg(x):
        xt = torch.tensor(x, requires_grad=True); v = obj(xt); v.backward(); return v.item(), np.nan_to_num(xt.grad.numpy().copy())
    rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 0)
    best = min((minimize(fg, rng.standard_normal(2 * 2 ** n * r), jac=True, method='L-BFGS-B', options={'maxiter': 2000}) for _ in range(nst)), key=lambda q: q.fun)
    x = torch.tensor(best.x); V = torch.complex(x[:2 ** n * r], x[2 ** n * r:]).reshape(2 ** n, r); rho = V @ V.conj().T; rho = rho / torch.trace(rho).real
    s = [step(rho, n, j, 'avg' if mode == 'avgall' else mode).item() for j in range(n)]
    print(f'mode={mode} n={n} rank<={r}: min over rho of {"mean" if mode=="avgall" else "max"}_j step = {(np.mean(s) if mode=="avgall" else max(s)):+.4e}  per-site {np.round(s,4)}  eigs {torch.linalg.eigvalsh(rho).numpy()[::-1][:3].round(3)}', flush=True)
