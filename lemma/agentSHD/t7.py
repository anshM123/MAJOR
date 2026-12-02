import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
t = 2/3
def Qform(X, Y, m):
    """<X, D^{(x)m} Y> for operators on m qubits, D(Z) = (1+t)Z - t Tr(Z) I  per site."""
    Z = Y
    for j in range(m):
        Zr = Z.reshape(2 ** j, 2, 2 ** (m - j - 1), 2 ** j, 2, 2 ** (m - j - 1))
        tr = torch.einsum('aibcid->abcd', Zr)
        Z = ((1 + t) * Zr - t * torch.einsum('abcd,ij->aibcjd', tr, torch.eye(2, dtype=CT))).reshape(2 ** m, 2 ** m)
    return torch.einsum('ij,ij->', X.conj(), Z)
def step(V, n):
    C = V @ V.conj().T; C = C / torch.trace(C).real
    Cr = C.reshape(2 ** (n - 1), 2, 2 ** (n - 1), 2)
    A, B, K = Cr[:, 0, :, 0], Cr[:, 1, :, 1], Cr[:, 0, :, 1]
    m = n - 1
    lhs = (1 + t) * (Qform(K, K, m).real - (K.abs() ** 2).sum())
    rhs = t * (Qform(A, B, m).real - torch.trace(A).real * torch.trace(B).real)
    return lhs - rhs
for n in [2, 3, 4]:
    rng = np.random.default_rng(0)
    def fg(x):
        xt = torch.tensor(x, requires_grad=True); V = torch.complex(xt[:2 ** n * 2], xt[2 ** n * 2:]).reshape(2 ** n, 2)
        v = step(V, n); v.backward(); return v.item(), xt.grad.numpy().copy()
    best = min(minimize(fg, rng.standard_normal(4 * 2 ** n), jac=True, method='L-BFGS-B').fun for _ in range(10))
    print(f'n={n}: min step slack = {best:+.4f}')
