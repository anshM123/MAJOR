import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
# Omega_pi = sum_R omega(|R|) rho^pi_R (x) I_{R^c}  for T2 coefficients;  Q(pi,w) = <w|Omega_pi|w>
t = 2/3
def omega(r, n, which):
    if which == 'T1':
        return (-t) ** (n - r) * (1 + t) ** r - (1 + t) * (r == n) + t * (r == 0)
    return (-t) ** (n - r) * (1 + t) ** r - (r == n) + ((1 + t) / 2) ** (n - r) * ((1 - t) / 2) ** r - ((1 - t) / 2) ** (n - r) * ((1 + t) / 2) ** r
def Omega(pi, n, d, which='T2'):
    X = pi.reshape((d,) * n); D = d ** n; Om = torch.zeros(D, D, dtype=CT)
    for R in range(2 ** n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M = X.permute(keep + rest).reshape(d ** len(keep), -1); rho = M @ M.conj().T
        # embed rho on sites keep, identity on rest, in natural order
        op = torch.kron(rho, torch.eye(d ** len(rest), dtype=CT)).reshape((d,) * (2 * n))
        order = keep + rest
        inv = [order.index(j) for j in range(n)]
        op = op.permute(inv + [n + i for i in inv]).reshape(D, D)
        Om = Om + omega(len(keep), n, which) * op
    return Om
if __name__ == '__main__':
    # sanity: Q via Omega vs laws
    n, d = 4, 2; torch.manual_seed(0)
    U = frame(torch.randn(d ** n, 2, dtype=CT), n, d)
    S, S2, Q = SSQ(U, n, d, lambda k: c_T2(k, t))
    Om = Omega(U[:, 0], n, d)
    print('check', Q.item(), (U[:, 1].conj() @ Om @ U[:, 1]).real.item(), S.item(), (U[:, 0].conj() @ Om @ U[:, 0]).real.item())
    for n in [3, 4, 5]:
        fams = {'prod': ket([0] * n, 2, n), 'W': wstate(n), 'GHZ+': ghzpm(n)[:, 0], 'Bell(x)0': kron(torch.tensor([1, 0, 0, 1], dtype=CT) / 2 ** .5, ket([0] * (n - 2), 2, n - 2)),
                'Dicke2': dicke(n, 2), 'rand': frame(torch.randn(2 ** n, 1, dtype=CT), n, 2, 1)[:, 0]}
        for which in ['T1', 'T2']:
            print(n, which, {k: round(torch.linalg.eigvalsh(Omega(v, n, 2, which)).min().item(), 4) for k, v in fams.items()})
