import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
torch.manual_seed(1)
for (n, d) in [(3, 2), (4, 2), (5, 2), (3, 3)]:
    U = frame(torch.randn(d ** n, 2, dtype=CT), n, d)
    a, b = 0.8, 0.3
    V = U * torch.tensor([a ** .5, b ** .5], dtype=CT)
    f = purity_profile(V, n, d); p = walsh(f, n)
    full = (1 << n) - 1
    qn = sum((-0.4) ** popc(full ^ R) * f[R] for R in range(2 ** n))
    pf = sum(0.6 ** (n - popc(T)) * (-1.4) ** popc(T) * p[T] for T in range(2 ** n))
    svr = 0.6 ** n * (a * a + b * b - 4 / 3 * a * b)
    odd = sum(p[T] for T in range(2 ** n) if popc(T) % 2)
    # decomposition p = a^2 s + b^2 s' + 2ab q
    s = walsh(purity_profile(U[:, :1], n, d), n); s2 = walsh(purity_profile(U[:, 1:], n, d), n)
    # cross: f_R = Tr rho_R rho'_R
    X0 = U[:, 0].reshape((d,) * n); X1 = U[:, 1].reshape((d,) * n)
    fc = []
    for R in range(2 ** n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M0 = X0.permute(keep + rest).reshape(d ** len(keep), -1); M1 = X1.permute(keep + rest).reshape(d ** len(keep), -1)
        fc.append(torch.trace(M0 @ M0.conj().T @ M1 @ M1.conj().T).real)
    q = walsh(torch.stack(fc), n)
    dec = (p - (a * a * s + b * b * s2 + 2 * a * b * q)).abs().max()
    T1 = sum(c_T1(popc(T)) * p[T] for T in range(2 ** n))
    print(f'n={n} d={d}: qn={qn:.10f} patternform={pf:.10f}  oddmass-ab={odd-a*b:.1e}  decomp err={dec:.1e}  q odd mass={sum(q[T] for T in range(2**n) if popc(T)%2):.6f}')
    print(f'   (5/3)^n (q - SVrhs) = {(qn - svr) / 0.6 ** n:.10f}   T1 functional = {T1:.10f}')
