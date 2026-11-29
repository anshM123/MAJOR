"""Check 4 f^+(u,v) = b(z) - Re a(z), 4 f^-(u,v) = b(z) - |a(z)|, z = u + i v,
a(z) = (z(x)z)^T W^{(x)n} (z(x)z), b(z) = <zbar(x)z| W^{(x)n} |zbar(x)z>, W = I - F/2 per site."""
import numpy as np
from lib import f_direct
from functools import reduce
rng = np.random.default_rng(7)
F9 = np.zeros((9, 9))
for a in range(3):
    for b in range(3): F9[3*b+a, 3*a+b] = 1
W1 = np.eye(9) - F9/2
def Wn_apply(x, n):
    # x in (C^3)^n (x) (C^3)^n (replica1 sites, replica2 sites) -> apply W at each site pair
    T = x.reshape([3]*(2*n))
    for i in range(n):
        T = np.moveaxis(T, [i, n+i], [0, 1]); sh = T.shape
        T = (W1 @ T.reshape(9, -1)).reshape(sh)
        T = np.moveaxis(T, [0, 1], [i, n+i])
    return T.reshape(-1)
for n in (1, 2, 3):
    for trial in range(3):
        u, v = rng.standard_normal(3**n), rng.standard_normal(3**n); z = u + 1j*v
        zz = np.kron(z, z); a = zz @ Wn_apply(zz, n)
        zbz = np.kron(z.conj(), z); b = (zbz.conj() @ Wn_apply(zbz, n)).real
        fp, fm = f_direct(u, v, n, 1), f_direct(u, v, n, -1)
        print(n, '4f+ - (b - Re a) =', 4*fp - (b - a.real), '  4f- - (b - |a|) =', 4*fm - (b - abs(a)))
