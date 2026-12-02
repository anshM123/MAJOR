"""Larger-n structured frames (d=2), CGSL_tw excess at several t. usage: bigfam.py n"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools, twb
from fams import wst, ghz, zeros, core1, Pp, Pm
from twb import kron, ket
n = int(sys.argv[1]); e = np.eye(2, dtype=complex)
def dicke(m, k):
    v = np.zeros(2 ** m, dtype=complex)
    for S in itertools.combinations(range(m), k): v[sum(1 << (m - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
m = n - 1
F = {
 'F1-W': core1(wst(m), zeros(m)),
 'F1-D2': core1(dicke(m, 2), zeros(m)),
 'F1-(W+0)': core1((wst(m) + zeros(m)) / np.sqrt(2), zeros(m)),
 'F4-W/W-': core1(wst(m), (wst(m) - 0 * zeros(m)) * 0 + dicke(m, 2)),
 'F1-WxW': core1(kron(wst(m // 2), wst(m - m // 2)), zeros(m)),
 'Wcore': (zeros(n), wst(n), zeros(n), wst(n)),
 'Wcore-vs-1site': (zeros(n), wst(n), zeros(n), ket('1' + '0' * (n - 1))),
 'Wcore-vs-GHZ': (zeros(n), wst(n), zeros(n), ket('1' * n)),
 'W/Wbar': (wst(n), dicke(n, n - 1), wst(n), dicke(n, n - 1)),
 'GHZ': (zeros(n), ket('1' * n), zeros(n), ket('1' * n)),
 '0W-vs-1W': (kron(e[0], wst(m)), kron(e[1], wst(m)), kron(e[0], zeros(m)), kron(e[1], wst(m))),
}
ts = [2 / 3, 0.7, 0.72, 0.75]
print(f'n={n}: CGSL_tw excess at t = {[round(t,3) for t in ts]}')
for nm, f in F.items():
    U, V = twb.frame_np(*f, n, 2)
    ex = [twb.excess(U, V, n, t).item() for t in ts]
    print(f'  {nm:16s} ' + ' '.join(f'{x:+.4f}' for x in ex), flush=True)
