"""Named families for the qutrit star (P2 - 3P3 >= 0) and MON_(n,3), T1 (rank-2 C, alpha in {1/2, 0.8}).
usage: python3 -I fams3.py > fams3.out"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
rng = np.random.default_rng(5)
def report(name, U, n, d):
    out = []
    for a in (0.5, 0.8):
        V = weighted(orth(U), [a, 1-a]); P = agg(pat(V, n, d), n)
        s = f'a={a}: T1={Phi1(P, n):+.4f} MON={MON(P, n, d):+.4f}'
        if n == 3: s += f' STAR={P[2]-3*P[3]:+.4f}'
        out.append(s)
    print(f'{name:34s} n={n} d={d} | ' + ' | '.join(out), flush=True)
d = 3
for n in (3, 4):
    g0 = ket([0]*n, d); g1 = ket([1]*n, d); g2 = ket([2]*n, d)
    report('GHZ(0,1)', np.stack([g0, g1], 1), n, d)
    report('GHZ+-(0,1)', np.stack([g0+g1, g0-g1], 1), n, d)
    report('qutrit GHZ3 vs (0-1)', np.stack([g0+g1+g2, g0-g1], 1), n, d)
    w = [sum(ket([v if i == j else 0 for i in range(n)], d) for j in range(n)) for v in (1, 2)]
    report('W-core {0^n, W1}', np.stack([g0, w[0]], 1), n, d)
    report('W1 vs W2', np.stack([w[0], w[1]], 1), n, d)
    report('{W1+W2, 0^n + 2^n}', np.stack([w[0]+w[1], g0+g2], 1), n, d)
    # totally antisymmetric-flavoured: sum over permutations of (0,1,2) with signs (n=3)
    if n == 3:
        import itertools
        A = sum((1 if (p[0]-p[1])*(p[1]-p[2])*(p[0]-p[2]) > 0 else -1)*ket(list(p), 3) for p in itertools.permutations(range(3)))
        S = sum(ket(list(p), 3) for p in itertools.permutations(range(3)))
        report('antisym(012) vs sym(012)', np.stack([A, S], 1), n, d)
        # [[3,1,2]]_3 code: |j_L> = sum_k |k, k+j, k+2j>
        cw = [sum(ket([k % 3, (k+j) % 3, (k+2*j) % 3], 3) for k in range(3)) for j in range(3)]
        report('[[3,1,2]]_3 codewords 0,1', np.stack([cw[0], cw[1]], 1), n, d)
        report('[[3,1,2]]_3 codewords 0+1, 2', np.stack([cw[0]+cw[1], cw[2]], 1), n, d)
    for k in range(3):
        report(f'random #{k}', rng.standard_normal((d**n, 2))+1j*rng.standard_normal((d**n, 2)), n, d)
