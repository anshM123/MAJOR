"""Add the audit-type family (NOTES.md l. 1163 induction applied to a set S of copies, rank two, qutrits):
  ||(Q^{(x)S} (x) id) Pi||_F^2 >= 3^{-|S|} ||Pi||_F^2   <=>   sum_j C(j,s) A_j >= C(N,s) 3^{N-s} / 2   (s = 0..N),
(symmetrised over |S| = s; Q(X) = X - Tr(X) I/3, so ||(Q^S (x) id)Pi||^2 = 3^{-N} sum_{supp E >= S} |Tr Pi E|^2), and
the AME(4,3) check used for the padding bound. Prints the LP optimum with and without the family."""
from math import comb
from flint import fmpq
import numpy as np, itertools
import lpasy as L

def fam(N):
    return [([fmpq(comb(j, s)) for j in range(N + 1)], fmpq(comb(N, s) * 3 ** (N - s), 2), 'ge', f'aud{s}')
            for s in range(1, N + 1)]

for N in (9, 11, 13, 17, 21):
    a = L.run(N)[0]; b = L.run(N, extra=fam)[0]
    print(f'N={N}: LP {a:+.6f}   LP+audit family {b:+.6f}')

# AME(4,3): psi = sum_{a,b} |a, b, a+b, a+2b> / 3 (real); q_4 and enumerator
psi = np.zeros((3,) * 4)
for a in range(3):
    for b in range(3):
        psi[a, b, (a + b) % 3, (a + 2 * b) % 3] = 1 / 3
q = 0.0
for J in itertools.product([0, 1], repeat=4):
    T = [i for i in range(4) if J[i]]
    K = [i for i in range(4) if not J[i]]
    M = psi.transpose(K + T).reshape(3 ** len(K), 3 ** len(T))
    rho = M @ M.T            # marginal on K (traced over T)
    q += (-0.5) ** len(T) * np.sum(rho * rho)
print('AME(4,3) real state: q_4 =', q, ' 19/48 =', 19 / 48,
      ' one-site marginals I/3:', all(np.allclose(np.tensordot(psi, psi, axes=([j for j in range(4) if j != i],) * 2), np.eye(3) / 3) for i in range(4)))

# (2) LP at t = 1/2 with the valid bound A_N >= 1/2, and with the rank/dimension bounds on marginal purities:
#     ||Tr_{S^c} Pi||^2 >= 4 / min(3^s, 2*3^{N-s})  <=>  sum_j C(N-j, s-j) A_j >= C(N,s) 3^s / min(3^s, 2 3^{N-s})
def AN(N):
    e = [fmpq(1) if i == N else fmpq(0) for i in range(N + 1)]
    return [(e, fmpq(1, 2), 'ge', 'AN>=1/2')]
def dim(N):
    out = []
    for s in range(1, N + 1):
        m = min(3 ** s, 2 * 3 ** (N - s))
        out.append(([fmpq(comb(N - j, s - j)) if j <= s else fmpq(0) for j in range(N + 1)],
                    fmpq(comb(N, s) * 3 ** s, m), 'ge', f'dim{s}'))
    return out
for N in (9, 13, 21, 31, 41):
    a = L.run(N)[0]; b = L.run(N, extra=AN)[0]; c = L.run(N, extra=dim)[0]
    print(f'N={N}: LP {a:+.8f}  LP+(A_N>=1/2) {b:+.8f}  LP+dimension bounds {c:+.8f}')
