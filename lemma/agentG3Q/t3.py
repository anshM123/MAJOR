import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pauli import *
def Dval(U, V):
    T = Tmat(U, V); a = np.abs(np.diag(T)); tot = 0
    for S in SUBS:
        sv = np.linalg.svd(T[np.ix_(IDX[S], IDX[S])], compute_uv=False)
        tot += 2**(len(S)-3)*(a[IDX[S]].sum() - 2*sv[0])
    return tot
rng = np.random.default_rng(1)
for nm in FAMS:
    U, V = fam(nm)
    vals = [Dval(*lu(U, V, rng)) for _ in range(30)]
    print(f'{nm:8s} D(std basis) {Dval(U,V):.4f}  max over random LU {max(vals):.4f}')
r = [Dval(*rand_frame(rng)) for _ in range(300)]
print('random frames: min D', min(r), ' frac negative', np.mean(np.array(r) < 0))
