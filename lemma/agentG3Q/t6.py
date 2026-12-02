import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pauli import *
# exact pattern blocks: beta_j == y for j in T, beta_j != y for j not in T
EX = {T: [i for i, b in enumerate(BETAS) if all((b[j]==2) == (j in T) for j in range(3))] for T in SUBS}
def pin(U, V):
    T = Tmat(U, V)/8
    pos = sum(3**len(S)*np.linalg.svd(T[np.ix_(EX[S],EX[S])], compute_uv=False).sum() for S in SUBS)
    neg = sum(2**len(S)*np.linalg.svd(T[np.ix_(IDX[S],IDX[S])], compute_uv=False)[0] for S in SUBS)
    return pos - 2*neg
rng = np.random.default_rng(1)
for nm in FAMS:
    U, V = fam(nm); print(f'{nm:8s} PIN {pin(U,V):.4f}  G3 {G3(U,V):.4f}')
r = np.array([[pin(*f), G3(*f)] for f in [rand_frame(rng) for _ in range(300)]])
print('random: min PIN', r[:,0].min(), 'min G3', r[:,1].min(), 'frac PIN<0', np.mean(r[:,0]<0))
