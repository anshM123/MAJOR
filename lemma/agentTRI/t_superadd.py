"""Is sqrt(V) superadditive?  V(s1+s2) >= (sqrt V(s1) + sqrt V(s2))^2 ?  (would give Croof^2 <= V for every d).
s1, s2 of rank <= 2 so that V(s_i) = 4 det rho_L - C(rho_LC)^2 exactly (Wootters on the qubit purifier)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
def Vexact_r2(P):   # P (2,3,r<=2), unnormalised
    r = P.shape[2]
    if r == 1: return Tval(P)
    # rho_LC: indices (l,c),(m,c')
    rLC = np.einsum('lac,mad->lcmd', P, P.conj()).reshape(4, 4)
    return Tval(P) - C4(rLC)**2
rng = np.random.default_rng(8); worst = 9
for t in range(int(sys.argv[1])):
    r1, r2 = rng.integers(1, 3, size=2)
    P1 = rand_psi(r1, rng)*rng.uniform(.3, 1); P2 = rand_psi(r2, rng)*rng.uniform(.3, 1)
    if t % 3 == 0: P1[:, :, 1:] *= .1; P2[:, :, 1:] *= .1
    V1, V2_ = Vexact_r2(P1), Vexact_r2(P2)
    P = np.concatenate([P1, P2], 2); tr = np.real(np.trace(sigma(P)))
    v, _ = Vlow(P/np.sqrt(tr), rng, starts=3); V12 = v*tr**2
    rhs = (np.sqrt(V1) + np.sqrt(V2_))**2; worst = min(worst, (V12 - rhs)/tr**2)
    print(f'r=({r1},{r2})  V(s1+s2) {V12:.6f}  (sqrtV1+sqrtV2)^2 {rhs:.6f}  margin {(V12-rhs)/tr**2:+.3e}', flush=True)
print('worst normalised margin', worst)
