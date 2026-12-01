"""Comparability transport (CT): A-weight at T may be paid by S-weight at any T' comparable with T
(T' subset or superset).  By Hall: for every family Afam of sets,
   sum_{T in Afam} c_T w_A(T) <= sum_{T' in N(Afam)} c_T' w_S(T'),  N = sets comparable to some member.
Sharp weights c_T = (7/3)^|T| - 1/3.  Balanced gauge and a few random gauges."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from fams import *
import itertools
def ct_min(wS, wA, n):
    sets = [frozenset(T) for k in range(n+1) for T in itertools.combinations(range(n), k)]
    N = len(sets); c = np.array([(7/3)**len(T)-1/3 for T in sets])
    a = np.array([c[i]*wA[T] for i, T in enumerate(sets)]); s = np.array([c[i]*wS[T] for i, T in enumerate(sets)])
    comp = np.zeros(N, dtype=np.int64)
    for i, T in enumerate(sets):
        for j, U in enumerate(sets):
            if T <= U or U <= T: comp[i] |= 1 << j
    masks = np.arange(1, 1 << N, dtype=np.int64)
    bits = ((masks[:, None] >> np.arange(N)) & 1).astype(bool)
    nb = np.zeros(len(masks), dtype=np.int64)
    for i in range(N): nb = np.where(bits[:, i], nb | comp[i], nb)
    nbits = ((nb[:, None] >> np.arange(N)) & 1).astype(bool)
    val = nbits.astype(float)@s - bits.astype(float)@a
    k = int(np.argmin(val)); return val[k], [sorted(sets[i]) for i in range(N) if bits[k, i]]
rng = np.random.default_rng(5)
for n in (2, 3, 4):
    print(f"=== n={n}")
    for name, C in families(n).items():
        X, Y = balanced(C); N2 = np.vdot(C, C).real
        wS, wA = sector_weights(X, Y, n); v, fam = ct_min(wS, wA, n)
        worst = v
        for _ in range(3):
            G = np.eye(2)+0.5*(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)))
            wS2, wA2 = sector_weights(X@G, Y@np.linalg.inv(G).conj().T, n); v2, _ = ct_min(wS2, wA2, n); worst = min(worst, v2)
        print(f"{name:28s} R/mu={ratio(C,n):7.3f}  CT Hall min (balanced)={v/N2:+.4f}  worst over gauges={worst/N2:+.4f}  argmin family={fam if v/N2 < 1e-9 else ''}")
