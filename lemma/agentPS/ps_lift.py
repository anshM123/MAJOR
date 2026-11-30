"""Exact (python-flint) check that every LP+shadow-feasible enumerator (A, B) lifts to a feasible point of the full
pure-state-decomposition relaxation (ps_sdp.py): the 'Werner lift'
    C_j = diag(A_j, c_j, c_j, c_j),  c_j = (B_j - A_j)/3,   T_j = A_j I(x)I + c_j (xx + yy + zz).
T_j is diagonal in the Bell basis: eigenvalue A_j + c_j = (2A_j + B_j)/3 on the triplet, 2A_j - B_j on the singlet.
Checked exactly at the extremal LP vertices N = 9, 11, 13 (lp_extremal points recomputed by lpasy.run):
  Gram PSD (A_j >= 0, c_j >= 0), operator MacWilliams on both Bell sectors, operator shadow on both sectors,
  and the pure-state LP of every psi in the range: A^psi = (2A + B)/3 for every psi (independent of psi),
  A^psi_0 = 1, A^psi_1 = 0, sum = 3^N, self-dual MacWilliams, A^psi >= 0, shadow(A^psi) >= 0."""
import sys
sys.path.insert(0, '../agentRIasy')
from flint import fmpq
import lpasy as L

for N in (9, 11, 13):
    f, ev = L.run(N)
    val, A, *_ = ev
    B = L.Bvec(N, A)
    K = L.kraw(N, 1, 8, 1, -1); Ks = L.kraw(N, 4, 2, 1, -1)
    n = N + 1
    trip = [(2 * A[j] + B[j]) / 3 for j in range(n)]
    sing = [2 * A[j] - B[j] for j in range(n)]
    c = [(B[j] - A[j]) / 3 for j in range(n)]
    Kx = lambda v, m: sum(K[m][j] * v[j] for j in range(n)) / fmpq(3) ** N
    Sx = lambda v, m: sum(Ks[m][j] * v[j] for j in range(n))
    ok = {
        'Gram PSD': all(A[j] >= 0 and c[j] >= 0 for j in range(n)),
        'C_1 = 0': A[1] == 0 and B[1] == 0,
        'opMacW triplet (T F = +T)': all(Kx(trip, m) == trip[m] for m in range(n)),
        'opMacW singlet (T F = -T)': all(Kx(sing, m) == -sing[m] for m in range(n)),
        'op shadow triplet': all(Sx(trip, m) >= 0 for m in range(n)),
        'op shadow singlet': all(Sx(sing, m) >= 0 for m in range(n)),
        'pure: A0=1,A1=0,sum=3^N': trip[0] == 1 and trip[1] == 0 and sum(trip) == 3 ** N,
        'pure: A^psi >= 0': all(x >= 0 for x in trip),
        'pure: self-dual MacW': all(Kx(trip, m) == trip[m] for m in range(n)),
        'pure: shadow >= 0': all(Sx(trip, m) >= 0 for m in range(n)),
        'odd pure shadows vanish': all(Sx(trip, m) == 0 for m in range(1, n, 2)),
    }
    print(f'N={N}: q = {val} = {float(val):+.9f}; Werner lift feasible: {all(ok.values())}')
    for k, v in ok.items():
        print(f'   {k}: {v}')
    print('   A^psi = (2A+B)/3 =', [str(x) for x in trip] if N == 9 else '...')
