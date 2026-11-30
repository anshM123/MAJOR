"""Print the exact extremal LP enumerators (A, B, shadow) and the exact dual multipliers at N = 9, 11, 13."""
from flint import fmpq
import lpasy as L
for N in (9, 11, 13):
    f, ev = L.run(N)
    val, A, names, ok, dok, duals = ev
    B = L.Bvec(N, A)
    Ks = L.kraw(N, 4, 2, 1, -1)
    S = [sum(Ks[m][j] * A[j] for j in range(N + 1)) for m in range(N + 1)]
    print(f'=== N = {N}: q_LP = {val} = {float(val):.9f}  (primal exact feasible: {ok}, dual feasible: {dok})')
    print('A =', [str(x) for x in A])
    print('B =', [str(x) for x in B])
    print('zero A_j at j =', [j for j in range(N + 1) if A[j] == 0], '; B_j = A_j at j =',
          [j for j in range(N + 1) if B[j] == A[j]], '; zero shadow S_m at m =', [m for m in range(N + 1) if S[m] == 0])
    print('dual multipliers (q = sum y_k * row_k on the active rows):')
    for k, v in duals.items():
        if v != 0:
            print(f'   {k}: {v}')
