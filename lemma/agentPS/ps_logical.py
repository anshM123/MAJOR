"""The user's logical-information constraint (user_notes/STRONGLY_BALANCED.md item 3) in enumerator variables.
G_T[al,be] = 1/2 Tr[R_T(e_al) R_T(e_be)], R_T(u) = Tr_{T^c}[V (u.sigma) V^dag].  In the Gram-tensor variables of ps_core
(support-resolved C_S):  G_T = 2 * 3^{-|T|} sum_{S subset T} C_S[Bloch block],  so Tr G_T = 2*3^{-|T|} sum_{S<=T} (B_S - A_S).
Valid symmetric consequence (Haar-average the orthonormal frame, then average over site permutations):
   g(t1) + g(t2) + g(t3) <= 3   for t1 + t2 + t3 <= N,   g(t) = 2*3^{-t} sum_k C(t,k)/C(N,k) (B_k - A_k).
By the SO(3)/U(2) twirl (PS.md Sec. 3) this is the strongest consequence of item 3 on (A, B).
usage: python ps_logical.py N0 N1"""
import sys
sys.path.insert(0, '../agentRIasy')
from math import comb
from flint import fmpq
import lpasy as L


def g_row(N, t):
    """row r with g(t) = sum_j r_j A_j."""
    K = L.kraw(N, 1, 8, 1, -1)
    r = [fmpq(0)] * (N + 1)
    for k in range(t + 1):
        w = fmpq(2 * comb(t, k), 3 ** t * comb(N, k))
        for j in range(N + 1):
            r[j] += w * fmpq(2 * K[k][j], 3 ** N)       # B_k
        r[k] -= w                                       # -A_k
    return r


def triples(N):
    out = []
    for t1 in range(1, N + 1):
        for t2 in range(0, min(t1, N - t1) + 1):
            for t3 in range(0, min(t2, N - t1 - t2) + 1):
                out.append((t1, t2, t3))
    return out


def extra(N):
    rows = []
    G = {t: g_row(N, t) for t in range(N + 1)}
    for (t1, t2, t3) in triples(N):
        r = [-(G[t1][j] + G[t2][j] + G[t3][j]) for j in range(N + 1)]
        rows.append((r, fmpq(-3), 'ge', f'G{t1},{t2},{t3}'))
    return rows


if __name__ == '__main__':
    N0, N1 = int(sys.argv[1]), int(sys.argv[2])
    for N in range(N0, N1 + 1):
        # (a) the constraint at the plain LP optimum
        f, ev = L.run(N)
        A = ev[1]
        gv = [sum(g_row(N, t)[j] * A[j] for j in range(N + 1)) for t in range(N + 1)]
        worst = max(triples(N), key=lambda tr: sum(gv[t] for t in tr))
        print(f'N={N}: LP optimum {float(ev[0]):+.9f}; g(t) at it =', ' '.join(f'{float(x):.4f}' for x in gv))
        print(f'   max_(t1+t2+t3<=N) g1+g2+g3 = {float(sum(gv[t] for t in worst)):.6f} at {worst}  (bound 3)')
        # (b) LP + logical constraint
        out = L.run(N, extra=extra)
        if out is None:
            print('   LP + logical: failed'); continue
        f2, ev2 = out
        val, A2, names, ok, dok, duals = ev2
        print(f'   LP+shadow+logical: q = {val if N <= 11 else "..."} = {float(val):+.9f} primal_ok={ok} dual_ok={dok}')
        print('   active:', ' '.join(names), flush=True)
