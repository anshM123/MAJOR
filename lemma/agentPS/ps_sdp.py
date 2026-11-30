"""The pure-state-decomposition relaxation of RI_N, solved as an SDP WITHOUT any symmetry reduction.
Variables: C_j (j = 2..N), real symmetric 4x4 Gram tensors (see ps_core), C_0 = e0 e0^T, C_1 = 0 (strong balance).
Constraints (all valid for real strongly balanced rank-two projectors, checked in check_identities.py):
  (G)  Gram/Choi PSD:  C_j >= 0 (this contains every Cauchy-Schwarz between the cross terms <a|E|a>, <b|E|b>, <a|E|b>),
       real structure: C_j[y, 0/x/z] = 0;
  (M)  operator MacWilliams  T_m SWAP = 3^{-N} sum_j K_mj T_j  (4x4 complex; contains Pi's MacWilliams, the pure-state
       MacWilliams A^psi = 3^{-N} K A^psi for every psi in the range, and sum_j C_j = (3^N/2) I);
  (S)  operator shadow  sum_j Ks_mj T_j >= 0  (contains Pi's shadow and the pure-state shadow of every psi);
  (P)  explicit pure-state LP at sampled psi = cos(th) a + e^{i phi} sin(th) b: A^psi_j >= 0, shadow(A^psi) >= 0
       (redundant given G, S; kept as a check of the brief's formulation).
Objective: q_N = (4/3^N) sum_j (-1/2)^{N-j} A_j, A_j = C_j[0,0].
usage: python ps_sdp.py N1 N2 ...
"""
import sys
from math import comb
import numpy as np
import cvxpy as cp
from ps_core import kraw, SIG, SWAP2

# linear map vec(C) (16 real, row-major mu,nu) -> T (4x4 complex)
LT = np.array([np.kron(SIG[m], SIG[n]).reshape(-1) for m in range(4) for n in range(4)]).T   # 16 x 16 complex
LTF = np.array([(np.kron(SIG[m], SIG[n]) @ SWAP2).reshape(-1) for m in range(4) for n in range(4)]).T


def herm_real(Hc_re, Hc_im):
    return cp.bmat([[Hc_re, -Hc_im], [Hc_im, Hc_re]])


def solve(N, nth=13, verbose=False):
    K = np.array(kraw(N, 1, 8, 1, -1), dtype=float); Ks = np.array(kraw(N, 4, 2, 1, -1), dtype=float)
    sc = [comb(N, j) * 8.0 ** j / (2 * 3.0 ** N) for j in range(N + 1)]     # Haar scale of A_j
    cons = []
    C = []
    for j in range(N + 1):
        if j == 0:
            c = np.zeros((4, 4)); c[0, 0] = 1; C.append(c); continue
        if j == 1:
            C.append(np.zeros((4, 4))); continue
        P = cp.Variable((3, 3), symmetric=True); y = cp.Variable(nonneg=True)
        cons.append(P >> 0)
        # assemble 4x4 in order (0,x,y,z) from block (0,x,z) and y
        E3 = np.zeros((4, 3)); E3[0, 0] = E3[1, 1] = E3[3, 2] = 1
        ey = np.zeros((4, 1)); ey[2, 0] = 1
        C.append(sc[j] * (E3 @ P @ E3.T + y * (ey @ ey.T)))
    vecC = [cp.reshape(c, (16,), order='C') if not isinstance(c, np.ndarray) else c.reshape(-1) for c in C]
    for m in range(N + 1):
        lhs = LTF @ vecC[m]
        rhs = sum(K[m, j] / 3.0 ** N * (LT @ vecC[j]) for j in range(N + 1))
        d = (lhs - rhs) / sc[m]
        cons += [cp.real(d) == 0, cp.imag(d) == 0] if not isinstance(d, np.ndarray) else []
        Sv = sum(Ks[m, j] * (LT @ vecC[j]) for j in range(N + 1)) / (sum(abs(Ks[m, j]) * sc[j] for j in range(N + 1)))
        Sre = cp.reshape(cp.real(Sv), (4, 4), order='C'); Sim = cp.reshape(cp.imag(Sv), (4, 4), order='C')
        M8 = herm_real(Sre, Sim)
        cons.append((M8 + M8.T) / 2 >> 0)
    # explicit pure-state LP at sampled psi
    for th in np.linspace(0, np.pi, nth, endpoint=False):
        for phi in (0.0, np.pi / 2, np.pi / 4):
            x = np.array([np.cos(th), np.exp(1j * phi) * np.sin(th)])
            rho = np.outer(x, x.conj()); r = np.real([np.trace(rho @ s) for s in SIG])
            Ap = [r @ C[j] @ r for j in range(N + 1)]
            for j in range(2, N + 1):
                cons.append(Ap[j] / sc[j] >= 0)
            for m in range(N + 1):
                cons.append(sum(Ks[m, j] * Ap[j] for j in range(N + 1)) / sum(abs(Ks[m, j]) * sc[j] for j in range(N + 1)) >= 0)
    A = [C[j][0, 0] for j in range(N + 1)]
    q = sum(4.0 / 3 ** N * (-0.5) ** (N - j) * A[j] for j in range(N + 1))
    prob = cp.Problem(cp.Minimize(q), cons)
    prob.solve(solver='CLARABEL', verbose=verbose)
    Av = np.array([float(cp.Constant(a).value) if not isinstance(a, np.ndarray) else a for a in A], dtype=float) \
        if False else np.array([a.value if hasattr(a, 'value') and not isinstance(a, (float, np.floating)) else a for a in A], dtype=float)
    return prob.value, prob.status, Av


if __name__ == '__main__':
    lp_ref = {3: 1.5, 4: 11 / 12, 5: 5 / 8, 6: 9 / 16, 7: 1239 / 5344, 8: 6487 / 45408, 9: -5515759 / 22425216,
              10: -0.3350, 11: -517138239035 / 808613908992}
    for N in [int(x) for x in sys.argv[1:]]:
        v, st, A = solve(N)
        print(f'N={N}: PS-SDP min q_N = {v:+.8f} [{st}]   LP+shadow = {lp_ref.get(N, float("nan")):+.8f}', flush=True)
        print('   A =', ' '.join(f'{a:.5g}' for a in A), flush=True)
