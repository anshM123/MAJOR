"""LP relaxation test (qubits): variables A_w (Pauli weight enumerator of C, TrC=1).
constraints: A>=0, B>=0 (MacWilliams), P>=0 (shadow = pattern law), odd mass <= 1/4, optional purity-ratio (rank 2).
objective: T1 or T2 functional sum_k c(k) P_k."""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
import numpy as np
from math import comb
from scipy.optimize import linprog
from shd import c_T1, c_T2
def mats(n):
    MP = np.zeros((n + 1, n + 1)); MB = np.zeros((n + 1, n + 1)); MG = np.zeros((n + 1, n + 1))
    for w in range(n + 1):
        for k in range(n + 1):
            MP[k, w] = 4.0 ** -n * sum(comb(w, i) * (-1) ** i * comb(n - w, k - i) * 3 ** (n - w - k + i) for i in range(0, min(w, k) + 1) if k - i <= n - w)
            MB[k, w] = 2.0 ** -n * sum(comb(w, i) * (-1) ** i * comb(n - w, k - i) * 3 ** (k - i) for i in range(0, min(w, k) + 1) if k - i <= n - w)
        for r in range(n + 1):   # G_r = sum_{|R|=r} Tr C_R^2 = sum_w A_w C(n-w, r-w) 2^-r
            MG[r, w] = comb(n - w, r - w) * 2.0 ** -r if r >= w else 0
    return MP, MB, MG
def run(n, which, ratio=True, t=2/3):
    MP, MB, MG = mats(n)
    c = np.array([c_T1(k, t) if which == 'T1' else c_T2(k, t) for k in range(n + 1)])
    obj = c @ MP
    A_ub, b_ub = [], []
    A_ub += list(-MB); b_ub += [0] * (n + 1)          # B >= 0
    A_ub += list(-MP); b_ub += [0] * (n + 1)          # P >= 0
    odd = np.array([k % 2 for k in range(n + 1)], float)
    A_ub.append(odd @ MP); b_ub.append(0.25)            # odd mass <= 1/4
    if ratio:
        for r in range(n + 1):                          # G_{n-r} <= 2 G_r
            A_ub.append(MG[n - r] - 2 * MG[r]); b_ub.append(0)
    A_eq = [np.eye(n + 1)[0]]; b_eq = [1]
    res = linprog(obj, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq, bounds=[(0, None)] * (n + 1))
    return res
if __name__ == "__main__":
  for which in ["T1", "T2"]:
    for ratio in [False, True]:
      out = []
      for n in range(3, 16):
          r = run(n, which, ratio)
          out.append(f'{r.fun:+.3e}' if r.status == 0 else r.message[:20])
      print(which, 'ratio' if ratio else 'noratio', ' '.join(out))
