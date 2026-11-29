# Rank-1 analogue: min over rank-1 C of q/||C||^2 vs prod_i (1-t_i)
import sys, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
rng = np.random.default_rng(5)
worst = 0.0
for k in [2, 3]:
    m = Model(3, k)
    for trial in range(12):
        t = rng.uniform(0, 1, k) if trial >= 2 else (np.full(k, 0.5) if trial == 0 else np.full(k, 0.9))
        v = min_ratio(m, t, r=1, restarts=25, rng=rng)
        P = np.prod(1 - t)
        worst = max(worst, P - v)
        print(f"k={k} t={np.round(t,3)} min_rank1={v:+.10f} prod(1-t_i)={P:+.10f} diff={v-P:+.3e}")
# product states give exactly prod(1-t_i): check directly
m = Model(3, 3); t = np.array([0.2, 0.5, 0.7]); a = [rng.standard_normal(3) + 1j*rng.standard_normal(3) for _ in range(3)]
b = [rng.standard_normal(3) + 1j*rng.standard_normal(3) for _ in range(3)]
C = np.array([[1.0+0j]])
for i in range(3): C = np.kron(C, np.outer(a[i], b[i].conj()))
print('product rank-1 check: q/||C||^2 =', m.q(C) if False else None)
m.set_t(t); print('  q/||C||^2 =', np.vdot(C, m.apply(C)).real/np.vdot(C,C).real, ' prod(1-t)=', np.prod(1-t))
print('worst (prod - min) over rank-1 trials:', worst)
