import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
rng = np.random.default_rng(1)
for k in [2, 3]:
    m = Model(3, k, dense=True); mf = Model(3, k, dense=False)
    t = rng.uniform(0, 1, k); m.set_t(t); mf.set_t(t)
    C = rng.standard_normal((m.N, m.N)) + 1j * rng.standard_normal((m.N, m.N))
    print('k', k, 'dense vs matfree apply err', np.abs(m.apply(C) - mf.apply(C)).max())
    # adjoint check: <C, embed(Tr_J C)> = ||Tr_J C||^2
    for J in m.subs[:4]:
        Y = mf._ptrace(C, J)
        assert abs(np.vdot(C, mf._embed(Y, J)) - np.linalg.norm(Y) ** 2) < 1e-9
    # q direct formula
    qd = sum(np.prod([-t[i] for i in J]) * np.linalg.norm(mf._ptrace(C, J)) ** 2 for J in mf.subs)
    print('  q direct vs <C,MC>', qd, np.vdot(C, m.apply(C)).real)
    # gradient check
    r = 2
    x = rng.standard_normal(4 * m.N * r)
    f0, g = fg(x, m, m.N, r)
    eps = 1e-6; gn = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = eps
        gn[i] = (fg(x + e, m, m.N, r)[0] - fg(x - e, m, m.N, r)[0]) / (2 * eps)
    print('  grad fd err', np.abs(gn - g).max(), 'grad norm', np.abs(g).max())
