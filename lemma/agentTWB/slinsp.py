import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, sl, twb
m, d, t = int(sys.argv[1]), int(sys.argv[2]), float(eval(sys.argv[3]))
g, x = sl.run(m, d, t, 9, 1)
D = d ** m; z = (x[:2 * D] + 1j * x[2 * D:]).reshape(2, D)
X = z[0] / np.linalg.norm(z[0]); Y = z[1] / np.linalg.norm(z[1])
for nm, v in [('phi', X), ('chi', Y)]:
    sv = np.linalg.svd(v.reshape(d, -1), compute_uv=False)
    print(nm, 'Schmidt(site0|rest)', np.round(sv, 4), ' |<phi|chi>| =', round(abs(np.vdot(X, Y)), 4))
e, B, sX, sY = sl.parts(torch.tensor(X.reshape((d,) * m)), torch.tensor(Y.reshape((d,) * m)), m, t)
print('e', e.item(), 'B', B.item(), 's', {E: round(v.item(), 4) for E, v in sX.items()}, "s'", {E: round(v.item(), 4) for E, v in sY.items()})
