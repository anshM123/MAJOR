"""Facially reduced dual at n = 4 via cvxpy: maximise the common min-eigenvalue t of the Z_k."""
import numpy as np, pickle, cvxpy as cp
import exact4_cert as E
Zv = [cp.Variable((b['f'], b['f']), symmetric=True) for b in E.blocks]
kappa = cp.Variable(nonneg=True); t = cp.Variable()
import scipy.linalg as sl
# independent equality rows
rowsM = []
for o in E.eq_orbs:
    r = np.concatenate([ (b['C'][:, :, o]).ravel() for b in E.blocks] + [[1.0 if o == E.R.norm_orb else 0.0]])
    rowsM.append(r)
rowsM = np.array(rowsM)
_, Rr, piv = sl.qr(rowsM.T, pivoting=True)
rank = int((np.abs(np.diag(Rr)) > 1e-9 * np.abs(Rr[0, 0])).sum())
indep = sorted(piv[:rank])
print('independent equality rows:', rank, 'of', len(E.eq_orbs))
cons = []
for ii, o in enumerate(E.eq_orbs):
    if ii not in indep: continue
    expr = sum(cp.sum(cp.multiply(b['C'][:, :, o], Z)) for b, Z in zip(E.blocks, Zv))
    if o == E.R.norm_orb: expr = expr + kappa
    cons.append(expr == E.R.obj[o])
cons += [Z - t * np.eye(Z.shape[0]) >> 0 for Z in Zv] + [t <= 1]
for solver in ['CLARABEL', 'SCS']:
    print('trying', solver)
    prob = cp.Problem(cp.Maximize(t), cons)
    try:
        prob.solve(solver=solver, **({'eps': 1e-9, 'max_iters': 200000} if solver == 'SCS' else {}))
    except Exception as ex:
        print(solver, 'fail', ex); continue
    print(solver, prob.status, 't =', t.value, 'kappa =', kappa.value)
    if t.value is not None:
        pickle.dump(dict(Zs=[Z.value for Z in Zv], kappa=kappa.value, t=t.value), open('exact4_reduced.pkl', 'wb'))
        break
