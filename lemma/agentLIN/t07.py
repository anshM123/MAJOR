import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
import torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
n=2; D=4
def mk(p):
    Y = torch.complex(p[:D**4], p[D**4:]).reshape(D,D,D,D)
    Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
    return Y.permute(0,2,1,3).reshape(D*D,D*D)
def fg(x):
    p = torch.tensor(x, requires_grad=True); sv = torch.linalg.svdvals(mk(p)); v = sv.sum()/sv[0]; v.backward()
    return v.item(), p.grad.numpy()
rng=np.random.default_rng(0)
for st in range(4):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B'); print('min ||Psi||_1/||Psi|| on V, n=2:', r.fun)
