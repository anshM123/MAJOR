"""Hessian of F at n=2 tight points restricted to V: dimension of the (local) tight set."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from lin import to_magic
M = Mag(2); D = 4
# real basis of V in magic basis
Bs = []
for a in range(D):
  for b in range(a+1, D):
    for c in range(D):
      for d in range(c+1, D):
        for ph in (1, 1j):
          Y = np.zeros((D,)*4, complex); Y[a,b,c,d]=ph; Y[b,a,c,d]=-ph; Y[a,b,d,c]=-ph; Y[b,a,d,c]=ph
          Psi = Y.transpose(0,2,1,3).reshape(16,16); Bs.append(M.Mg.numpy().T @ Psi @ M.Mg.numpy())
Bs = torch.tensor(np.array(Bs)); print('dim V (real):', len(Bs))
pts = np.load('../agentG3Q/n2_tight.npy')
for Psi in pts:
    T0 = torch.tensor(to_magic(Psi, 2))
    f = lambda th: M.F(T0 + torch.einsum('i,ijk->jk', th.to(torch.complex128), Bs))
    th0 = torch.zeros(len(Bs))
    H = torch.autograd.functional.hessian(f, th0).numpy(); g = torch.autograd.functional.jacobian(f, th0).numpy()
    ev = np.linalg.eigvalsh((H+H.T)/2)
    print('F0=%.1e |grad|=%.1e  Hessian eigs: min %.2e, #(|ev|<1e-6)=%d, #(<1e-4)=%d, smallest pos %s' % (f(th0).item(), np.linalg.norm(g), ev.min(), np.sum(np.abs(ev)<1e-6), np.sum(np.abs(ev)<1e-4), np.round(ev[ev>1e-4][:5],4)))
# tangent test at the first tight point: move along Hessian-null directions and re-minimise
from scipy.optimize import minimize
Psi = pts[0]; T0 = torch.tensor(to_magic(Psi, 2))
f = lambda th: M.F(T0 + torch.einsum('i,ijk->jk', th.to(torch.complex128), Bs))
H = torch.autograd.functional.hessian(f, torch.zeros(len(Bs))).numpy(); ev, U = np.linalg.eigh((H+H.T)/2)
null = U[:, np.abs(ev) < 1e-6]; rng = np.random.default_rng(0)
def fg(x):
    th = torch.tensor(x, requires_grad=True); T = T0 + torch.einsum('i,ijk->jk', th.to(torch.complex128), Bs)
    v = M.F(T)/torch.linalg.matrix_norm(T, ord=2); v.backward(); return v.item(), th.grad.numpy()
for k in range(4):
    d = null @ rng.standard_normal(null.shape[1]); d /= np.linalg.norm(d)
    for s in (0.05, 0.2):
        th = s*d; F1 = fg(th)[0]
        r = minimize(fg, th, jac=True, method='L-BFGS-B', options={'maxiter':3000, 'ftol':1e-16, 'gtol':1e-12})
        print('s=%.2f F before %.2e, after %.2e, moved %.2e (ratio to s %.3f)' % (s, F1, r.fun, np.linalg.norm(r.x-th), np.linalg.norm(r.x-th)/s))
