"""n=2: which structure matters? Minimise F over enlarged families:
 (a) T = I(x)A + B(x)I + W, W in span{antisym(x)antisym} (all 36), Tr A + Tr B = 0
 (b) as V but plus gamma*I (drop trace constraint)
 (c) V plus omega+(x)omega+ only."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from scipy.optimize import minimize
M = Mag(2); rng = np.random.default_rng(0); mode = sys.argv[1]
I4 = torch.eye(4, dtype=torch.complex128)
def build(p):
    c = lambda a: torch.complex(a[:len(a)//2], a[len(a)//2:])
    A = c(p[:32]).reshape(4,4); A = A + A.T; B = c(p[32:64]).reshape(4,4); B = B + B.T
    t = (torch.trace(A) + torch.trace(B))/8; A = A - t*I4; B = B - t*I4
    W1 = c(p[64:96]).reshape(4,4); W1 = W1 - W1.T; W2 = c(p[96:128]).reshape(4,4); W2 = W2 - W2.T
    W3 = c(p[128:160]).reshape(4,4); W3 = W3 - W3.T; W4 = c(p[160:192]).reshape(4,4); W4 = W4 - W4.T
    T = torch.kron(I4, A) + torch.kron(B, I4) + torch.kron(W1, W2) + torch.kron(W2, W1) + torch.kron(W3, W4) + torch.kron(W4, W3)
    T = (T + T.T)/2
    if mode == 'b': T = T + c(p[192:194])[0]*torch.eye(16, dtype=torch.complex128)
    if mode == 'V': T = M.projT(T)
    if mode == 'c':
        Tv = M.projT(T); R = T - Tv          # kernel part
        T = Tv + p[194]*R
    return T
def fg(x):
    p = torch.tensor(x, requires_grad=True); T = build(p); v = M.F(T)/torch.linalg.matrix_norm(T, ord=2); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
best = 9
for st in range(6):
    x = rng.standard_normal(195); 
    for k in range(5):
        r = minimize(fg, x, jac=True, method='L-BFGS-B', options={'maxiter':3000}); x = r.x
    best = min(best, r.fun)
print(mode, 'min F/||T|| =', best)
