import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
n=2; B = basis(n); pts = np.load('n2_tight.npy'); rng = np.random.default_rng(0)
def projV(Y, D=4):
    Y = Y - Y.transpose(1,0,2,3); Y = Y - Y.transpose(0,1,3,2)
    return Y.transpose(0,2,1,3).reshape(D*D, D*D)
for Psi in pts:
    P0 = torch.tensor(Psi); vals = []
    for k in range(200):
        d = projV(rng.standard_normal((4,4,4,4)) + 1j*rng.standard_normal((4,4,4,4))); d /= np.linalg.norm(d)
        f1 = F(P0 + 1e-3*torch.tensor(d), B, n).item(); f2 = F(P0 + 1e-4*torch.tensor(d), B, n).item()
        vals.append((f1, f2))
    v = np.array(vals); print('F at t=1e-3: min %.2e median %.2e max %.2e | ratio F(1e-3)/F(1e-4) median %.1f' % (v[:,0].min(), np.median(v[:,0]), v[:,0].max(), np.median(v[:,0]/np.maximum(v[:,1],1e-30))))
