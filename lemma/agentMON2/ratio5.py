import sys; sys.path.insert(0,'.')
import numpy as np, torch
from advgs import patterns
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
n,d=int(sys.argv[1]),int(sys.argv[2]); num=eval(sys.argv[3]); den=eval(sys.argv[4])  # index lists
rng=np.random.default_rng(1); D=d**n; best=0
for s in range(int(sys.argv[5]) if len(sys.argv)>5 else 16):
    x0=rng.standard_normal(4*D)
    def f(x):
        xt=torch.tensor(x,requires_grad=True); V=torch.complex(xt[:2*D],xt[2*D:]).reshape(D,2)
        P=patterns(V,n,d); val=-(sum(P[i] for i in num))/(sum(P[i]*c for i,c in den)+1e-12); val.backward(); return val.item(),xt.grad.numpy()
    r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':4000}); best=max(best,-r.fun)
print(f'n={n} d={d} max sum P{num} / sum c P {den} = {best:.6f}')
