import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
import itertools
p = torch.tensor(np.load(sys.argv[1]))
psi = t_psi(p).detach().numpy()
v, parts = t_rs(p); print('RS', v.item(), parts)
U = psi.reshape(8,2)*np.sqrt(2); u0,u1=U[:,0],U[:,1]
rho = (np.outer(u0,u0.conj())+np.outer(u1,u1.conj()))/2
def P3(a,b,c): return np.kron(np.kron(PA[a],PA[b]),PA[c])
T3 = sum(np.real(np.trace(rho@P3(a,b,c)))**2 for a in range(1,4) for b in range(1,4) for c in range(1,4))
print('|T_ABC|^2', T3, ' 3 - sum tau', 3-sum(x[0] for x in parts))
for j in range(3):
    R=Rmat(psi,j); print('site',j,'a',np.round(R[1:,0],4)); print(np.round(R[1:,1:],4))
np.set_printoptions(precision=4, suppress=True)
print(np.round(U,4))
