import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tfos import *
p = torch.tensor(np.load(sys.argv[1]))
U, V, R, S = data(p)
np.set_printoptions(precision=4, suppress=True)
print('g exact', [gval(Pj(U, V, j)).item() for j in range(3)])
print('lb2', lb2(R, S).numpy())
D2U, X2U = comps(R); D2V, X2V = comps(S)
print('D2U', D2U.numpy(), X2U.item(), 'D2V', D2V.numpy(), X2V.item())
for j in range(3):
    print('site', j); print(R[j].numpy()); print(S[j].numpy())
