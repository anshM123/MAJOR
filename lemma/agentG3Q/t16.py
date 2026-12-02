import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
x = np.load('gen_best.npy'); p = torch.tensor(x)
Y = torch.complex(p[:4096], p[4096:]).reshape(8,8,8,8)
Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
M = Y.reshape(64,64)   # [(h1,h2),(h1',h2')]  -> as map Lambda^2 Hv -> Lambda^2 Hu
sv = torch.linalg.svdvals(M).numpy(); print('Plucker-matrix singular values (normalised):', np.round(sv[:8]/sv[0], 4))
B = basis(3); Psi = M.reshape(8,8,8,8).permute(0,2,1,3).reshape(64,64); Psi = Psi/torch.linalg.matrix_norm(Psi, ord=2)
print('F =', F(Psi, B, 3).item())
# omega_U factor: top left singular vector as 8x8 antisym; its singular values
Uu, S_, Vh = torch.linalg.svd(M); wU = Uu[:,0].reshape(8,8); print('sv of omega_U factor', np.round(torch.linalg.svdvals(wU).numpy(),3))
for S in subsets(3):
    sv_ = torch.linalg.svdvals(B[S].T @ Psi @ B[S]).numpy()
    print(S, 'val', round(2**len(S)*(sv_.sum()-2*sv_[0]),5), 'sv', np.round(sv_[:5],4))
