import sys; sys.path.insert(0,'.')
from gslib import *
import itertools
f=sys.argv[1]; n=int(sys.argv[2])
C=torch.tensor(np.load(f)); C=C/C.norm()
U,S,Vh=torch.linalg.svd(C); print('sv',S[:3].numpy())
Y=U[:,:2]*S[:2]; Z=Vh[:2].conj().T
# local supports
T=C.reshape([3]*(2*n))
for i in range(n):
    Yi=sv6(Y,n,i).reshape(2,3,-1); rho=torch.einsum('kad,kbd->ab',Yi,Yi.conj()); 
    Zi=sv6(Z,n,i).reshape(2,3,-1); sig=torch.einsum('kad,kbd->ab',Zi,Zi.conj())
    print('site',i,'ran local eig',np.round(torch.linalg.eigvalsh(rho).numpy(),5),'coran',np.round(torch.linalg.eigvalsh(sig).numpy(),5))
print('R/mu',R(C,n).item()/mu(n))
# site permutation invariance (of |C| up to LU?) -- compare spectra of single-site reduced and two-site
for J in itertools.combinations(range(n),2):
    perm=list(J)+[k for k in range(n) if k not in J]
    TT=T.permute(perm+[n+k for k in perm]).reshape(9,3**(n-2),9,3**(n-2))
    rho=torch.einsum('aibi->ab',TT)
    print('pair',J,'|Tr_rest C| sv',np.round(torch.linalg.svdvals(rho).numpy()[:5],4))
