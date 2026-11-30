# sanity check of Lemma O / qubit corollary: x1,y2 in (x)_i S_i (random 2-dim S_i), x2,y1 arbitrary unit (no orthogonality,
# no slice): |gamma| = |<B(x1,y2),B(x2,y1)>| <= ||B(x1,y2)|| <= 1.  Also random product-output check.
import torch
from g1lib import CD
from cplib import Kten
torch.manual_seed(0); worst=0; worst2=0
for n in [2,3,4]:
    for t in range(200):
        S=[torch.linalg.qr(torch.randn(3,2,dtype=CD))[0] for i in range(n)]
        U=S[0]
        for i in range(1,n): U=torch.kron(U,S[i])          # 3^n x 2^n isometry onto (x)S_i
        x1=U@torch.randn(2**n,dtype=CD); y2=U@torch.randn(2**n,dtype=CD); x1/=x1.norm(); y2/=y2.norm()
        x2=torch.randn(3**n,dtype=CD); y1=torch.randn(3**n,dtype=CD); x2/=x2.norm(); y1/=y1.norm()
        K=Kten(torch.stack([x1,x2],1),torch.stack([y1,y2],1),n)
        g=torch.vdot(K[:,0,1],K[:,1,0]).abs().item(); worst=max(worst,g); worst2=max(worst2,K[:,0,1].norm().item())
print('max |gamma| over random qubit-type x1,y2 (n=2..4): %.4f ; max ||B(x1,y2)|| %.4f'%(worst,worst2))
