import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np
from ptlib import *
fn=sys.argv[1]; n=int(sys.argv[2]); d=int(sys.argv[3]); D=d**n
p=np.load(fn); z=p[:4*D]+1j*p[4*D:]; X=z[:2*D].reshape(D,2); Y=z[2*D:].reshape(D,2)
C=X@Y.conj().T; C/=np.linalg.norm(C)
U,W=fromC(C,n,d)
I=info(U,W,n,d); print('slack',I['slack'],'q',I['q'],'A',I['A'],'T',I['T']); print('K/muN=\n',np.round(I['K'],3))
# local reduced ranks of range and corange
for nm,V in [('U',U),('W',W)]:
    P=V@V.conj().T
    for j in range(n):
        T=P.reshape([d]*(2*n)); idx=list(range(n)); 
        # reduced on site j
        M=np.moveaxis(np.moveaxis(T,j,0),n+j,n).reshape(d,d**(n-1),d,d**(n-1))
        rho=np.einsum('aibi->ab',M); print(nm,j,np.round(np.linalg.eigvalsh(rho),4))
# is C close to Hermitian / PSD up to phase?
print('||C-C^dag||',np.linalg.norm(C-C.conj().T),' ||C+C^dag||',np.linalg.norm(C+C.conj().T))
print('Tr C',np.trace(C), ' overlap ran/corange sv', np.linalg.svd(U.conj().T@(W/np.linalg.norm(W,axis=0)),compute_uv=False))
