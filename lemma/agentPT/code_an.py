import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from ptlib import *
fn=sys.argv[1]; n=int(sys.argv[2]); d=2; D=d**n
p=np.load(fn); z=p[:4*D]+1j*p[4*D:]; X=z[:2*D].reshape(D,2); Y=z[2*D:].reshape(D,2)
C=X@Y.conj().T; C/=np.linalg.norm(C); U,W=fromC(C,n,d); Wp=W/np.linalg.norm(W,axis=0)
print('sv of C',np.linalg.svd(C,compute_uv=False)[:3])
print('overlap sv U^dag Wp',np.linalg.svd(U.conj().T@Wp,compute_uv=False))
def marg(P,S):
    T=P.reshape([d]*(2*n)); keep=list(S); tr=[i for i in range(n) if i not in S]
    # trace out tr
    letters='abcdefghijklmnop'; L1=list(letters[:n]); L2=list(letters[n:2*n])
    for i in tr: L2[i]=L1[i]
    out=''.join(L1[i] for i in keep)+''.join(L2[i] for i in keep)
    return np.einsum(''.join(L1)+''.join(L2)+'->'+out,T).reshape(d**len(keep),d**len(keep))
for nm,V in [('U',U),('Wp',Wp)]:
    P=V@V.conj().T/2
    for k in [1,2,3]:
        dev=max(np.abs(marg(P,S)-np.eye(d**k)/d**k).max() for S in itertools.combinations(range(n),k))
        print(nm,'max dev of',k,'-site marginals from maximally mixed:',dev)
# Pauli expectation structure of the projectors
paulis=[np.eye(2),sig[0],sig[1],sig[2]]
P=U@U.conj().T
big=[]
for idx in itertools.product(range(4),repeat=n):
    O=np.ones((1,1))
    for i in idx: O=np.kron(O,paulis[i])
    v=np.trace(O@P).real/2
    if abs(v)>0.05: big.append((''.join('IXYZ'[i] for i in idx),round(v,3)))
print('U projector Pauli components >0.05:',len(big),big[:40])
