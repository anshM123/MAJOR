import numpy as np, time, itertools
from math import prod
import rep4, fastblocks4 as F
from site4 import GT, NM, POSMAP, act
from orbits4 import multisets
d=np.load('orb4_n4.npz'); inv=d['inv']
_, first = np.unique(inv, return_index=True)
M = multisets(4)
reps = M[first[:50]].astype(np.int64)
b='zzzb'; RG=F.rgroup(b); GTR=GT[RG]; w=(NM**np.arange(4)[::-1]).astype(np.int64)
pm=POSMAP[b]; inv_slot=np.array([act([pm.index(s) for s in range(8)], dd) for dd in range(NM)])
t=time.time()
terms=[]
for o in range(50):
    O=F.orbit_tuples(reps[o]); codes=None
    for g in range(GTR.shape[0]):
        c=GTR[g][O]@w; codes=c if codes is None else np.minimum(codes,c)
    u,idx,cnt=np.unique(codes,return_index=True,return_counts=True); terms.append((inv_slot[O[idx]],cnt.astype(float)))
print('terms/orbit', np.mean([len(t[1]) for t in terms]), (time.time()-t)/50,'s per orbit')
lam=(2,2,2,2); ms=[6]*4
V=rep4.rep_sym_basis(b,lam); gts=rep4.gt_blocks(V,ms,lam)
sel=[np.array([rep4.ROWID[(j,k,i)] for k in range(rep4.MULT[j]) for i in range(rep4.MULT[j])]) for j in lam]
t=time.time()
for o in range(10):
    D,cnt=terms[o]; T=len(cnt)
    Xs=[F.CMP[sel[s]][:,D[:,s]].T.reshape(T,ms[s],ms[s]).transpose(0,2,1) for s in range(4)]
    def kr(lst):
        A=np.ones((T,1,1))
        for X in lst:
            A=np.einsum('tab,tcd->tacbd',A,X).reshape(T,A.shape[1]*X.shape[1],A.shape[2]*X.shape[2])
        return A
    A=kr(Xs[:2]); B=kr(Xs[2:])
    Mm=(A.reshape(T,-1).T*cnt)@B.reshape(T,-1)
    G=Mm.reshape(36,36,36,36).transpose(0,2,1,3).reshape(1296,1296)
    for _,W in gts: Gr=W.T@G@W
print('lam 2222 per orbit', (time.time()-t)/10)
