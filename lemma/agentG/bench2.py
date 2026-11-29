import numpy as np, time, itertools
from math import prod
import rep4, fastblocks4 as F
from site4 import GT, NM, POSMAP, act
from orbits4 import multisets
d=np.load('orb4_n4.npz'); inv=d['inv']
_, first = np.unique(inv, return_index=True)
M = multisets(4)
sel_o = np.random.default_rng(0).choice(len(first), 8, replace=False)
reps = M[first[sel_o]].astype(np.int64)
b='zzzb'; RG=F.rgroup(b); GTR=GT[RG]; w=(NM**np.arange(4)[::-1]).astype(np.int64)
pm=POSMAP[b]; inv_slot=np.array([act([pm.index(s) for s in range(8)], dd) for dd in range(NM)])
terms=[]
for o in range(len(reps)):
    O=F.orbit_tuples(reps[o]); codes=None
    for g in range(GTR.shape[0]):
        c=GTR[g][O]@w; codes=c if codes is None else np.minimum(codes,c)
    u,idx,cnt=np.unique(codes,return_index=True,return_counts=True); terms.append((inv_slot[O[idx]],cnt.astype(float)))
print('terms/orbit', [len(t[1]) for t in terms])
lams=list(itertools.combinations_with_replacement(rep4.JO,4))[0::3]
tot=0
for lam in lams:
    ms=[rep4.MULT[j] for j in lam]
    V=rep4.rep_sym_basis(b,lam)
    if V.shape[1]==0: continue
    gts=rep4.gt_blocks(V,ms,lam)
    sel=[np.array([rep4.ROWID[(j,k,i)] for k in range(rep4.MULT[j]) for i in range(rep4.MULT[j])]) for j in lam]
    mA,mB=prod(ms[:2]),prod(ms[2:])
    t=time.time()
    for o in range(len(reps)):
        D,cnt=terms[o]; T=len(cnt)
        Xs=[F.CMP[sel[s]][:,D[:,s]].T.reshape(T,ms[s],ms[s]).transpose(0,2,1) for s in range(4)]
        def kr(lst):
            A=np.ones((T,1,1))
            for X in lst:
                A=np.einsum('tab,tcd->tacbd',A,X).reshape(T,A.shape[1]*X.shape[1],A.shape[2]*X.shape[2])
            return A
        A=kr(Xs[:2]); B=kr(Xs[2:])
        Mm=(A.reshape(T,-1).T*cnt)@B.reshape(T,-1)
        G=Mm.reshape(mA,mA,mB,mB).transpose(0,2,1,3).reshape(mA*mB,mA*mB)
        for _,W in gts: Gr=W.T@G@W
    dt=(time.time()-t)/len(reps); tot+=dt
print('per orbit (part of 23-24 lams):', tot, ' -> est part time', tot*6011/60,'min')
