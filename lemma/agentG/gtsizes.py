import itertools, sys
from rep4 import JO, MULT, rep_sym_basis, gt_blocks
n=int(sys.argv[1])
for b in ['zzzz','zzzb','zzbb']:
    tot=0; mx=0; nb=0; tot_nored=0
    for lam in itertools.combinations_with_replacement(JO, n):
        ms=[MULT[j] for j in lam]
        V=rep_sym_basis(b, lam)
        if V.shape[1]==0: continue
        tot_nored += V.shape[1]*(V.shape[1]+1)//2
        for sh,W in gt_blocks(V, ms, lam):
            r=W.shape[1]; tot+=r*(r+1)//2; mx=max(mx,r); nb+=1
    print(n,b,'blocks',nb,'max',mx,'svec',tot,'(unreduced',tot_nored,')',flush=True)
