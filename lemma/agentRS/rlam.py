import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
import itertools
rng=np.random.default_rng(4)
for t in range(3):
    U=rand_frame(rng); psi=psi_of(*U); j=0
    P=Pj(U,U,j); Ph=(P+P.conj().T)/2; w,Q=np.linalg.eigh(Ph); sq=Q@np.diag(np.sqrt(np.clip(w,0,None)))@Q.conj().T
    R=sq@Jyy@Ph.conj()@Jyy@sq; r=np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R+R.conj().T)/2),0,None)))[::-1]
    l=wootters_lams(rho_jL(psi,j))
    cands=sorted([abs(sum(s*x for s,x in zip(sg,l)))**2 for sg in itertools.product([1,-1],repeat=4) if sg[0]==1],reverse=True)
    print('r',np.round(r,5),' eigP',np.round(np.sort(w)[::-1],5)); print('  (±l)^2 combos',np.round(cands,5), ' sum l^2',round((l**2).sum(),5))
