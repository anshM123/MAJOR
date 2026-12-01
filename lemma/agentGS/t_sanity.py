import sys, time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentGS')
from gslib import *
rng=np.random.default_rng(0)
for n in (2,3,4):
    Y,Z=rand_YZ(n,rng); t=time.time()
    rm,rb,Rn,gs,lams,args=gsci_eval(Y,Z,n,rng=rng)
    A,B=args[0]; X=piece(Y,Z,n,0,torch.tensor(A),torch.tensor(B))
    print(n,'rand: ratio_min %.5f best %.5f R/mu %.4f'%(rm,rb,Rn/mu(n)),'g/mu',np.array(gs)/mu(n-1),'lam/mu',np.array(lams)/mu(n-1),'check',R(X,n-1).item()/mu(n-1),'t=%.2f'%(time.time()-t))
    Y,Z=Mn_point(n,g=0,rng=rng)
    rm,rb,Rn,gs,lams,args=gsci_eval(Y,Z,n,rng=rng)
    print(n,'Mn: ratio_min %.5f best %.5f R/mu %.4f'%(rm,rb,Rn/mu(n)),'g/mu',np.array(gs)/mu(n-1))
C=torch.tensor(np.load('/home/user/MAJOR/lemma/agentREM/worst_gsci_n3_s5.npy')); Y,Z=rank2_factors(C)
rm,rb,Rn,gs,lams,args=gsci_eval(Y,Z,3,rng=rng); print('REM worst gsci n3', rm, rb, np.array(gs)/mu(2))
