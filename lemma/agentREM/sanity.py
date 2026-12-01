import sys; sys.path.insert(0,'.')
from remlib import *
import numpy as np, torch
rng=np.random.default_rng(1)
# check q against repo q_direct
sys.path.insert(0,'/home/user/anshm123/werner-npt-research/contraction-notes/code')
import werner as W
for n in [2,3]:
    Y,Z=rand_YZ(n,rng); C=from_YZ(Y,Z)
    print(n, q(C,n).item(), W.q_direct(C.numpy(),n,0.4))
# M_n value
for n in [2,3,4]:
    Y,Z=Mn_point(n,g=1,rng=rng); C=from_YZ(Y,Z)
    m,per,_=min_contraction(C,n,starts=8,rng=rng)
    print('Mn',n,R(C,n).item()/mu(n), 'min contr/mu_{n-1}',m/mu(n-1), 'per',np.round(np.array(per)/mu(n-1),4))
    print('  egs',[round(x.item(),4) for x in egs_ratios(C,n)],'nc',[round(x.item(),4) for x in noclick_ratios(C,n)])
# repo SCI counterexample at s=0.4 and 0.5
C=torch.tensor(np.load('/home/user/anshm123/werner-npt-research/contraction-notes/data/sci_counterexample_n3.npy'))
for s in [0.5,0.4]:
    m,per,_=min_contraction(C,3,s=s,starts=60,rng=rng)
    print('repoCE s',s,'R3',R(C,3,s).item(),'per',per,'ratio R3/((1-s)m)',R(C,3,s).item()/((1-s)*m), 'mu3',mu(3,s))
    print('  egs',[round(x.item(),4) for x in egs_ratios(C,3,s)],'nc',[round(x.item(),4) for x in noclick_ratios(C,3,s)])
