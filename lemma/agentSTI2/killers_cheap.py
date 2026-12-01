"""Cheap bounds for the strongest (d,beta) induction at n=3 on the killers (no witness search).
Rigorous lower bounds on the true n=2 envelope (from R2 = 1 - s(b1+b2) - s^2 tau, tau<=2, and R2>=mu2):
   max-mode : E2 >= max(1, (0.68 - 0.8 b_max)/mu2)
   mean-mode: E2 >= max(1, (0.68 - 0.8 b_mean)/mu2)
   min-mode : E2 >= 1
LB_i/mu3 = R3/mu3 - (40/3) E[(R2/mu2 - E2) w_U]  (identity 12, exact; Haar mean by MC)."""
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/user/MAJOR/lemma/agentSTI')
import numpy as np, sti
from lib2 import quants, MU2, MU3
from ov2 import overlap_batch
from killers import families
K=int(sys.argv[1]) if len(sys.argv)>1 else 2000
F=families(); rng=np.random.default_rng(11); xs,ys=sti.haar_pairs(K,rng)
for name,C in F.items():
    C=C/np.sqrt(sti.nrm2(C)); R3=sti.Rn(C)/sti.mu(3); d2C=sti.dist2(C,restarts=20)[0]
    print('%s: R3/mu3=%.4f d2=%.4f'%(name,R3,d2C))
    for i in range(3):
        CU=sti.contract_batch(C,i,xs,ys).reshape(K,9,9); w=np.einsum('kij,kij->k',CU.conj(),CU).real
        Q=[quants(c/np.sqrt(max(ww,1e-300))) for c,ww in zip(CU,w)]
        b1=np.array([q['b1'] for q in Q]);b2=np.array([q['b2'] for q in Q]);R=np.array([q['R'] for q in Q])/MU2
        bmax=np.maximum(b1,b2);bmean=(b1+b2)/2
        T=sti.ptrace(C,i); beta=sti.q(T)/15/MU3; p=sti.nrm2(T)
        out=[]
        for lab,E in [('Phi=R',R),('max',np.maximum(1,(0.68-0.8*bmax)/MU2)),('mean',np.maximum(1,(0.68-0.8*bmean)/MU2)),('Phi=1',np.ones(K))]:
            LB=R3-(40/3)*np.mean((R-E)*w); out.append('%s %.4f'%(lab,LB))
        print('   site %d p=%.3f beta_i=%.4f | '%(i,p,beta)+' | '.join(out))
