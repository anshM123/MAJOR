"""GHZ3+ contractions: C_U = a|00><00| + b|11><11|. tau_G=|a+b|^2/(|a|^2+|b|^2); b_U=1-0.4 tau_G (both sites).
R_2 = 1 - s(b1+b2) - s^2 tau  (exact, n=2). With b1,b2<=b and tau<=2:  E2 >= max(1, -1+8 tau_G/3)  (max/mean versions).
True R_U/mu2 = 5/3 + 4 tau_G/3.  Need <E2>_w >= 4/3 for target at GHZ3."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np
from sti import haar_pairs
rng=np.random.default_rng(0); S=[];Wt=[];T=[];D=[]
for _ in range(20):
    x,y=haar_pairs(100000,rng); a=x[:,0].conj()*y[:,0]; b=x[:,1].conj()*y[:,1]
    A=abs(a)**2;B=abs(b)**2;N=A+B; Wt.append(N); T.append(abs(a+b)**2/N); D.append(1-np.maximum(A,B)/(2*N))
Wt=np.concatenate(Wt);T=np.concatenate(T);D=np.concatenate(D)
m=lambda f: (Wt*f).sum()/Wt.sum()
print('<tau_G>_w',m(T),' <R/mu2>_w',m(5/3+4*T/3))
print('<max(1,-1+8tau/3)>_w',m(np.maximum(1,-1+8*T/3)),' need 4/3=1.3333')
print('LB/mu3 with this lower envelope:',10/9*m(np.maximum(1,-1+8*T/3))-13/27)
