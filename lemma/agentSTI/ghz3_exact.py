"""GHZ3+ step ratio in closed form (only the Haar mean of phi(d_U^2) is Monte Carlo, 4e6 samples).
C_U = a|00><00| + b|11><11|, a = conj(x0) y0, b = conj(x1) y1;  d_U^2 = 1 - max(|a|^2,|b|^2)/(2(|a|^2+|b|^2)) (proved).
ratio = [(10/9)(1 + c <phi>_w) - 13/27] / (1 + c phi(3/4))."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np
from sti import PHIS, CS, haar_pairs
rng=np.random.default_rng(0); acc={k:[] for k in PHIS}; W=[]
for _ in range(40):
    x,y=haar_pairs(100000,rng); a=x[:,0].conj()*y[:,0]; b=x[:,1].conj()*y[:,1]
    A=abs(a)**2;B=abs(b)**2;N=A+B; d2=1-np.maximum(A,B)/(2*N); W.append(N)
    for k,f in PHIS.items(): acc[k].append(N*f(d2))
W=np.concatenate(W); print('8E|C_U|^2/|C|^2 =',8*W.mean()/2,'(exact 2/3)')
for k,f in PHIS.items():
    v=np.concatenate(acc[k]); m=v.mean()/W.mean(); se=v.std()/np.sqrt(len(v))/W.mean()
    print('%-12s <phi>_w = %.5f +- %.5f | '%(k,m,se)+' '.join('c=%.3f: %.4f'%(c,((10/9)*(1+c*m)-13/27)/(1+c*f(0.75))) for c in CS)
          +' | c->inf: %.4f'%((10/9)*m/f(0.75)))
