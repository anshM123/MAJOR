"""GHZ3+: best possible d-only profile WITHOUT monotonicity: on the GHZ2(a,b) contractions use the phase-minimised
true value R_2/mu_2 = 5/3 + (4/3)(|a|-|b|)^2/N (same d, same p as the actual contraction)."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np
from sti import haar_pairs
rng=np.random.default_rng(1); num=0; den=0; tr=0
for _ in range(40):
    x,y=haar_pairs(100000,rng); a=x[:,0].conj()*y[:,0]; b=x[:,1].conj()*y[:,1]
    N=abs(a)**2+abs(b)**2; num+=np.sum((abs(a)-abs(b))**2); den+=np.sum(N); tr+=np.sum(abs(a+b)**2)
m=num/den; print('<(|a|-|b|)^2/N>_w =',m,' <|a+b|^2/N>_w =',tr/den)
F=5/3+4/3*m; print('best phase-blind contraction credit <F>_w =',F,'; actual <R_2/mu_2>_w =',5/3+4/3*tr/den)
print('LB(GHZ3)/mu_3 <=',10/9*F-13/27,'  (needs >= F_3(GHZ3) >= 1; actual R_3/mu_3 = 19/9 = 2.111)')
