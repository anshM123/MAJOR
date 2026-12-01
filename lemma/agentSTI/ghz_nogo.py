"""No-go for d-only (and d,p-only) stability profiles along the GHZ chain.  Exact rationals.
y_2 = 5/3 (GHZ2- has d^2 = 3/4, R_2/mu_2 = 5/3);
y_n = (10/9) y_{n-1} - (1/3)(1 + (-2/3)^{n-1})   [GHZ_n+: p_i = 1, b_i/(15 mu_n) = (1/3)(1+(-2/3)^{n-1})]."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
from fractions import Fraction as Fr
import numpy as np
from sti import *
y=Fr(5,3)
print('n=2 y=',y)
for n in range(3,9):
    y=Fr(10,9)*y-Fr(1,3)*(1+Fr(-2,3)**(n-1))
    print('n=%d y_n=%s=%.4f'%(n,y,float(y)))
# numeric checks of the ingredients
for n in (2,3,4):
    z='0'*n; o='1'*n
    Cp=from_vecs([ket(z),ket(o)],[ket(z),ket(o)],n); Cm=from_vecs([ket(z),ket(o)],[ket(z),-ket(o)],n)
    print('n',n,'R(GHZ+)/mu',Rn(Cp)/mu(n),'formula',(0.6**n+(-0.4)**n)/mu(n),'R(GHZ-)/mu',Rn(Cm)/mu(n),'formula',(0.6**n-(-0.4)**n)/mu(n))
    if n<=3:
        print('   sup(GHZ+)',sup_overlap(Cp,restarts=30)[0],'sup(GHZ-)',sup_overlap(Cm,restarts=30)[0],' (proved <= 1/4)')
    T=ptrace(Cp,0); print('   p_1',nrm2(T)/2,' b/(15mu)',q(T)/2/15/mu(n),'formula',(1+(-2/3)**(n-1))/3)
# sharper: at each n use the GHZ sign with the larger trace term: b/(15 mu_n) = (1/3)(1 + (2/3)^{n-1})
y=Fr(5,3); print('sharper recursion (sign-optimised):')
for n in range(3,8):
    y=Fr(10,9)*y-Fr(1,3)*(1+Fr(2,3)**(n-1))
    print('n=%d y_n=%s=%.4f'%(n,y,float(y)))
