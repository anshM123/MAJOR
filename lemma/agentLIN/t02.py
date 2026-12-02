import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
n=2; B=basis(n); rng=np.random.default_rng(1)
worst=9; worstsec=9
for k in range(3000):
    P = rand_psi(n,rng)
    if k%2: # bias diag heavy
        P = parity_component(P,(0,),(0,),n)+parity_component(P,(1,),(1,),n)+rng.uniform(0,1)*(parity_component(P,(0,),(1,),n)+parity_component(P,(1,),(0,),n))
    Pd = parity_component(P,(0,),(0,),n)+parity_component(P,(1,),(1,),n)
    d = F(P,B,n)-F(Pd,B,n); worst=min(worst,d)
    s1=sectors(P,B,n)[()]; s2=sectors(Pd,B,n)[()]; worstsec=min(worstsec,s1-s2)
print('min F(P)-F(Pdiag)', worst, ' min sector0 diff', worstsec)
