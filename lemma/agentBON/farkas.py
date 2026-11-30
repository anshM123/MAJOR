# exact check: a PPT (mu>=0, lambda>=0 at d=5) symmetric two-copy state with E[f]<0 at n=4, i.e. S1-S2 = 46/41 > 1.
from fractions import Fraction as Fr
from itertools import combinations
from math import comb
n, d = 4, 5
mh = [Fr(1), Fr(13,41), Fr(1,41), Fr(5,41), Fr(25,41)]   # muhat by |J|
def kraw(n,j,b): return sum((-1)**t*comb(b,t)*comb(n-b,j-t) for t in range(j+1))
mu = [sum(comb(n,j)*mh[j]*Fr(kraw(n,j,b),comb(n,j)) for j in range(n+1))/2**n for b in range(n+1)]  # mu(B) for |B|=b
lam = [sum((-1)**(j-c)*comb(n-c,j-c)*Fr(1,d**j)*mh[j] for j in range(c,n+1)) for c in range(n+1)]  # lambda(C) for |C|=c
print("mu(B) by |B|:", mu, " all >=0:", all(m>=0 for m in mu))
print("lambda(C) by |C|:", lam, " all >=0:", all(l>=0 for l in lam))
print("S1-S2 =", n*mh[1]-comb(n,2)*mh[2])
