# exact check: the 21-site pseudomoment (user Addendum 19) passes every sector-diagonal PPT test.
# Sector data from Moebius inversion: M_0=(2/15)P+(1/2)Q, M_i=(13/315)P, M_ij=Q/420 (level totals a_k, b_k below).
# Twirled vertex test for aP+bQ:  a+b>=0 and 3b>=a.   Pencil: lambda_max(P)=13/15, H1=-3h2=-3/4.
from fractions import Fraction as F
from math import comb
n=21
a={0:F(2,15),1:F(13,15)}; b={0:F(1,2),2:F(1,2)}
def E(j,k): return sum(comb(j,i)*comb(n-j,k-i)*4**i*(-2)**(k-i) for i in range(max(0,k-(n-j)),min(j,k)+1))
margins=[]
for j in range(n+1):
    A=sum(a[k]*F(E(j,k),comb(n,k)) for k in a); B=sum(b[k]*F(E(j,k),comb(n,k)) for k in b)
    margins+= [A+B,3*B-A]
print('all vertex tests pass:',all(m>=0 for m in margins),' min margin =',min(margins))
print('Test A margin (j=0):',margins[0],margins[1])
