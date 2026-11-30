"""Does the diffuse formal law y=(1/15,3/5,1/3) (uniform sites) pass every W-product block constraint (m W-sites)?
If yes at size n, no block certificate (even with E K <= L, L >= 19/15) proves TB_2(1/5) at that n."""
from fractions import Fraction as Fr
from math import comb
import certlp
y = [Fr(1,15), Fr(3,5), Fr(1,3)]
for m in (2,3,4):
    first=None
    for n in range(3,60):
        worst=None
        for (j,t),f in certlp.gens(n,m):
            # exact value
            e=[sum(comb(j,a)*Fr(-1,2)**a*comb(t,k-a)*4**(k-a) for a in range(0,min(j,k)+1)) for k in range(3)]
            val=sum(y[k]*e[k]/comb(n,k) for k in range(3))
            if worst is None or val<worst[0]: worst=(val,(j,t))
        if worst[0]>=0 and first is None: first=n
        if n in (5,8,10,12,15,20,30): print("m=%d n=%d min constraint value=%.5f at %s"%(m,n,float(worst[0]),worst[1]))
    print("m=%d: diffuse law passes all W-product block constraints from n=%s on (checked to 59)"%(m,first))
