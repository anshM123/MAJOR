import numpy as np, itertools
from thick8 import family
from tklib import svd2, Bnorm2
from sectors import sector_report
n=8
for sg in itertools.product([1,-1],repeat=4):
    if sg[0]==-1: continue
    z,b,a,v=family(n,sg)
    s,x1,y1,x2,y2=svd2(np.column_stack([z,a]),np.column_stack([b,v]))
    SB=s[0]**2*Bnorm2(x1,y1,n)+s[1]**2*Bnorm2(x2,y2,n)
    r=sector_report(s,x1,y1,x2,y2,n,SB)
    print(sg,"S1",round(r['S1'],6),"q_2/5",round(r['S']-0.4*r['S1'],6),"SB",round(SB,6),"Hk",np.round(r['Hk'],5),"sumI",round(r['sumI'],6),"N",round(r['N'],6),"idD",f"{r['idD']:.1e}",flush=True)
