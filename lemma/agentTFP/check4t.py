import numpy as np, sys
from tklib import full_analysis
from sectors import sector_report
for fn in sys.argv[1:]:
    Xs,Ys,s=np.load(fn,allow_pickle=True); n=int(round(np.log(Xs.shape[0])/np.log(3)))
    x1,y1,x2,y2=Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1]
    R=full_analysis(s,x1,y1,x2,y2,n,verbose=False)
    r=sector_report(s,x1,y1,x2,y2,n,R['SB'])
    fourt=sum(p['norm2']-p['qint'] for p in R['per'])
    H=r['Hk']; S=R['S']
    print(fn,"4t/S (C):",fourt/S," sector formula:",sum((3*k-1+(-2.)**k)*H[k] for k in range(1,n+1))/S," sumI vs sector:",R['sumq']/S,r['sumI']/S,"Hk/S",np.round(H/S,5))
