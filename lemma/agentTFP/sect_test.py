import numpy as np
from sectors import sector_report
from tklib import svd2, Bnorm2, full_analysis
from examples import ehat, word
n=4
e=[ehat(n,i,0,np.eye(3)[1]) for i in range(n)]; h=[ehat(n,i,1,np.eye(3)[0]) for i in range(n)]
z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
for X,Y,lab in [((z,a),(b,v),"sec1"),((z+.5*word([2]*4),a),(b+.5*(word([2,1,1,1])+word([1,2,1,1])+word([1,1,2,1])+word([1,1,1,2]))/2,v),"pert")]:
    s,x1,y1,x2,y2=svd2(np.column_stack(X),np.column_stack(Y))
    SB=s[0]**2*Bnorm2(x1,y1,n)+s[1]**2*Bnorm2(x2,y2,n)
    r=sector_report(s,x1,y1,x2,y2,n,SB)
    print(lab,"Hk",np.round(r['Hk'],5),"sumI",r['sumI'],"idD",r['idD'],"2SB",2*SB,"N(fully thick charge)",r['N'])
