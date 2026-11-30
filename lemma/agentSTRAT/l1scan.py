import numpy as np, warnings
warnings.filterwarnings("ignore")
from four import solve, robust_feas
print("n  L1:maxP1(V1)  minr2/5(V1)  minr2/5(V2)  minr2/5(all)  minr1/2(all)   PM21-family dist   law(.05,.40,.55) dist  law(1/15,3/5,1/3) dist")
for n in list(range(2,13))+[16,21,30,40]:
    r=[]
    r.append(solve(n,'maxP1',level=1,M=1)[1])
    r.append(solve(n,'minr',level=1,M=1,sigma=0.2)[1])
    r.append(solve(n,'minr',level=1,M=2,sigma=0.2)[1])
    r.append(solve(n,'minr',level=1,M=None,sigma=0.2)[1])
    r.append(solve(n,'minr',level=1,M=None,sigma=0.5)[1])
    A=np.zeros(n+1);C=np.zeros(n+1);A[0]=2/15;A[1]=13/15;C[0]=1.5;C[2]=1.5
    r.append(robust_feas(n,A,C,level=1)[1])
    for law in ((0.05,0.40,0.55),(1/15,3/5,1/3)):
        A=np.zeros(n+1);A[:3]=law
        r.append(robust_feas(n,A,np.zeros(n+1),level=1,lawonly=True)[1])
    print(n,"  ".join("%.5f"%x for x in r),flush=True)
