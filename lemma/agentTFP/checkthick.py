import numpy as np, sys
from tklib import tr_site, opT
for fn in sys.argv[1:]:
    Xs,Ys,s=np.load(fn,allow_pickle=True); n=int(round(np.log(Xs.shape[0])/np.log(3)))
    mins=[]
    for i in range(n):
        T=opT(s[0]*tr_site(Xs[:,0],Ys[:,0],i,n)-s[1]*tr_site(Xs[:,1],Ys[:,1],i,n),n-1)
        nt=np.linalg.norm(T)
        for j in range(n-1):
            A=np.moveaxis(T,j,0).reshape(3,3,-1)
            sp=np.linalg.svd(A.reshape(3,-1),compute_uv=False); sq=np.linalg.svd(A.transpose(1,0,2).reshape(3,-1),compute_uv=False)
            mins.append(min(sp[-1],sq[-1])/nt)
    print(fn,"s=",np.round(s,5),"min relative local singular value over (i,j):",f"{min(mins):.2e}", "median", f"{np.median(mins):.2e}")
