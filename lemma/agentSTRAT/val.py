import numpy as np, time
from four import symp, solve, robust_feas
from phys import data, rand_iso
rng=np.random.default_rng(0)
g=rng.normal(size=(2,2)); h=rng.normal(size=(2,2))
print("sym hom err", np.abs(symp(g@h,5)-symp(g,5)@symp(h,5)).max())
for n in (1,2,3):
    for trial in range(2):
        X=rand_iso(n,rng); Y=rand_iso(n,rng)
        A,Cq=data(X,Y)
        t=time.time()
        st,val=robust_feas(n,A,Cq,level=2)
        print(n,"phys A",np.round(A,4),"Cq",np.round(Cq,4),"dist",st,val, "%.1fs"%(time.time()-t))
