import numpy as np, time, warnings
warnings.filterwarnings("ignore")
import brute
from phys import data, rand_iso
rng=np.random.default_rng(5)
# validity: physical point must be feasible with all PPTs
for n in (1,2):
    X=rand_iso(n,rng,real=True);Y=rand_iso(n,rng,real=True)
    A,C=data(X,Y)
    st,v,_,_=brute.solve(n,'dist',target=(A,C),pptA=True,pptB=True)
    print("phys n=%d dist %s %.2e"%(n,st,v),flush=True)
for name,n,A0,C0 in (("MATCH",2,[7/27,20/27,0],[25/9,0,2/9]),):
    for pa,pb in ((False,False),(False,True),(True,False),(True,True)):
        t=time.time()
        st,v,_,_=brute.solve(n,'dist',target=(np.array(A0),np.array(C0)),pptA=pa,pptB=pb)
        print(name,"pptA",pa,"pptB",pb,st,"%.3e"%v,"%.1fs"%(time.time()-t),flush=True)
