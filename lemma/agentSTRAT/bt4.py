import numpy as np, time, warnings, sys
warnings.filterwarnings("ignore")
import brute2 as brute
n=4
t=time.time(); brute.prep(n); print("prep %.0fs"%(time.time()-t),flush=True)
A0=np.array([1/15,3/5,1/3,0,0])
for name,pa,pb in (("L2+ppt",True,True),):
    t=time.time()
    st,v,A,C=brute.solve(n,'dist',target=(A0,None),law=True,pptA=pa,pptB=pb)
    print("law(1/15,3/5,1/3) n=4",name,st,"dist %.3e"%v,"%.0fs"%(time.time()-t),flush=True)
    for M,sig,lab in ((2,0.2,"minr2/5 V2"),(None,0.2,"minr2/5 all"),(None,0.5,"minr1/2 all"),(1,0.2,"minr2/5 V1")):
        st,v,A,C=brute.solve(n,'minr',M=M,sigma=sig,pptA=pa,pptB=pb)
        print("n=4",name,lab,"%.5f"%v,st,np.round(A,4),flush=True)
    st,v,A,C=brute.solve(n,'maxP1',M=1,pptA=pa,pptB=pb)
    print("n=4",name,"maxP1 V1 %.5f"%v,st,flush=True)
