import numpy as np, time, warnings, sys
warnings.filterwarnings("ignore")
import brute2 as brute
n=int(sys.argv[1])
cfgs=[("L2",False,False),("L2+pptB",False,True),("L2+pptA",True,False),("L2+ppt",True,True)]
if n==3:
    for name,pa,pb in cfgs:
        t=time.time()
        st,v,A,C=brute.solve(3,'dist',target=(np.array([1/7,6/7,0,0]),np.array([17/7,0,4/7,0])),pptA=pa,pptB=pb)
        print("TFP n=3",name,st,"dist %.3e"%v,"%.0fs"%(time.time()-t),flush=True)
for name,pa,pb in cfgs:
    t=time.time()
    st,v,A,C=brute.solve(n,'maxP1',M=1,pptA=pa,pptB=pb)
    print("n=%d %s max P1 on V1 = %.5f (%s) %.0fs"%(n,name,v,st,time.time()-t),flush=True)
    st,v,A,C=brute.solve(n,'minr',M=1,sigma=0.2,pptA=pa,pptB=pb)
    print("n=%d %s min r_2/5 on V1 = %.5f (%s)"%(n,name,v,st),flush=True)
    if n>=2:
        st,v,A,C=brute.solve(n,'minr',M=2,sigma=0.2,pptA=pa,pptB=pb)
        print("n=%d %s min r_2/5 on V2 = %.5f (%s)"%(n,name,v,st),flush=True)
    st,v,A,C=brute.solve(n,'minr',M=None,sigma=0.5,pptA=pa,pptB=pb)
    print("n=%d %s min r_1/2 (all) = %.5f (%s)"%(n,name,v,st),flush=True)
