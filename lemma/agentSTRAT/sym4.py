import numpy as np, time, warnings, sys
warnings.filterwarnings("ignore")
import symdps
for n in (3,4):
    t=time.time(); B=symdps.build(n); print("n=%d build %.0fs nvar %d"%(n,time.time()-t,B[9]),flush=True)
    for lab,kw in (("maxP1 V1",dict(mode='maxP1',M=1)),("minr1/2 all",dict(mode='minr',sigma=0.5)),
                   ("minr2/5 V1",dict(mode='minr',M=1,sigma=0.2)),("minr2/5 V2",dict(mode='minr',M=2,sigma=0.2)),
                   ("minr2/5 all",dict(mode='minr',sigma=0.2))):
        for pa,pb in ((True,True),):
            t=time.time(); st,v,A,C=symdps.solve(n,built=B,pptA=pa,pptB=pb,**kw)
            print("n=%d DPS2+PPT %-12s %.5f %s A=%s %.0fs"%(n,lab,v,st,np.round(A,4),time.time()-t),flush=True)
    for law in ((1/15,3/5,1/3),(0.05,0.40,0.55),(0.0366,0.5132,0.4502)):
        A0=np.zeros(n+1);A0[:3]=law
        st,v,A,C=symdps.solve(n,'dist',target=(A0,None),law=True,built=B)
        st1,v1,_,_=symdps.solve(n,'dist',target=(A0,None),law=True,built=B,pptA=False,pptB=False)
        print("n=%d law %s: dist L2(noPPT)=%.4f  DPS2+PPT=%.4f"%(n,np.round(law,4),v1,v),flush=True)
