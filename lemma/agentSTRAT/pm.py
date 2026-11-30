import numpy as np, time
from fractions import Fraction as F
from four import solve, robust_feas
def run(name,n,A,Cq):
    A=np.array(A,float); Cq=np.array(Cq,float)
    for lev,ppt in ((1,True),(2,False),(2,True)):
        st,val=robust_feas(n,A,Cq,level=lev,ppt1=ppt)
        print("%-10s n=%d level=%d ppt1=%s : l1-distance to relaxation = %.3e (%s)"%(name,n,lev,ppt,val,st),flush=True)
# MATCHING 20/27, n=2
run("MATCH",2,[7/27,20/27,0],[25/9,0,2/9])
# TFP n=3
run("TFP",3,[1/7,6/7,0,0],[17/7,0,4/7,0])
# 21-site
n=21
A=np.zeros(n+1);Cq=np.zeros(n+1);A[0]=2/15;A[1]=13/15;Cq[0]=1.5;Cq[2]=1.5
t=time.time();run("PM21",21,A,Cq);print("time",time.time()-t)
