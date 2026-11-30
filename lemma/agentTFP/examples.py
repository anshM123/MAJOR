import numpy as np, sys
from tklib import *
def word(ws):
    v=np.zeros(3**len(ws)); v[int(''.join(map(str,ws)),3)]=1; return v
def ehat(n,i,loc0=0,locv=None):
    # product: site i carries locv (3-vector), others |loc0>
    v=np.array([1.0])
    for j in range(n):
        f=np.eye(3)[loc0] if j!=i else locv
        v=np.kron(v,f)
    return v
def run(x1,y1,x2,y2,n,label,doB=True):
    X=np.column_stack([x1,x2]); Y=np.column_stack([y1,y2])
    s,a1,b1,a2,b2=svd2(X,Y)
    print("==",label,"n=",n,"s=",s)
    # slice check
    from itertools import combinations
    C=None
    R=full_analysis(s,a1,b1,a2,b2,n,doB=doB)
    t=(4*0)  # computed via (C)
    lhs=sum(r['norm2']-r['qint'] for r in R['per'])/4
    print("  t from (C) =",lhs, "  S_B=",R['SB'])
    for i,r in enumerate(R['per']):
        print(f"  i={i} taus PQ {np.round(r['PQ']['taus'],4)} wk {np.round(r['PQ']['wk'],5)} intq {r['qint']:.5f} dec {r['PQ']['dec']:.5f} neg {r['PQ']['neg']:.5f} theta {r['PQ']['theta']:.5f} | V taus {np.round(r['V']['taus'],3)} negV {r['V']['neg']:.5f}")
        if i>=1 and len(set(np.round([rr['qint'] for rr in R['per']],8)))==1: print("  (all i identical)"); break
    return R
if __name__=="__main__":
    n=4
    e=[ehat(n,i,0,np.eye(3)[1]) for i in range(n)]; h=[ehat(n,i,1,np.eye(3)[0]) for i in range(n)]
    z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
    run(z,b,a,v,4,"ABS sec1 counterexample")
    lam=mu=0.5
    g=word([2,2,2,2]); f=(word([2,1,1,1])+word([1,2,1,1])+word([1,1,2,1])+word([1,1,1,2]))/2
    run(z+lam*g,b+mu*f,a,v,4,"thick perturbation lam=mu=1/2")
