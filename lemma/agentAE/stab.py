import numpy as np, sys, itertools
rng=np.random.default_rng(int(sys.argv[2])); n=int(sys.argv[1]); trials=int(sys.argv[3])
r=0.6
def random_stab(n):
    # tableau rows: generators Z_2..Z_n as (x|z) bit vectors; apply random Clifford gates
    X=np.zeros((n-1,n),dtype=np.uint8); Z=np.zeros((n-1,n),dtype=np.uint8)
    for k in range(n-1): Z[k,k+1]=1
    for _ in range(int(rng.integers(0,6*n*n))):
        g=rng.integers(3); a=int(rng.integers(n))
        if g==0: X[:,a],Z[:,a]=Z[:,a].copy(),X[:,a].copy()      # H
        elif g==1: Z[:,a]^=X[:,a]                                 # S
        else:
            b=int(rng.integers(n-1)); b=b+(b>=a)                  # CNOT a->b
            X[:,b]^=X[:,a]; Z[:,a]^=Z[:,b]
    return X,Z
def supports(X,Z):
    m=X.shape[0]; S=[]
    for c in itertools.product([0,1],repeat=m):
        c=np.array(c,dtype=np.uint8)
        x=(c@X)%2; z=(c@Z)%2; S.append((x|z).astype(bool))
    return np.array(S)
def Qx(sup,x):
    w=sup.sum(1); return 2.0**(1-n)*np.sum((1-x)**(n-w)*(1+x)**w)
def flowmin(sup):
    xs=np.linspace(0,2/3,201); vals=[]
    for x in xs:
        h=1e-6; Qp=(Qx(sup,x+h)-Qx(sup,x-h))/(2*h); vals.append((1-x)*Qp+Qx(sup,x))
    return min(vals)
def Eslack(sup):
    Q=Qx(sup,2/3); best=1e9
    for i in range(n):
        for j in range(i+1,n):
            miss=(~sup[:,i]).astype(int)+(~sup[:,j]).astype(int)
            Qij=2.0**(1-n)/r**2*np.sum(5.0**(-miss)); best=min(best,Qij)
    return (Q-1/3)-0.5*(best-1/3), Q, best
worstE=(9,None); worstA=(9,None); worstQ=9
for t in range(trials):
    X,Z=random_stab(n); sup=supports(X,Z)
    e,Q,mq=Eslack(sup); a=flowmin(sup); worstQ=min(worstQ,Q)
    if e<worstE[0]: worstE=(e,(Q,mq))
    if a<worstA[0]: worstA=(a,Q)
print('n=%d trials=%d  minQ(=R/(3mu))=%.4f  worst E slack=%.4f (Q,minQij)=%s  worst A flow min=%.4f'%(n,trials,worstQ,worstE[0],np.round(worstE[1],4),worstA[0]))
