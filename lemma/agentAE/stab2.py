import numpy as np, sys
exec(open('stab.py').read().split("worstE=(9")[0])
def kappa(sup):
    e,Q,mq=Eslack(sup)
    if mq-1/3<1e-9: return 9.0, Q   # E trivially needs only Q>=1/3
    return (Q-1/3)/(mq-1/3), Q
def gate(X,Z):
    X=X.copy();Z=Z.copy(); g=rng.integers(3); a=int(rng.integers(n))
    if g==0: X[:,a],Z[:,a]=Z[:,a].copy(),X[:,a].copy()
    elif g==1: Z[:,a]^=X[:,a]
    else:
        b=int(rng.integers(n-1)); b=b+(b>=a); X[:,b]^=X[:,a]; Z[:,a]^=Z[:,b]
    return X,Z
best=(9,None); bestA=9
for t in range(trials):
    X,Z=random_stab(n); k,Q=kappa(supports(X,Z))
    for step in range(300):          # greedy walk minimising kappa (and A)
        X2,Z2=gate(X,Z); k2,Q2=kappa(supports(X2,Z2))
        if k2<=k: X,Z,k,Q=X2,Z2,k2,Q2
    a=flowmin(supports(X,Z)); bestA=min(bestA,a)
    if k<best[0]: best=(k,Q)
print('n=%d  min kappa=%.5f at Q=%.4f   (E needs kappa>=0.5; GHZ3 gives 5/9)   min A-flow=%.5f'%(n,best[0],best[1],bestA),flush=True)
