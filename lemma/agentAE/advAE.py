import numpy as np, itertools, sys
from scipy.optimize import minimize
n=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); D=3**n; s=0.4; r=0.6
subs=list(itertools.product([0,1],repeat=n))
def masses(C):
    T=C.reshape([3]*(2*n)); m={}
    for J in subs:
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        m[J]=np.sum(abs(Y)**2)
    return m
xs=np.linspace(0,2/3,41)
def evals(C):
    m=masses(C); N=m[tuple([0]*n)]
    def Q(x): return sum((-x)**sum(J)*(1+x)**(n-sum(J))*m[J] for J in subs)/N
    Q23=Q(2/3)
    pairs=[]
    for i in range(n):
        for j in range(i+1,n):
            ei=tuple(int(k==i) for k in range(n)); ej=tuple(int(k==j) for k in range(n)); eij=tuple(int(k in (i,j)) for k in range(n))
            pairs.append((N-s*m[ei]-s*m[ej]+s*s*m[eij])/(r*r*N))
    h=1e-5; flow=min((1-x)*(Q(x+h)-Q(x-h))/(2*h)+Q(x) for x in xs[1:-1])
    flow=min(flow,Q(0)+ (Q(h)-Q(0))/h, (1/3)*(Q(2/3)-Q(2/3-h))/h+Q(2/3))
    return Q23, min(pairs), pairs, flow
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
def objE(p):
    Q,mq,pairs,_=evals(unpack(p)); sm=-np.log(np.sum(np.exp(-40*(np.array(pairs)))))/40
    return (Q-1/3)-0.5*(sm-1/3)
def objA(p): return evals(unpack(p))[3]
for name,obj in [('E',objE),('A',objA)]:
    worst=9
    for t in range(starts):
        res=minimize(obj,rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':800})
        Q,mq,_,flow=evals(unpack(res.x))
        val=(Q-1/3)-0.5*(mq-1/3) if name=='E' else flow
        worst=min(worst,val); print(name,'n=%d start %d slack=%.6f  Q=%.4f minQij=%.4f flow=%.4f'%(n,t,val,Q,mq,flow),flush=True)
    print(name,'WORST',worst,flush=True)
