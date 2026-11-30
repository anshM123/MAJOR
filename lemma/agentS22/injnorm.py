# N = sup |<B(x,v),B(a,b)>| over unit v,a,b (and x in a given class) by alternating maximisation.
import numpy as np, sys, itertools
rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0)
n=int(sys.argv[1]); mode=sys.argv[2]
eps=np.zeros((3,3,3))
for (i,j,k),s in {(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}.items(): eps[i,j,k]=s
def cross(a,b):
    T=np.multiply.outer(a.reshape((3,)*n),b.reshape((3,)*n))
    for s in range(n): T=np.tensordot(T,eps,axes=([0,n-s],[0,1]))
    return T.reshape(-1)
D=3**n
# linear maps: B(x,v) as matrix in v for fixed x: columns B(x,e_j)
def Lmat(x): return np.stack([cross(x,np.eye(D)[j]) for j in range(D)],axis=1)
def Rmat(v): return np.stack([cross(np.eye(D)[j],v) for j in range(D)],axis=1)
def unit(z): return z/np.linalg.norm(z)
def rnd(): return unit(rng.normal(size=D)+1j*rng.normal(size=D))
def qubitproj():
    # x in tensor product of 2-dim subspaces span{0,1}
    m=np.zeros(D,bool)
    for idx in itertools.product(range(2),repeat=n): m[np.ravel_multi_index(idx,(3,)*n)]=True
    return m
best=0
qm=qubitproj()
for r in range(int(sys.argv[4]) if len(sys.argv)>4 else 10):
    x=rnd(); v=rnd(); a=rnd(); b=rnd()
    if mode=='qubitx': x=x*qm; x=unit(x)
    if mode=='qubitall':
        x=unit(x*qm); v=unit(v*qm); a=unit(a*qm); b=unit(b*qm)
    if mode=='prodx':
        zs=[unit(rng.normal(size=3)+1j*rng.normal(size=3)) for _ in range(n)]; x=zs[0]
        for z in zs[1:]: x=np.kron(x,z)
    last=0
    for it in range(200):
        w=cross(a,b)
        v=unit(Lmat(x).conj().T@w) if mode!='qubitall' else unit((Lmat(x).conj().T@w)*qm)
        u=cross(x,v)
        a=unit(Rmat(b).conj().T@u) if mode!='qubitall' else unit((Rmat(b).conj().T@u)*qm)
        # b: B(a,b) linear in b
        bb=Lmat(a).conj().T@u; b=unit(bb) if mode!='qubitall' else unit(bb*qm)
        if mode in('free','qubitx','qubitall'):
            # x: B(x,v) linear in x
            xx=Rmat(v).conj().T@cross(a,b)
            if mode=='free': x=unit(xx)
            else: x=unit(xx*qm)
        val=abs(np.vdot(cross(x,v),cross(a,b)))
        if abs(val-last)<1e-12: break
        last=val
    best=max(best,val); print(r,round(val,6),flush=True)
print("BEST",best)
