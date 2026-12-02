import numpy as np, sys
from scipy.optimize import minimize
exec(open('fast.py').read().split("if __name__")[0])
n=int(sys.argv[1]); D=3**n; rng=np.random.default_rng(int(sys.argv[2]))
def stuff(C):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T
    N=np.sum(abs(C)**2); mu=r**n/3
    vs=[(U@M@Sg@Wp.conj().T).reshape(-1) for M in [np.eye(2)]+sig]
    WV=[Wn(n)@v for v in vs]
    G4=np.array([[ (vs[i].conj()@WV[j]).real for j in range(4)] for i in range(4)])/N/mu
    lam=np.linalg.eigvalsh((G4[1:,1:]+G4[1:,1:].T)/2)
    return G4[0,0], lam
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
for name,f in [("PT': 5q - lam_min",lambda c:(lambda q,l:5*q-l[0])(*stuff(c))),("PT : 5q-(l2+l3-l1)",lambda c:(lambda q,l:5*q-(l[0]+l[1]-l[2]))(*stuff(c)))]:
    worst=9
    for t in range(int(sys.argv[3])):
        res=minimize(lambda p: f(unpack(p)),rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':4000})
        q,l=stuff(unpack(res.x)); worst=min(worst,res.fun)
        print(name,'start',t,'val=%.6f  q/mu=%.4f lam=%s'%(res.fun,q,np.round(l,3)),flush=True)
    print(name,'WORST',worst,flush=True)
