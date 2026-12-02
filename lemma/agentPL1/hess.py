import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
d=int(sys.argv[1]); which=sys.argv[2]; m=d*d
X=np.load('min_%s_%d.npy'%(which,d))
f={'pl1':slack_pl1,'II':slack_II}[which]
def unpack(p):
    q=p[:4*m]+1j*p[4*m:]; return [q[m*k:m*k+m].reshape(d,d) for k in range(4)]
def obj(p):
    M=unpack(p); N=np.prod([np.linalg.norm(X) for X in M]); return f(*M)/N
for p in X[:5]:
    r=minimize(obj,p,method='BFGS',options={'gtol':1e-12,'maxiter':2000}); p=r.x
    n=len(p); h=1e-4; H=np.zeros((n,n)); f0=obj(p)
    E=np.eye(n)*h
    for i in range(n):
        for j in range(i,n):
            H[i,j]=H[j,i]=(obj(p+E[i]+E[j])-obj(p+E[i]-E[j])-obj(p-E[i]+E[j])+obj(p-E[i]-E[j]))/(4*h*h)
    ev=np.linalg.eigvalsh(H); sc=np.abs(ev).max()
    print('f=%.1e'%r.fun,'n=%d'%n,'#|ev|<1e-3*max:',np.sum(np.abs(ev)<1e-3*sc),'neg:',np.sum(ev<-1e-3*sc), np.round(np.sort(ev)[:3],5))
