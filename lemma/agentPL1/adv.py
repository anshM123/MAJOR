import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
d=int(sys.argv[1]); which=sys.argv[2]; starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
m=d*d
def unpack(p):
    q=p[:4*m]+1j*p[4*m:]; return [q[m*k:m*k+m].reshape(d,d) for k in range(4)]
f={'pl1':slack_pl1,'II':slack_II}[which]
def obj(p):
    M=unpack(p); N=np.prod([np.linalg.norm(X) for X in M]); return f(*M)/N
res=[]
for s in range(starts):
    r=minimize(obj,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':4000})
    res.append((r.fun,r.x))
res.sort(key=lambda t:t[0])
print(which,d,[float('%.2e'%a) for a,_ in res])
np.save('min_%s_%d.npy'%(which,d),np.array([x for _,x in res]))
