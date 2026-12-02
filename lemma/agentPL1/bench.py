import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from sec import *; from scipy.optimize import minimize
def families(d):
    e=np.eye(d); out={}
    k=lambda a,b: np.outer(e[a],e[b]).astype(complex)
    out['4.1']=[k(0,0),k(0,1),k(1,0),k(1,1)]
    out['4.1mirror']=[k(0,0),k(1,0),k(0,1),k(1,1)]
    out['00/11']=[k(0,0),k(1,1),k(0,0),k(1,1)]
    phip=(k(0,0)+k(1,1))/np.sqrt(2); psip=(k(0,1)+k(1,0))/np.sqrt(2)
    out['bell']=[phip,psip,psip,phip]
    for th in [0.3,0.9,1.4]:
        b=np.cos(th)*e[0]+np.sin(th)*e[1]
        # P (x) |a><b_theta| : u0 v0^dag = |0>|a> <0|<b|, u1 v1^dag = |1>|a><1|<b|  (P = projector on span{0,1} at site A)
        a=e[0]
        out['Pab%.1f'%th]=[np.outer(e[0],a),np.outer(e[1],a),np.outer(e[0],b),np.outer(e[1],b)]
    return out
def run(fun,name,ds=(2,3),starts=8,seed=0,maxiter=3000):
    rng=np.random.default_rng(seed)
    for d in ds:
        m=d*d
        def unpack(p):
            q=p[:4*m]+1j*p[4*m:]; return [q[m*k:m*k+m].reshape(d,d) for k in range(4)]
        def obj(p):
            M=unpack(p); N=np.prod([np.linalg.norm(X) for X in M]); return fun(*M)/N
        fam=families(d); fv={k:fun(*v) for k,v in fam.items()}
        best=[]
        for s in range(starts):
            r=minimize(obj,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':maxiter}); best.append(r.fun)
        print(name,'d=%d'%d,'adv min %.2e'%min(best),'families min %.3f'%min(fv.values()),{k:round(float(v),3) for k,v in fv.items() if v<1e-9})
