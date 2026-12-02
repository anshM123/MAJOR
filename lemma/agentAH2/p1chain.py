import numpy as np,sys
sys.path.insert(0,'.')
from clang import tr1,tr2,n2
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); starts=int(sys.argv[2])
def on(a,b):
    a=a/np.linalg.norm(a); b=b-np.vdot(a,b)*a; return a,b/np.linalg.norm(b)
def parts(p):
    q=p[:36]+1j*p[36:]; e1,e2=on(q[:9],q[9:18]); f1,f2=on(q[18:27],q[27:36]); return e1,e2,f1,f2
def stuff(e1,e2,f1,f2):
    T1=tr1(np.outer(e1,f1.conj())); T2=tr1(np.outer(e2,f2.conj()))
    al=lambda x,y: n2(tr1(np.outer(y,x.conj()))); be=lambda x,y: n2(tr2(np.outer(y,x.conj())))
    ae,bee,af,bf=al(e1,e2),be(e1,e2),al(f1,f2),be(f1,f2)
    k1=np.sqrt(max(0.5*(1-ae+bee),0)*max(0.5*(1-af+bf),0))
    M11=1-n2(T1); M22=1-n2(T2)
    return abs(np.vdot(T1,T2)),np.sqrt(bee*bf),k1,np.sqrt(max(M11,0)*max(M22,0))
def sl_b(p):
    x,y,k,m=stuff(*parts(p)); return k+m-y
def sl_p1(p):
    x,y,k,m=stuff(*parts(p)); return k+m-x
for nm,f in [('P1',sl_p1),('chain-b',sl_b)]:
    best=9
    for s in range(starts):
        r=minimize(f,rng.standard_normal(72),method='L-BFGS-B'); best=min(best,r.fun)
    print(nm,best)
