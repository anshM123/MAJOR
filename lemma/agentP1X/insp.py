import sys; sys.path.insert(0,'.')
from opt import *
def lam(X): return np.linalg.svd(Tm(X,X)/2,compute_uv=False)
res=run(p1xA,16,seed=int(sys.argv[1]) if len(sys.argv)>1 else 0)
np.set_printoptions(precision=4,suppress=True)
for v,p in res[:12]:
    X,Y=unpack(p); n=nrm(X)**2*nrm(Y)**2
    l,m=lam(X),lam(Y)
    print('slk %.1e lA %.4f P1 %.4f |SS| %.4f W %.4f  lam'%(v,ellA(X,Y)/n,-0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))/n,0.5*abs(dp(Sm(X,X),Sm(Y,Y)))/n,-2*(l[0]-l[1])*(m[0]-m[1])/n),l/nrm(X)**2,m/nrm(Y)**2,
      ' |S|',nrm(Sm(X,X))/nrm(X)**2,nrm(Sm(Y,Y))/nrm(Y)**2, 'svC',np.linalg.svd(X@Y.conj().T,compute_uv=False)[:2]/np.sqrt(n))
