import sys; sys.path.insert(0,'.')
from opt import *
def lam(X): return np.linalg.svd(Tm(X,X)/2,compute_uv=False)
def W2(X,Y):
    l,m=lam(X),lam(Y); return ellA(X,Y)+2*(l@m)-0.5*abs(dp(Sm(X,X),Sm(Y,Y)))
def W3(X,Y):  # without S term
    l,m=lam(X),lam(Y); return ellA(X,Y)+2*(l@m)
print('W2'); run(W2,10,seed=3)
print('W3'); run(W3,10,seed=3)
