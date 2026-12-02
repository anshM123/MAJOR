import sys; sys.path.insert(0,'.')
from opt import *
def candA(X,Y):
    return ellA(X,Y)+0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))-2*abs(np.linalg.det(Tm(X,Y)))-0.5*abs(dp(Rm(X,X),Rm(Y,Y)))
print('P1x'); run(p1xA,8)
print('candA'); run(candA,8)
