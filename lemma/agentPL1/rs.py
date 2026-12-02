import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from gu2 import Lmat,Qb,Dx
np.set_printoptions(precision=3,suppress=True)
rng=np.random.default_rng(5); d=2; n=4
def Rs(X,Y):
    return {S:(Qb.conj().T@Lmat(X,Y,d,S)@Qb).real for S in ['A','B','AB']}
for t in range(3):
    X=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2)); Y=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2))
    # orthogonal frames
    X,_=np.linalg.qr(X); Y,_=np.linalg.qr(Y)
    R=Rs(X,Y)
    for S in R: print(S,'eig',np.linalg.eigvalsh(R[S]))
    print('[RA,RB]',np.linalg.norm(R['A']@R['B']-R['B']@R['A']),'[RA,RAB]',np.linalg.norm(R['A']@R['AB']-R['AB']@R['A']))
    print('RAB'); print(R['AB'])
    print('sum lmin+2DD',sum(np.linalg.eigvalsh(R[S])[0] for S in R)+2*Dx(X)*Dx(Y))
