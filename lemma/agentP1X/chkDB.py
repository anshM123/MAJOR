import sys; sys.path.insert(0,'.'); sys.path.insert(0,'../agentPL1')
import numpy as np; from pl import DAsq, DBsq
from red3 import lam2basis
from gsl3_chain import S32, T23
rng=np.random.default_rng(5); err=0
for it in range(50):
    X=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))
    U=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]; PB=lam2basis(U); PA=lam2basis(U.conj())
    U0,U1=X[:,0].reshape(3,3),X[:,1].reshape(3,3)
    sB=sum(np.linalg.norm(S32(np.kron(np.eye(3),P)@X))**2/4 for P in PB)
    sA=sum(np.linalg.norm(T23(np.kron(P,np.eye(3))@X))**2/4 for P in PA)
    err=max(err,abs(sB-DBsq(U0,U1))/DBsq(U0,U1),abs(sA-DAsq(U0,U1))/DAsq(U0,U1))
print('max rel err of sum_beta |S_beta|^2/4 = (D^B)^2 and sum_alpha |T_alpha|^2/4 = (D^A)^2:',err)
