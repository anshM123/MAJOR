import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pol import *
rng=np.random.default_rng(3)
def rvals(P):
    P=(P+P.conj().T)/2; w,Q=np.linalg.eigh(P); sq=Q@np.diag(np.sqrt(np.clip(w,0,None)))@Q.conj().T
    R=sq@Jyy@P.conj()@Jyy@sq; return np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R+R.conj().T)/2),0,None)))[::-1]
np.set_printoptions(precision=5,suppress=True)
for it in range(3):
    U=rand_frame(rng); V=rand_frame(rng)
    for j in range(1):
        r=rho_jL(frame_psi(U),j); s=rho_jL(frame_psi(V),j)
        l=wootters_lams(r); m=wootters_lams(s)
        print('UU r:',rvals(Pj(U,U,j)),' 2sum l^2=%.5f'%(2*(l**2).sum()), ' pairs:',4*np.array([l[0]*l[1]+l[2]*l[3],l[0]*l[2]+l[1]*l[3],l[0]*l[3]+l[1]*l[2]]))
        print('UV r:',rvals(Pj(U,V,j)),' lam U',l,' lam V',m)
