# memory-lean real evaluation of the symmetric projector family at odd n
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from ptlib import B, F, psim, s, r
def applyW(T,n):
    T=T.reshape([2]*(2*n))
    for j in range(n): T=T-s*np.swapaxes(T,j,n+j)
    return T
def evalf(n,f):
    k=(n+1)//2; D=2**n
    hw=np.array([bin(i).count('1') for i in range(D)]); star=int('1'*k+'0'*(n-k),2)
    ov=np.array([bin(i&star).count('1') for i in range(D)])
    v=np.zeros(D); m=hw==k; v[m]=np.array(f,dtype=float)[ov[m]-1]; v/=np.linalg.norm(v)
    U=np.stack([v,v[::-1]],1)
    K=np.zeros((4,4))
    for b in range(4):
        WZ=applyW(np.outer(U[:,b//2],U[:,b%2]),n).reshape(D,D)
        for a in range(4): K[a,b]=U[:,a//2]@WZ@U[:,a%2]
        del WZ
    K=(K+K.T)/2; N=2.0; mu=r**n/3
    q=np.trace(K@F); R=(B.conj().T@K@B).real; ev=np.linalg.eigvalsh(R)
    return ev[0]/q, q/mu/N, ev/mu/N, (3*q-2*ev[0])/mu/N
if __name__=='__main__':
    n=int(sys.argv[1])
    for fs in sys.argv[2:]:
        t0=time.time(); f=[float(x) for x in fs.split(',')]
        rt,qq,ev,sl=evalf(n,f); print('n=%d f=%s lmin/q=%.5f q/mu=%.4f slack=%.3f Rev=%s %.0fs'%(n,fs,rt,qq,sl,np.round(ev,3),time.time()-t0),flush=True)
