import numpy as np, itertools, sys
from scipy.optimize import minimize
s=0.4; r=0.6
def qd(C,n,d):
    T=C.reshape([d]*(2*n)); tot=0
    for J in itertools.product([0,1],repeat=n):
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        tot+=(-s)**sum(J)*np.sum(abs(Y)**2)
    return tot.real
def svslack(C,n,d):
    sv=np.linalg.svd(C,compute_uv=False); rho=r**n; N=np.sum(abs(C)**2)
    return (qd(C,n,d)-rho*(sv[0]**2+sv[1]**2-4/3*sv[0]*sv[1]))/(rho*N), qd(C,n,d)/N/(rho/3)
if __name__=='__main__':
    def ketb(sx): v=np.zeros(2**len(sx)); v[int(sx,2)]=1; return v
    # agentPT n=4 counterexample to PT
    x0=-7*ketb('1100')+2*ketb('0011')+3*(ketb('0110')+ketb('1010'))-3*(ketb('0101')+ketb('1001'))
    x1=7*ketb('0010')-3*(ketb('0001')+ketb('0100')+ketb('1000'))
    X4=np.eye(16)[::-1]
    print('PTcex n=4: SV slack=%.5f  R/mu=%.4f'%svslack((np.outer(x0,x1)+np.outer(x1,x0))@X4,4,2))
    v=3*ketb('10011')-ketb('00111')+ketb('01011')+ketb('01101')-ketb('01110')+ketb('10101')-ketb('10110')-ketb('11001')+ketb('11010')+ketb('11100')
    Fv=v[::-1]; print('PTcex n=5 projector: SV slack=%.5f R/mu=%.4f'%svslack(np.outer(v,v)+np.outer(Fv,Fv),5,2))
    for nn in [7]:
        k=(nn+1)//2; D=2**nn; hw=np.array([bin(i).count('1') for i in range(D)]); star=int('1'*k+'0'*(nn-k),2)
        ov=np.array([bin(i&star).count('1') for i in range(D)])
        for f in [[1,1,1,1],[1,2,3,4],[3,1,1,1],[1,1,1,5]]:
            vv=np.zeros(D); m=hw==k; vv[m]=np.array(f,float)[ov[m]-1]; Fv=vv[::-1]
            print('sym family n=7 f=%s: SV slack=%.5f R/mu=%.4f'%((f,)+svslack(np.outer(vv,vv)+np.outer(Fv,Fv),nn,2)))
    # GHZ with unequal weights
    for nn in [3,5,7]:
        D=2**nn; e0=np.zeros(D);e0[0]=1;e1=np.zeros(D);e1[-1]=1
        for w in [1,0.5,0.2]:
            for sg in [1,-1]:
                print('GHZ n=%d w=%.1f sign=%d: SV slack=%.5f R/mu=%.4f'%((nn,w,sg)+svslack(np.outer(e0,e0)+sg*w*np.outer(e1,e1),nn,2)))
