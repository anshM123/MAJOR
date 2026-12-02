# D-cost lemma via S-lemma: find mu s.t. Q(Z)+2Re(conj(mu)(Z H Z^*)_{12}) is PSD, for H>0, det H=1.
import numpy as np
from scipy.optimize import minimize
def forms(H):
    # basis vec Z = (a,b,c,d) = (Z11,Z12,Z21,Z22); build Hermitian matrices numerically via polarization
    def Qv(z):
        Z=z.reshape(2,2); return (np.trace(H@Z@H@Z.conj().T)-abs(np.trace(H@Z))**2/2-abs(Z[0,1])**2-abs(Z[1,0])**2).real
    def Pv(z):
        Z=z.reshape(2,2); return (Z@H@Z.conj().T)[0,1]
    E=np.eye(4)
    def herm(f):
        M=np.zeros((4,4),complex)
        for i in range(4):
            for j in range(4):
                # sesquilinear s(x,y) with f(x)=s(x,x): s(ei,ej) via polarization
                s=0
                for k,ph in enumerate([1,-1,1j,-1j]):
                    s+=ph*f(E[i]+ph*E[j]) 
                M[i,j]=s/4
        return M
    # Q is Hermitian form: Q(z)=z^* MQ z. P(z)=(ZHZ*)_{12} = sum Z1j H_jk conj(Z2k): sesquilinear B(z,z) with B(x,y)=sum x_{1j}H_jk conj(y_{2k})
    MQ=np.zeros((4,4),complex)
    for i in range(4):
        for j in range(4):
            v=0
            for k,ph in enumerate([1,-1,1j,-1j]):
                v+=np.conj(ph)*Qv(E[j]+ph*E[i])
            MQ[i,j]=v/4
    # P(z) = z^T-ish: P = sum_{jk} z_{(0,j)} H_jk conj(z_{(1,k)}) = conj(z)^T MP z  with MP[(1,k),(0,j)] = H_jk
    MP=np.zeros((4,4),complex)
    for j in range(2):
        for k in range(2):
            MP[2+k,j]=H[j,k]
    return MQ,MP,Qv,Pv
def best_mu(H):
    MQ,MP,Qv,Pv=forms(H)
    def f(m):
        mu=m[0]+1j*m[1]; M=MQ+np.conj(mu)*MP+mu*MP.conj().T
        return -np.linalg.eigvalsh(M).min()
    r=minimize(f,[0,0],method='Nelder-Mead',options=dict(xatol=1e-12,fatol=1e-14,maxiter=4000))
    return -r.fun, r.x, (MQ,MP,Qv,Pv)
if __name__=="__main__":
    rng=np.random.default_rng(0)
    # sanity of forms
    H=np.array([[2,0.7],[0.7,(1+0.49)/2]]); _,_,(MQ,MP,Qv,Pv)=best_mu(H)
    z=rng.standard_normal(4)+1j*rng.standard_normal(4)
    print('form check',np.vdot(z,MQ@z).real-Qv(z), np.vdot(z,MP@z)-Pv(z))
    for t in range(12):
        s=rng.uniform(-3,3); th=rng.uniform(0,np.pi); R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
        H=R@np.diag([np.exp(s),np.exp(-s)])@R.T
        v,m,_=best_mu(H)
        print('s %.2f th %.2f  max_mu min-eig %.3e  mu=(%.4f,%.4f)  H12=%.4f h1-h2=%.4f'%(s,th,v,m[0],m[1],H[0,1],H[0,0]-H[1,1]))
