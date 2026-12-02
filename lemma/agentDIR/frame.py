import numpy as np, itertools
from scipy.optimize import minimize
rng=np.random.default_rng(0); s=0.4; r=0.6
def Lmap(Y,n):
    T=Y.reshape([3]*(2*n))
    for i in range(n):
        tr=np.trace(T,axis1=i,axis2=n+i)          # remove site i
        tr=np.expand_dims(np.expand_dims(tr,i),n+i)
        I=np.eye(3).reshape([1]*i+[3]+[1]*(n-1-i)+[1]*i+[3]+[1]*(n-1-i))
        T=tr*I - s*T
    return T.reshape(3**n,3**n)
def qform(U,W,n,rev=False):
    tot=0
    for a in range(2):
        for b in range(2):
            Y=np.outer(U[:,a],U[:,b].conj()) if rev else np.outer(U[:,b],U[:,a].conj())
            tot+=W[:,b].conj()@Lmap(Y,n)@W[:,a]
    return tot.real
def unitary(p):
    H=np.array([[p[0],p[1]+1j*p[2]],[p[1]-1j*p[2],p[3]]]); w,v=np.linalg.eigh(H)
    return v@np.diag(np.exp(1j*w))@v.conj().T
def test(C,n,starts=30):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=(Vh[:2].conj().T)*S[:2]
    N=np.sum(abs(C)**2); mu=r**n/3
    q=qform(U,W,n); 
    best=min(minimize(lambda p: qform(U@unitary(p),W@unitary(p),n,True),rng.standard_normal(4),method='Nelder-Mead').fun for _ in range(starts))
    return q/N/mu, best/N/mu, (q+2*mu*N-best)/N/mu
def ket(n,*a):
    v=np.zeros(3**n); idx=0
    for x in a: idx=idx*3+x
    v[idx]=1; return v
for n in [2,3]:
    # sanity: q vs direct
    C=rng.standard_normal((3**n,3**n))@np.diag([1,1]+[0]*(3**n-2))@rng.standard_normal((3**n,3**n))
    fams={}
    e=[ket(n,*([0]*n))]
    P=np.zeros((3,3));P[0,0]=P[1,1]=1
    Z=np.zeros((3,3));Z[0,0]=1
    eq=P
    for _ in range(n-1): eq=np.kron(eq,Z)
    fams['equality']=eq
    th=0.7; a=np.array([1,0,0.]); b=np.array([np.cos(th),np.sin(th),0])
    tilt=np.kron(P,np.outer(a,b))
    for _ in range(n-2): tilt=np.kron(tilt,Z)
    fams['tilted']=tilt
    g0=ket(n,*([0]*n)); g1=ket(n,*([1]*n))
    fams['GHZ+']=np.outer(g0,g0)+np.outer(g1,g1); fams['GHZ-']=np.outer(g0,g0)-np.outer(g1,g1)
    for k in range(4):
        X=rng.standard_normal((3**n,2))+1j*rng.standard_normal((3**n,2)); Y=rng.standard_normal((3**n,2))+1j*rng.standard_normal((3**n,2))
        fams[f'rand{k}']=X@Y.conj().T
    if n==3:
        u=25*ket(3,0,0,0)+ket(3,2,0,0)+ket(3,0,2,0)+5*ket(3,0,1,2); v=25*ket(3,1,1,1)+5*ket(3,2,0,1)+5*ket(3,0,2,1)+ket(3,1,1,2)
        aa=5*ket(3,0,0,0)+ket(3,0,1,1); bb=5*ket(3,1,1,1)+ket(3,0,0,1)
        fams['killer']=np.outer(u,aa)+np.outer(v,bb)
        x=10*ket(3,0,0,0)-ket(3,1,1,0); y=10*ket(3,1,0,0)-ket(3,0,0,2)-ket(3,2,1,1); fams['C10']=np.outer(x,x)+np.outer(y,y)
        A=np.array([1,0,0.]);B=np.array([0.5,np.sqrt(3)/2,0]); a3=np.kron(np.kron(A,A),A); b3=np.kron(np.kron(B,B),B)
        fams['GSCI']=np.outer(a3,a3)+np.outer(b3,b3)
    for name,C in fams.items():
        R,mq,sl=test(C,n)
        print(n,name,'R/mu=%.4f  min_V q\'/mu=%.4f  slack=%.4f'%(R,mq,sl),flush=True)
