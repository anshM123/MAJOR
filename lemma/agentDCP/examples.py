# DCP data on the user's exact examples and the CP counterexample. Vector-only (works up to n=6).
import torch, itertools, math, cmath
from dlib import *
def ket(word,dim=3):
    v=torch.zeros(dim**len(word),dtype=CD); idx=0
    for c in word: idx=idx*dim+c
    v[idx]=1; return v
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
def stats(X,Y,n,frameU=None):
    x,y,s=svdvec(X,Y)
    if frameU is not None: x=x@frameU; y=y@frameU
    S=(s**2).sum(); sv=s.to(CD)
    sl=(S2(x*sv,y,n)/S).item()
    M=dcp_block(x,y,n); e=torch.linalg.eigvalsh(M)
    b1,b2=M[0,0].real-1,M[1,1].real-1; g=M[0,1]
    a=S1(x[:,:1],y[:,:1],n); b=S1(x[:,1:],y[:,1:],n)
    t=s[0]**2*(b1-1+a); c=-g-t/(s[0]*s[1])
    S1C=S1(x*sv,y,n)
    return dict(n=n,s1=s[0].item(),s2=s[1].item(),ratio=(s[1]/s[0]).item(),slice=sl,beta1=b1.item(),beta2=b2.item(),gamma=complex(g),
                eig=e.tolist(),a=a.item(),b=b.item(),c=complex(c),t=t.item(),SCdef=((2*S-S1C)/S).item())
def show(name,d):
    print('%-28s n=%d s2/s1=%.4f slice=%.1e beta=(%.4f,%.4f) gamma=%s |g|=%.4f eigM=(%.4f,%.4f) a=%.4f b=%.4f c=%s t=%.4f (2S-S1)/S=%.4f'%(
        name,d['n'],d['ratio'],d['slice'],d['beta1'],d['beta2'],'%.4f%+.4fi'%(d['gamma'].real,d['gamma'].imag),abs(d['gamma']),d['eig'][0],d['eig'][1],d['a'],d['b'],'%.4f%+.4fi'%(d['c'].real,d['c'].imag),d['t'],d['SCdef']))
def onehot(n,i,base=0,hot=1):
    w=[base]*n; w[i]=hot; return w
def ex_abs1(n=4):   # ABSORPTION Sec.1, zb^dag + av^dag
    e=[ket(onehot(n,i,0,1)) for i in range(n)]; h=[ket(onehot(n,i,1,0)) for i in range(n)]
    z=(e[0]+e[1])/2**.5; a=(e[2]+e[3])/2**.5; b=(h[2]+h[3])/2**.5; v=-(h[0]+h[1])/2**.5
    return torch.stack([z,a],1),torch.stack([b,v],1)
def ex_abs1_thick(lam=.5,mu=.5):
    X,Y=ex_abs1(4); g=ket([2,2,2,2]); f=(ket([2,1,1,1])+ket([1,2,1,1])+ket([1,1,2,1])+ket([1,1,1,2]))/2
    X[:,0]=X[:,0]+lam*g; Y[:,0]=Y[:,0]+mu*f; return X,Y
def ex_skew(n=4):
    om=cmath.exp(2j*math.pi/n)
    e=[ket(onehot(n,i,0,1)) for i in range(n)]; h=[ket(onehot(n,i,1,0)) for i in range(n)]
    u=torch.tensor([1.0]*n,dtype=CD); w=torch.tensor([om**j for j in range(n)],dtype=CD)
    E=torch.stack(e,1); H=torch.stack(h,1)
    # M = u w^T - w u^T ; C = E M H^dag  => C = (E u)(H conj(w))^dag - (E w)(H conj(u))^dag ... careful: E M H^dag = E u (H w̄)^dag? (H M^T...) use M directly
    M=(torch.outer(u,w)-torch.outer(w,u))/n
    C=E@M@H.conj().T
    U,s,Vh=torch.linalg.svd(C); return U[:,:2]*s[:2].to(CD),Vh[:2].conj().T
def ex_K4(lam=0.,mu=0.):
    n=4; e=[ket(onehot(n,i,0,1)) for i in range(n)]; h=[ket(onehot(n,i,1,0)) for i in range(n)]
    u=[.5]*4; w=[x/50**.5 for x in (1,2,3,-6)]
    ue=sum(u[i]*e[i] for i in range(4)); we=sum(w[i]*e[i] for i in range(4)); uh=sum(u[i]*h[i] for i in range(4)); wh=sum(w[i]*h[i] for i in range(4))
    g=ket([2,2,2,2]); f=(ket([2,1,1,1])+ket([1,2,1,1])+ket([1,1,2,1])+ket([1,1,1,2]))/2
    return torch.stack([ue+lam*g,-we],1),torch.stack([wh+mu*f,uh],1)
def ex_F3():
    z=cmath.exp(2j*math.pi/9)
    def f(r):
        v=torch.zeros(81,dtype=CD)
        for a in range(3):
            for b in range(3): v+=z**(r*(3*a+b))*ket([a,b,(a+b)%3,(a+2*b)%3])/3
        return v
    return torch.stack([f(0),-f(1)],1),torch.stack([f(2),f(3)],1)
def ex_thick8(n=6,signs=('+','-','+','-')):
    al,be=3**.5/2,.5
    def ep(i,sg):
        v=torch.zeros(3**n,dtype=CD); s=1 if sg=='+' else -1
        return al*ket(onehot(n,i,0,1))+s*be*ket(onehot(n,i,0,2))
    def hp(i,sg):
        s=1 if sg=='+' else -1
        return al*ket(onehot(n,i,1,0))+s*be*ket(onehot(n,i,1,2))
    u=[1/n**.5]*n; w=[(-1)**i/n**.5 for i in range(n)]
    z=sum(u[i]*ep(i,signs[0]) for i in range(n)); a=sum(w[i]*ep(i,signs[1]) for i in range(n))
    b=sum(w[i]*hp(i,signs[2]) for i in range(n)); v=-sum(u[i]*hp(i,signs[3]) for i in range(n))
    return torch.stack([z,a],1),torch.stack([b,v],1)
def ex_pv(r=2.,s=1.,n=5):
    m=n-2
    def word2(i,j): return ket([i,j])
    hr=word2(0,1)+word2(1,0)+r*word2(2,2); hs=word2(0,1)+word2(1,0)+s*word2(2,2)
    u=sum(ket(onehot(m,i,0,1)) for i in range(m))/m**.5; v=sum(ket(onehot(m,i,1,0)) for i in range(m))/m**.5
    X1=torch.kron(hr,u); Y1=torch.kron(word2(1,1),ket([1]*m)); X2=-torch.kron(word2(0,0),ket([0]*m)); Y2=torch.kron(hs,v)
    return torch.stack([X1,X2],1),torch.stack([Y1,Y2],1)
def ex_tk2():
    z=(99**.5*ket([0,0])+ket([2,2]))/10; a=ket([1,1]); return torch.stack([z,-a],1),torch.stack([z,a],1)
def ex_cp(tau):
    from exact_cex_float import C_tau
    C=C_tau(tau); U,s,Vh=torch.linalg.svd(C); return U[:,:2]*s[:2].to(CD),Vh[:2].conj().T
EXAMPLES=[('ABS sec1 (n4)',ex_abs1,4),('ABS sec1 thick 1/2',ex_abs1_thick,4),('skew n4',lambda:ex_skew(4),4),('skew n5',lambda:ex_skew(5),5),
 ('K4 base',ex_K4,4),('K4 thick (1,1)',lambda:ex_K4(1,1),4),('K4 thick (3,0.5)',lambda:ex_K4(3,.5),4),('F3 saturated',ex_F3,4),
 ('thick n4 (+-+-)',lambda:ex_thick8(4),4),('thick n6 (+-+-)',lambda:ex_thick8(6),6),('thick n6 (++++)',lambda:ex_thick8(6,('+',)*4),6),
 ('PV sec1 r2 s1 n5',ex_pv,5),('PV sec1 r1 s.5 n5',lambda:ex_pv(1,.5),5),('TK n2 zz-aa',ex_tk2,2),
 ('CP cex tau=.05',lambda:ex_cp(.05),3),('CP cex tau=.01',lambda:ex_cp(.01),3)]
if __name__=='__main__':
    for name,f,n in EXAMPLES:
        X,Y=f(); show(name,stats(X,Y,n))
