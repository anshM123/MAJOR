import numpy as np
from ballib import *
rng=np.random.default_rng(3)
def ghz(r):
    v=np.zeros(3**r); 
    for a in range(3): v[sum(a*3**i for i in range(r))]=1
    return v/np.sqrt(3)
print('== GHZ padding factor and click law (retention vs no-click weight W0)')
for r in [2,3,4,5,6,7,8]:
    g=ghz(r); G=np.outer(g,g); law=click_law(G,r)
    form=(2/3)*(1+(-.5)**r)+0.5**r/3
    print(' r=%d ratio=%.6f formula=%.6f  W0=Pr(K=0)=%.6f  Pr(K)='%(r,ratio(G,r),form,law[0]),np.round(law,4))
print('== flag constants h0,h1 (a,b,c)')
h0=np.eye(3).reshape(9)/np.sqrt(3); h1=np.roll(np.eye(3),1,axis=1).reshape(9)/np.sqrt(3)
A=np.outer(h0,h0);B=np.outer(h1,h1);T=np.outer(h0,h1)
print(' a=',b_form(A,A,2),' b=',b_form(A,B,2),' c=',b_form(T,T,2), ' law of h0h0*',np.round(click_law(A,2),4),' law of h0h1*',np.round(click_law(T,2),4))
print('== per-site click prob of random rank-2 PSD and projectors (should be >= 1/9)')
def site_click(C,n,s):
    T=C.reshape((3,)*(2*n)); tr=np.trace(T,axis1=s,axis2=n+s)
    return np.linalg.norm(tr)**2/(3*np.linalg.norm(C)**2)
mn=1
for t in range(200):
    n=3; Z=rng.normal(size=(27,2))+1j*rng.normal(size=(27,2)); s=rng.random(2)
    C=Z@np.diag(s)@Z.conj().T
    mn=min(mn,min(site_click(C,n,k) for k in range(n)))
print(' min over 200 random PSD rank-2, n=3:',mn,' (1/9=%.6f)'%(1/9))
# non-PSD can go to 0
C=np.kron(np.array([[0,1,0],[0,0,0],[0,0,0]]),np.eye(9)[:, :]*0+np.diag([1,1]+[0]*7))
print(' non-PSD example |0><1| x P: site-1 click',site_click(C,3,0))
print('== 3-branch click-free flag dilation identity: Pi=sum_ab L_a L_b^dag x |a^k><b^k|')
n=2;k=3
for t in range(3):
    Ls=[]
    Z=rng.normal(size=(9*3,2))+1j*rng.normal(size=(27,2)); Q,_=np.linalg.qr(Z)
    Ls=[Q[9*a:9*a+9,:] for a in range(3)]   # sum L_a^dag L_a = I
    V=sum(np.kron(Ls[a],np.eye(3**k)[:,sum(a*3**i for i in range(k))].reshape(-1,1)) for a in range(3))
    Pi=V@V.conj().T
    lhs=q(Pi,n+k)
    off=sum(q(Ls[a]@Ls[b].conj().T,n) for a in range(3) for b in range(3) if a!=b)
    dia=sum(b_form(Ls[a]@Ls[a].conj().T,Ls[c]@Ls[c].conj().T,n)*( (0.5**k-(-0.5)**k if a==c else 0)+(-0.5)**k) for a in range(3) for c in range(3))
    print(' q(Pi)=%.10f  offdiag+diag=%.10f   offdiag share of norm %.4f'%(np.real(lhs),np.real(off+dia),sum(np.linalg.norm(Ls[a]@Ls[b].conj().T)**2 for a in range(3) for b in range(3) if a!=b)/2))
