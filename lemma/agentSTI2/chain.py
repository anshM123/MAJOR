"""GHZ chain recursion for the strongest (d,beta)-induction.
On GHZ_n(a,b) (|a|^2=m, |a+b|^2=tau, normalised):  R_n/mu_n = 5 - 6 beta_n, beta_n = (0.6^{n-1} + (-0.4)^{n-1}(tau-1))/(15 mu_n)  [PROVED].
Loss l_n(pt) = (5 - 6beta_n(pt)) - Y_n(pt), Y_n = upper bound on the best propagatable profile at pt:
   Y_2 = E_2 (witness envelope, grid2),
   Y_n = min( E_n (witness grid, if available),  LB_n(GHZ_n(pt)) ),
   LB_n(GHZ_n(pt)) = (5 - 6beta_n) - (10/9) <l_{n-1}(pt_U)>_w   (identity 12, contractions GHZ_{n-1}(a x0* y0, b x1* y1)).
"""
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentSTI')
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from sti import haar_pairs
S=0.4
def mu(n): return 0.6**n/3
def beta(n,tau): return (0.6**(n-1)+(-S)**(n-1)*(tau-1))/(15*mu(n))
def tauG(m,u): return (np.sqrt(m)-np.sqrt(1-m))**2+u*4*np.sqrt(m*(1-m))
rng=np.random.default_rng(1); X,Yv=haar_pairs(20000,rng)
g0=X[:,0].conj()*Yv[:,0]; g1=X[:,1].conj()*Yv[:,1]
def contr_pts(m,tau):
    A=np.sqrt(m); B=np.sqrt(1-m); c=(tau-1)/(2*A*B) if B>0 else 1.0
    b=B*np.exp(1j*np.arccos(np.clip(c,-1,1)))
    a_=A*g0; b_=b*g1; w=abs(a_)**2+abs(b_)**2; mm=np.maximum(abs(a_)**2,abs(b_)**2)/w; tt=abs(a_+b_)**2/w
    lo=(np.sqrt(mm)-np.sqrt(1-mm))**2; sp=4*np.sqrt(mm*(1-mm)); uu=np.clip(np.where(sp>1e-12,(tt-lo)/np.maximum(sp,1e-12),.5),0,1)
    return w,mm,uu,tt
MF=np.linspace(0.5,1,21); UF=np.linspace(0,1,21)
def inherit(ell):  # ell: interpolator on (m,u) -> returns (10/9)<ell>_w on fine grid
    L=np.zeros((21,21))
    for i,m in enumerate(MF):
        for j,u in enumerate(UF):
            w,mm,uu,_=contr_pts(m,tauG(m,u)); L[i,j]=(10/9)*(w*ell(np.c_[mm,uu])).sum()/w.sum()
    return L
def report(n,ell_fn,mode):
    out=[]
    for name,tau in [('GHZ%d+'%n,2.0),('GHZ%d-'%n,0.0)]:
        w,mm,uu,_=contr_pts(0.5,tau); L=(10/9)*(w*ell_fn(np.c_[mm,uu])).sum()/w.sum()
        tr=5-6*beta(n,tau); out.append('%s: R/mu=%.4f  LB/mu<=%.4f (inherited loss %.4f)'%(name,tr,tr-L,L))
    print('  n=%d [%s] '%(n,mode)+' ; '.join(out))
if __name__=='__main__':
    use_fresh = len(sys.argv)>1
    G2=np.load('grid2_pass2.npz' if __import__('os').path.exists('grid2_pass2.npz') else 'grid2_pass1.npz',allow_pickle=True)
    G3=np.load('grid3.npz',allow_pickle=True) if use_fresh else None
    for mode in ['max','mean','min']:
        ell2=np.array([[5-6*beta(2,tauG(m,u)) for u in G2['US']] for m in G2['MS']])-G2['E_'+mode]
        fn=RegularGridInterpolator((G2['MS'],G2['US']),ell2)
        report(3,fn,mode)
        for n in range(3,16):
            Linh=inherit(fn)
            ell=Linh.copy()
            if n==3 and G3 is not None and ('E_'+mode) in G3:
                fresh=np.array([[5-6*beta(3,tauG(m,u)) for u in G3['US']] for m in G3['MS']])-G3['E_'+mode]
                fr=RegularGridInterpolator((G3['MS'],G3['US']),fresh)(np.array([[m,u] for m in MF for u in UF])).reshape(21,21)
                ell=np.maximum(Linh,fr)
                print('  n=3 [%s] fresh-loss range %.3f..%.3f, inherited %.3f..%.3f'%(mode,fr.min(),fr.max(),Linh.min(),Linh.max()))
            fn=RegularGridInterpolator((MF,UF),ell)
            report(n+1,fn,mode)
