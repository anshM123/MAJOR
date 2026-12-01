"""LB(GHZ3+)/mu3 = (10/9) <E2(d_U,beta_U)>_w - 13/27 using the grid envelope (bilinear interpolation in (m,u)).
Also GHZ3-:  b_i/(15 mu3) = (1/3)(1-4/9) = 5/27 ... computed generally: beta3 = (0.2+0.16 tau)/1.08."""
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentSTI')
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from sti import haar_pairs
f=sys.argv[1] if len(sys.argv)>1 else 'grid2_pass1.npz'
G=np.load(f,allow_pickle=True); MS,US=G['MS'],G['US']
rng=np.random.default_rng(0); x,y=haar_pairs(400000,rng)
def contr(alpha,beta):
    a=alpha*x[:,0].conj()*y[:,0]; b=beta*x[:,1].conj()*y[:,1]
    A=abs(a)**2;B=abs(b)**2;w=A+B; m=np.maximum(A,B)/w; tau=abs(a+b)**2/w
    lo=(np.sqrt(m)-np.sqrt(1-m))**2; span=4*np.sqrt(m*(1-m))
    u=np.where(span>1e-12,(tau-lo)/np.maximum(span,1e-12),0.5); u=np.clip(u,0,1)
    return w,m,u,tau
for sign,name in [(1,'GHZ3+'),(-1,'GHZ3-')]:
    w,m,u,tau=contr(1,sign); tau3=abs(1+sign)**2/2
    beta3=(0.2+0.16*tau3)/1.08; true=5-6*beta3
    line='%s R3/mu3=%.4f beta3=%.4f'%(name,true,beta3)
    for mode in ['eq','mean','max','min']:
        I=RegularGridInterpolator((MS,US),G['E_'+mode]); E=I(np.c_[m,u])
        Ew=(w*E).sum()/w.sum()
        line+='\n   %-5s <E2>_w=%.4f  LB/mu3=%.4f   (need <E2>_w >= %.4f for target)'%(mode,Ew,(10/9)*Ew-beta3,(1+beta3)*0.9)
    Rt=5/3+4*tau/3; line+='\n   exact-R check <R2/mu2>_w=%.4f -> %.4f'%((w*Rt).sum()/w.sum(),(10/9)*(w*Rt).sum()/w.sum()-beta3)
    print(line)
