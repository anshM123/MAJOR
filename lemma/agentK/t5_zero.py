import numpy as np, klib, sys
sys.path.insert(0,'../agentD'); from lib import Q_def
np.set_printoptions(precision=4, suppress=True, linewidth=150)
for n in [4,5]:
    v=np.load(f'../agentJ/gdk_n{n}_d3.npy'); m=3**n
    p,q_,r,t=[v[i*m:(i+1)*m] for i in range(4)]
    a=p+1j*q_; b=r+1j*t
    # best lambda with b ~ lambda a
    lam=np.vdot(a,b)/np.vdot(a,a); res=b-lam*a
    print(n,'lam=',lam,' |b-lam a|/|b|=',np.linalg.norm(res)/np.linalg.norm(b))
    a=a/np.linalg.norm(a)
    T=a.reshape(3,-1); U,s,Vh=np.linalg.svd(T); vv=U[:,0]; X=Vh[0].conj()*s[0]
    print(' site0 vec',vv, ' v^Tv=',vv@vv)
    # local bases of X per site
    XT=X.reshape((3,)*(n-1))
    for s_ in range(n-1):
        M=np.moveaxis(XT,s_,0).reshape(3,-1); rho=M@M.conj().T
        print('  site',s_+1,'rho eig',np.round(np.linalg.eigvalsh(rho),4), ' |Tr rho rho^T|',abs(np.trace(rho@rho.T)))
    print(' Q^-(X) [Q_def]=',Q_def(X/np.linalg.norm(X),n-1), ' X^TX=',X@X)
    print(' residual direction overlaps: |<a,res>|',abs(np.vdot(a,res))/np.linalg.norm(res))
    np.save(f'zero_n{n}.npy',np.concatenate([a,res/np.linalg.norm(res)]))
