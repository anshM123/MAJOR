import numpy as np, itertools, klib, sys
np.set_printoptions(precision=4, suppress=True, linewidth=160)
for n in [4,5,6]:
    dims=[3]+[2]*(n-1); m=3*2**(n-1)
    p=np.load(f'oneq_n{n}.npy'); w=p.reshape(4,m)
    N,S=klib.parts_mix(p,dims); print('n',n,'ratio',N/-S)
    a=(w[0]-1j*w[1])/np.sqrt(2); b=(w[2]-1j*w[3])/np.sqrt(2)
    # zero: b ~ lam a  or a ~ lam b ; use 2x2 complex Gram
    Gm=np.array([[np.vdot(a,a),np.vdot(a,b)],[np.vdot(b,a),np.vdot(b,b)]])
    ev,U=np.linalg.eigh(Gm); print('  complex Gram eig',ev)
    big=U[:,1]; z0=big[0]*a+big[1]*b; z0/=np.linalg.norm(z0)
    T=z0.reshape(3,-1); u_,s_,vh=np.linalg.svd(T); print('  site0 sv',s_[:3], ' v^Tv',abs(u_[:,0]@u_[:,0]))
    X=vh[0].conj(); ph=np.sqrt(X@X); X=X/ph*abs(ph); print('  |X^TX|',abs(X@X),' imag norm after phase',np.linalg.norm(X.imag))
    Xr=X.real.reshape((2,)*(n-1))
    for r in range(1,n-1):
        for K in itertools.combinations(range(n-1),r):
            Kc=[s for s in range(n-1) if s not in K]
            M=np.transpose(Xr,list(K)+Kc).reshape(2**r,-1); sv=np.linalg.svd(M,compute_uv=False)
            if r<= (n-1)//2: print('   cut',K,'schmidt',np.round(sv**2,4))
