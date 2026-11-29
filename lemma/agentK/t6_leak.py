import numpy as np, itertools
np.set_printoptions(precision=4, suppress=True, linewidth=150)
for n in [4,5]:
    z=np.load(f'zero_n{n}.npy'); m=3**n; a=z[:m]; res=z[m:]
    v=np.load(f'../agentJ/gdk_n{n}_d3.npy'); p,q_,r,t=[v[i*m:(i+1)*m] for i in range(4)]
    A=p+1j*q_; Bv=r+1j*t
    # local bases: site support of a
    T=a.reshape((3,)*n); Us=[]
    for s in range(n):
        M=np.moveaxis(T,s,0).reshape(3,-1); U,sv,_=np.linalg.svd(M); Us.append(U)  # columns: support(2 or 1) then leak
    def tobasis(x):
        X=x.reshape((3,)*n)
        for s in range(n): X=np.moveaxis(np.tensordot(Us[s].conj().T,np.moveaxis(X,s,0),axes=1),0,s)
        return X
    for name,x in [('a',a),('res',res),('A-perp',A-np.vdot(a,A)*a/1),('B-perp',Bv-np.vdot(a,Bv)*a)]:
        X=tobasis(x/np.linalg.norm(x)); out=[]
        for U in itertools.product([0,1],repeat=n):
            # leak: index 2 at sites with U=1 (site0: support index 0, leak indices 1,2 ; others leak 2)
            sl=tuple((slice(2,3) if u else slice(0,2)) if s>0 else (slice(1,3) if u else slice(0,1)) for s,u in enumerate(U))
            w=np.sum(abs(X[sl])**2)
            if w>1e-6: out.append((''.join(map(str,U)),round(w,5)))
        print(n,name,out)
