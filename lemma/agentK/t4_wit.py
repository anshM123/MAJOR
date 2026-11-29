import numpy as np, klib, sys
for n in [4,5]:
    v=np.load(f'../agentJ/gdk_n{n}_d3.npy'); m=3**n
    p,q_,r,t=[v[i*m:(i+1)*m] for i in range(4)]
    w=np.array([p,-q_,r,-t])*np.sqrt(2)
    L2,G=klib.Lval(list(w),n,2.0)
    c1,c2,c3=klib.lam_terms()
    qs=[c.ravel()@G@c.ravel()/4 for c in (c1,c2,c3)]
    nrm=sum(np.sum(np.einsum('ij,ia,jb->ab',c,w,w)**2) for c in (c1,c2,c3))
    print(n,'q(a^b)=',(qs[0]+qs[1])/nrm,' q(S)=',qs[2]/nrm,' ratio=',(qs[0]+qs[1])/(-qs[2]))
    # Gram of w and singular values
    print('  Gram(w) eig', np.round(np.linalg.eigvalsh(w@w.T),4))
    a=(w[0]-1j*w[1])/np.sqrt(2); b=(w[2]-1j*w[3])/np.sqrt(2)
    for name,z in [('a',a),('b',b)]:
        T=z.reshape((3,)*n)
        sv=[np.round(np.linalg.svd(np.moveaxis(T,s,0).reshape(3,-1),compute_uv=False)/np.linalg.norm(z),3) for s in range(n)]
        print('  ',name,'|z^Tz|/|z|^2=',abs(z@z)/np.vdot(z,z).real, ' site svals', sv)
