import numpy as np
exec(open('t8.py').read().split("def f(p)")[0].replace("n=int(sys.argv[1]); D=3**n; rng=np.random.default_rng(int(sys.argv[2])); mu=r**n/3","n=1;D=3;rng=None;mu=0"))
rng=np.random.default_rng(4)
for n_ in [1,2]:
    n=n_; D=3**n; mu=r**n/3
    for t in range(3):
        U,_=np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))
        X,Y=blockop(U); ev=np.linalg.eigvalsh(8*X-Y)/mu
        print(n,'lowest eigs of (8X-Y)/mu:',np.round(ev[:4],5),' lowest X/mu:',np.round(np.linalg.eigvalsh(X)[:2]/mu,4))
    # chain check on random C: T<=8q and q>=mu
    for t in range(3):
        C=(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))@(rng.standard_normal((2,D))+1j*rng.standard_normal((2,D)))
        Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Ww=Vh[:2].conj().T*S[:2]
        T=np.trace(Ww.conj().T@Lmap(U@U.conj().T,n)@Ww).real; q=q_(C,n)
        print('   T/q=%.4f'%(T/q))
