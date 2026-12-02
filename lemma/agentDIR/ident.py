import numpy as np
exec(open('fast.py').read().split("if __name__")[0])
rng=np.random.default_rng(3)
for n in [1,2]:
    D=3**n
    for t in range(3):
        C=(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))@(rng.standard_normal((2,D))+1j*rng.standard_normal((2,D)))
        Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T; Ww=Wp@Sg
        T=np.trace(Ww.conj().T@Lmap(U@U.conj().T,n)@Ww).real
        qs=[q_(U@M@Sg@Wp.conj().T,n) for M in [np.eye(2)]+sig]
        print(n,'q0..q3=',np.round(qs,4),' T=%.4f  sum=%.4f  q0+T? '%(T,sum(qs)))
