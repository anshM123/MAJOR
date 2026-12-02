import sys; sys.path.insert(0,".")
import numpy as np; from pl import *
rng=np.random.default_rng(1); d=3
for trial in range(3):
    U0,U1,V0,V1=[rnd(d,rng) for _ in range(4)]
    A=np.outer(U0.ravel(),V0.ravel().conj()); B=np.outer(U1.ravel(),V1.ravel().conj())
    z=zeta(U0,U1,V0,V1); E0=Ediag(U0,V0)
    # polarisation check: ell_S(A+lam B) = ell(A)+ell(B)+2Re(lam zeta)
    lam=np.exp(1j*rng.uniform(0,6.3))
    for S in ['A','B','AB','F']:
        lhs=ell(A+lam*B,d,S); rhs=ell(A,d,S)+ell(B,d,S)+2*(lam*z[S]).real
        print(S, abs(lhs-rhs), abs(ell(A,d,S)-E0[S]))
    s=np.linalg.svd(A+lam*B,compute_uv=False)
    print('s1s2',s[0]*s[1], np.sqrt(gram(U0,U1)*gram(V0,V1)))
    print('DA^2+DB^2 vs gram', DAsq(U0,U1)+DBsq(U0,U1), gram(U0,U1))
