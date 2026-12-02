import sys; sys.path.insert(0,'.')
import numpy as np, o1lib as L, rq
rng=np.random.default_rng(1); t=2/3
for m in [1,2,3,4]:
    for real in [True, False]:
        vs=[L.randstate(m,2,rng) for _ in range(4)]
        if real: vs=[np.real(v)/np.linalg.norm(np.real(v)) for v in vs]
        q=L.quantities(*[np.asarray(v,complex) for v in vs],m,2,t)
        zb=rq.Z_bilinear([np.conj(vs[0]),vs[1],vs[2],np.conj(vs[3])],m,t)
        Y=rq.Y_all([np.conj(vs[0]),vs[1],vs[2],np.conj(vs[3])],m,t)
        pc=L.popcount(m)
        zy=sum(t**pc[C]*Y[C] for C in range(1<<m))
        print(m,real, abs(q['Z']-zb), abs(q['Z']-zy))
