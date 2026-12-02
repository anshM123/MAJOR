import sys; sys.path.insert(0,'.')
import numpy as np, o1lib as L, rq, itertools
t=2/3
for m in [2,3]:
    S=L.structured(m,2); names=list(S)
    best=(-9,None)
    for c in itertools.product(names,repeat=4):
        vs=[np.real(S[k]).astype(complex) for k in c]
        if any(np.linalg.norm(v)<1e-9 for v in vs): continue
        vs=[v/np.linalg.norm(v) for v in vs]
        q=L.quantities(*vs,m,2,t)
        Y=rq.Y_all([vs[0].conj(),vs[1],vs[2],vs[3].conj()],m,t); pc=L.popcount(m)
        Yr=sum(t**pc[C]*Y[C] for C in range(1,1<<m))
        g=abs(Yr)-np.sqrt(max(q['e00'].real,0)*max(q['e11'].real,0))
        if g>best[0]: best=(g,c,abs(Yr),q['e00'].real,q['e11'].real,Y[0].real, q['Z'].real)
    print(m,best)
