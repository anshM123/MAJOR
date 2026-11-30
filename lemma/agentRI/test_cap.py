import itertools, numpy as np, rep3 as R
for N in (2,3):
    rng=np.random.default_rng(N)
    Q,_=np.linalg.qr(rng.standard_normal((3**N,2))+1j*rng.standard_normal((3**N,2)))
    Pi=Q@Q.conj().T
    md=R.Rep3(N); Tsum=np.zeros(md.M,complex); cnt=np.zeros(md.M)
    for taus in itertools.product(R.PERMS, repeat=N):
        k=md.vec(md.counts_of(taus)); Tsum[k]+=R.T_explicit(Pi,N,taus); cnt[k]+=1
    T=(Tsum/cnt).real
    Mt=md.trace3_matrix()
    bl=md.blocks()
    mins=[]; minz=[]
    for mu,C,info in bl:
        B=np.tensordot(C,Mt@T-T,axes=([2],[0])); B=(B+B.T)/2
        mins.append((np.linalg.eigvalsh(B).min(), info))
        Bz=np.tensordot(C,T,axes=([2],[0])); minz.append(np.linalg.eigvalsh((Bz+Bz.T)/2).min())
    print(N, 'min cap eig', min(mins), 'min Z eig', min(minz))
