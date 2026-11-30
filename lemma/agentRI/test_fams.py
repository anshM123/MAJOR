# evaluate all constraint families of solve_rep3 on genuine projectors (N=2,3): min block eigenvalues must be >= 0
import itertools, numpy as np, rep3 as R, walled as W, algblocks as AB
for N in (2,3):
    rng=np.random.default_rng(10+N)
    Q,_=np.linalg.qr(rng.standard_normal((3**N,2))+1j*rng.standard_normal((3**N,2))); Pi=Q@Q.conj().T
    md=R.Rep3(N); Tsum=np.zeros(md.M,complex); cnt=np.zeros(md.M)
    for taus in itertools.product(R.PERMS, repeat=N):
        k=md.vec(md.counts_of(taus)); Tsum[k]+=R.T_explicit(Pi,N,taus); cnt[k]+=1
    T=(Tsum/cnt).real; M=md.M
    maps=AB.site_maps(W.OPS_PT,W.cartan_pt()); Pw,wbl=AB.sym_blocks(N,maps,6)
    perm_idx=[md.idx[tuple(n)] for n in Pw.mons[N]]
    Pm=np.zeros((M,M)); 
    for i,j in enumerate(perm_idx): Pm[i,j]=1
    kap=W.kappa()['ABC']; Km=np.zeros((M,M))
    for i,n in enumerate(md.mons):
        c=[0]*6
        for k in range(6): c[kap[k]]+=n[k]
        Km[i,md.idx[tuple(c)]]=1
    cm=md.conj_map(2); Cj=np.zeros((M,M))
    for i in range(M): Cj[i,cm[i]]=1
    tr3=md.trace3_matrix(); tr0=Cj@tr3@Cj
    fams={'PT':Pm,'PTcap':Pm@(tr3-np.eye(M)),'COV':Pm@Km,'COVcap':Pm@Km@(tr0-np.eye(M))}
    for name,L in fams.items():
        mn=min(np.linalg.eigvalsh((lambda B:(B+B.conj().T)/2)(np.tensordot(C,L@T,axes=([2],[0])))).min() for mu,C,info in wbl)
        print(N,name,'min eig',mn)
