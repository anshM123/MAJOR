import itertools, numpy as np, rep3 as R, walled as W, algblocks as AB
N=2
rng=np.random.default_rng(3)
Q,_=np.linalg.qr(rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))); Pi=Q@Q.conj().T
md=R.Rep3(N); Tsum=np.zeros(md.M,complex); cnt=np.zeros(md.M); Tall={}
for taus in itertools.product(range(6), repeat=N):
    v=R.T_explicit(Pi,N,[R.PERMS[t] for t in taus]); Tall[taus]=v
    k=md.vec(md.counts_of([R.PERMS[t] for t in taus])); Tsum[k]+=v; cnt[k]+=1
T=(Tsum/cnt).real
kap=W.kappa()['ABC']
for name, ops, cart, mom in [('S3',W.OPS_S3,W.cartan_s3(),lambda taus: Tall[taus]),
                             ('PT',W.OPS_PT,W.cartan_pt(),lambda taus: Tall[taus]),
                             ('COV',W.OPS_PT,W.cartan_pt(),lambda taus: Tall[tuple(kap[t] for t in taus)])]:
    maps=AB.site_maps(ops,cart)
    P,bl=AB.sym_blocks(N,maps,6)
    # symmetric moment vector in P's monomial order
    mvec=np.zeros(P.size(N)); c2=np.zeros(P.size(N))
    for taus in itertools.product(range(6), repeat=N):
        n=[0]*6
        for t in taus: n[t]+=1
        i=P.index[N][tuple(n)]; mvec[i]+=mom(taus).real; c2[i]+=1
    mvec/=c2
    ev=[]
    for mu,C,info in bl:
        B=np.tensordot(C,mvec,axes=([2],[0])); assert np.allclose(B,B.conj().T,atol=1e-10),(name,info)
        ev+=list(np.repeat(np.linalg.eigvalsh(B),int(round(mu))))
    ev=np.sort(ev)
    # explicit: object Y and its twirl spectrum
    g=np.array([[np.trace(a@b) for b in ops] for a in ops]); gi=np.linalg.inv(g.T)
    Mt=np.zeros((6,)*N)
    for taus in itertools.product(range(6), repeat=N):
        n=[0]*6
        for t in taus: n[t]+=1
        Mt[taus]=mvec[P.index[N][tuple(n)]]
    c=np.einsum('ab,cd,bd->ac',gi,gi,Mt)
    Wm=sum(c[i,j]*np.kron(ops[i],ops[j]) for i in range(6) for j in range(6))
    e2=np.sort(np.linalg.eigvalsh((Wm+Wm.conj().T)/2))
    print(name,len(ev),'spec diff',abs(ev-e2).max(),'min eig',e2[0])
