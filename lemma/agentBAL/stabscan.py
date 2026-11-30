import numpy as np, itertools, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
p=3
def nullspace_mod3(A):
    A=A.copy()%3; m,n=A.shape; piv=[]; r=0
    for c in range(n):
        rows=[i for i in range(r,m) if A[i,c]%3]
        if not rows: continue
        i=rows[0]; A[[r,i]]=A[[i,r]]; A[r]=(A[r]*(1 if A[r,c]==1 else 2))%3
        for k in range(m):
            if k!=r and A[k,c]: A[k]=(A[k]-A[k,c]*A[r])%3
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]; basis=[]
    for f in free:
        v=np.zeros(n,int); v[f]=1
        for i,c in enumerate(piv): v[c]=(-A[i,f])%3
        basis.append(v)
    return np.array(basis)
def symp(b):
    J=np.zeros((2*b,2*b),int); J[:b,b:]=np.eye(b,dtype=int); J[b:,:b]=-np.eye(b,dtype=int); return J%3
def rank3(M):
    if len(M)==0: return 0
    return M.shape[1]-len(nullspace_mod3(np.array(M))) if True else 0
def span(G):
    k=len(G); out=[]
    for c in itertools.product(range(3),repeat=k):
        out.append((np.array(c)@G)%3)
    return np.array(out)
def wt(v,b): return np.count_nonzero((v[:b]%3)|(v[b:]%3))
def random_code(b):
    J=symp(b); G=[]
    while len(G)<b-1:
        if G:
            Ns=nullspace_mod3((np.array(G)@J)%3)
            v=(rng.integers(0,3,len(Ns))@Ns)%3
        else: v=rng.integers(0,3,2*b)
        if not v.any(): continue
        if rank3(np.array(G+[v]))==len(G)+1: G.append(v)
    G=np.array(G); N=nullspace_mod3((G@J)%3)  # normalizer, dim b+1
    return G,N
def eigs(G,N,b):
    S=span(G); Sset={tuple(x) for x in S}
    # pick two logical generators in N not in span S
    L=[]
    for v in N:
        cand=np.array(list(G)+L+[v])
        if rank3(cand)==len(cand): L.append(v)
        if len(L)==2: break
    lam={}
    wN=[wt(h,b) for h in span(N)]
    for a1 in range(3):
        for a2 in range(3):
            sh=(a1*L[0]+a2*L[1])%3
            tot=sum((-0.5)**(b-wt((s+sh)%3,b)) for s in S)
            lam[(a1,a2)]=3**(1-b)*tot
    return lam,min(w for w in wN if w>0), min(wt(h,b) for h in span(N) if tuple(h) not in Sset)
if __name__=='__main__':
    b=int(sys.argv[2]); trials=int(sys.argv[3])
    best=None
    for t in range(trials):
        G,N=random_code(b)
        lam,dN,dist=eigs(G,N,b)
        if dN<2: continue   # not strongly balanced
        tl=[lam[k] for k in lam if k!=(0,0)]
        rec=(min(tl),max(tl),lam[(0,0)],dist)
        if best is None or rec[0]>best[0]: best=rec
        if t<5 or rec[0]==best[0]: print('b=%d dist=%d traceless eigs [%.4f,%.4f] identity %.4f  Werner-ratio lam_I/lam_tl=%.3f'%(b,dist,rec[0],rec[1],rec[2],rec[2]/max(rec[1],1e-12)))
    print('BEST',b,best)
