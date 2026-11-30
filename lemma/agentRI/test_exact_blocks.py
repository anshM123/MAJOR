import itertools, numpy as np, rep3 as R, exact_blocks as EB, algblocks as AB, walled as W
N=3
md=R.Rep3(N)
rng=np.random.default_rng(4)
Q,_=np.linalg.qr(rng.standard_normal((3**N,2))+1j*rng.standard_normal((3**N,2))); Pi=Q@Q.conj().T
Ts=np.zeros(md.M,complex); cnt=np.zeros(md.M)
for taus in itertools.product(R.PERMS, repeat=N):
    k=md.vec(md.counts_of(taus)); Ts[k]+=R.T_explicit(Pi,N,taus); cnt[k]+=1
Tg=(Ts/cnt).real
Trand=rng.standard_normal(md.M)
maps=[md.conj_map(k) for k in range(6)]; inv=md.inv_map()
Trand=sum(Trand[mp] for mp in maps)/6; Trand=(Trand+Trand[inv])/2
Trand=sum(Trand[mp] for mp in maps)/6
def ev_exact(kind, T):
    eb=EB.ExactBlocks(N,kind); res={}
    for info,Mp in eb.blocks():
        s=len(Mp); B=np.zeros((s,s))
        for a in range(s):
            for b in range(s):
                for mon,c in Mp[a][b].to_dict().items():
                    B[a,b]+=float(c)*T[md.idx[tuple(mon)]]
        assert np.allclose(B,B.T,atol=1e-9*max(1,abs(B).max())),(kind,info)
        e=np.linalg.eigvalsh(B); res[info]=(int((e< -1e-9*max(1,abs(e).max())).sum()), e.min()/max(1e-300,abs(e).max()))
    return res
def ev_float(kind,T):
    if kind=='S3': bl=[(info[1],info[0],info[2],info[3]),C] if False else None
    if kind=='S3':
        out={}
        for mu,C,info in md.blocks():
            B=np.tensordot(C,T,axes=([2],[0])); e=np.linalg.eigvalsh((B+B.T)/2)
            out[(info[1],info[0],info[2],info[3])]=int((e<-1e-9*max(1,abs(e).max())).sum())
        return out
    maps=AB.site_maps(W.OPS_PT,W.cartan_pt()); P,bl=AB.sym_blocks(N,maps,6)
    perm=[md.idx[tuple(n)] for n in P.mons[N]]
    out=[]
    for mu,C,info in bl:
        B=np.tensordot(C,T[perm],axes=([2],[0])); B=(B+B.conj().T)/2; e=np.linalg.eigvalsh(B)
        out.append(((info[0],)+tuple(sorted(info[1:3]))+(info[3],),int((e<-1e-9*max(1,abs(e).max())).sum())))
    return out
for kind in ('S3','PT'):
    eg=ev_exact(kind,Tg); er=ev_exact(kind,Trand)
    print(kind,'genuine: max #neg',max(v[0] for v in eg.values()),'min rel eig',min(v[1] for v in eg.values()))
    fr=ev_float(kind,Trand)
    if kind=='S3':
        print('  random inertia match', all(fr[k]==er[k][0] for k in er), len(er), len(fr))
    else:
        a=sorted(((k[0],)+tuple(sorted(k[1:3]))+(k[3],),v[0]) for k,v in er.items()); b=sorted(fr)
        print('  random inertia multiset match', a==b, len(a), len(b))
