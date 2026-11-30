import sys, glob, itertools, math, torch, collections; sys.path.insert(0,'.'); from plib import *
torch.set_num_threads(3)
L='/home/user/MAJOR/lemma/'
def emb(C, n, d):
    """embed d-level (d<=3) operator into qutrits"""
    if d==3: return C
    T=C.reshape([d]*(2*n)); Z=torch.zeros([3]*(2*n),dtype=C.dtype); Z[tuple([slice(0,d)]*(2*n))]=T; return Z.reshape(3**n,3**n)
def from_p(p):
    N=p.shape[1]
    if p.shape[2]==2 and p.shape[0]==4: return lowrank(p,N)
def nd(N):
    for d in (3,2):
        n=round(math.log(N)/math.log(d))
        if d**n==N: return n,d
    return None,None
pts=[]
def add(src,C):
    C=C.to(torch.complex128); n,d=nd(C.shape[0])
    if n is None or d not in (2,3) or n<2: return
    pts.append((src,n,emb(C,n,d)))
for f in sorted(glob.glob(L+'agentS22/*.pt')):
    x=torch.load(f,weights_only=False); xs=x if isinstance(x,list) else [x]
    for p in xs:
        if torch.is_tensor(p) and p.dim()==3 and p.shape[0]==4: add('S22:'+f.split('/')[-1],from_p(p))
for f in sorted(glob.glob(L+'agentTFP/*.pt')):
    x=torch.load(f,weights_only=False)
    for o in x:
        p=o['p'] if isinstance(o,dict) else o
        if torch.is_tensor(p) and p.shape[0]==4:   # TFP layout: z,b,a,v with C = z b^H + a v^H
            z=torch.complex(p[0,:,0],p[0,:,1]); b=torch.complex(p[1,:,0],p[1,:,1]); a=torch.complex(p[2,:,0],p[2,:,1]); v=torch.complex(p[3,:,0],p[3,:,1])
            add('TFP:'+f.split('/')[-1],torch.outer(z,b.conj())+torch.outer(a,v.conj()))
for f in sorted(glob.glob(L+'agentDCP/pts/*.pt')):
    x=torch.load(f,weights_only=False)
    if torch.is_tensor(x) and x.dim()==2: add('DCP:'+f.split('/')[-1],x)
    elif isinstance(x,tuple):
        X,Y=x; add('DCP:'+f.split('/')[-1], X@Y.conj().T if X.dim()==2 else torch.outer(X,Y.conj()))
print('points:',len(pts), collections.Counter((s.split(':')[0],n) for s,n,_ in pts),flush=True)
rows=[]
for src,n,C in pts:
    U,V,S=range_basis(C,r=None); rk=len(U); nr=S.pow(2).sum()
    qa=(q(C,n,.4)/nr).item(); qb=(q(C,n,.5)/nr).item()
    prs=list(itertools.combinations(range(n),2))
    fr=[flat_rank(list(U),n,B) for B in prs]; fc=[flat_rank(list(V),n,B) for B in prs]
    sl=thmG_slack(list(U),n)[0] if n<=6 else float('nan')
    rows.append((src,n,rk,qa,qb,min(fr),max(fr),min(fc),sl))
    print(f"{src:55s} n={n} rk={rk} q2/5={qa:.4f} q1/2={qb:.4f} pairrank(range) min={min(fr)} max={max(fr)} corange min={min(fc)} slackG={sl:.3f}",flush=True)
torch.save(rows,'t3_rows.pt')
mid=[r for r in rows if r[5]==9 and r[8]<0]
print('\nTOTAL',len(rows),' rank-2:',sum(r[2]<=2 for r in rows),' all-pairs-rank-9 (range):',sum(r[5]==9 for r in rows),' slack<0:',sum(r[8]<0 for r in rows),' MIDDLE (both):',len(mid))
print('middle by source:',collections.Counter((r[0].split(':')[0],r[1]) for r in mid))
print('middle also corange all rank 9:',sum(r[7]==9 for r in mid))
