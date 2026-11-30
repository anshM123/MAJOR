import sys, itertools, torch, time; sys.path.insert(0,'.'); from plib import *
torch.set_num_threads(3)
print("== near-minimisers of q_{n,2/5} (rank 2) ==")
for n in [3,4,5,6]:
    C=torch.load(f't1_n{n}_s0.4.pt')['q']; U,V,S=range_basis(C)
    sl,tot=thmG_slack(list(U),n); slc,_=thmG_slack(list(V),n)
    fr=[flat_rank(list(U),n,B) for B in itertools.combinations(range(n),2)]
    fc=[flat_rank(list(V),n,B) for B in itertools.combinations(range(n),2)]
    e1=[eps_J(list(U),n,(i,)) for i in range(n)]
    print(f"n={n} q/|C|^2={(q(C,n,.4)/S.pow(2).sum()).item():.5f} sv={[round(x,3) for x in (S[:2]/S[0]).tolist()]} (13/15)^n={(13/15)**n:.4f} 2*sum={2*tot:.4f} slack={sl:.4f} (co-range slack {slc:.4f}) eps1={[round(x,3) for x in e1]} pairrank range={fr} corange={fc}",flush=True)
print("== Haar-random planes ==")
for n in range(4,9):
    out=[]
    for sd in range(3 if n<8 else 2):
        g=torch.Generator().manual_seed(sd)
        Z=torch.randn(3**n,2,generator=g,dtype=torch.complex128); Qm,_=torch.linalg.qr(Z)
        t0=time.time(); sl,tot=thmG_slack(list(Qm.T),n); out.append(sl)
    # per-k breakdown for last sample
    br=[]
    for k in range(1,n+1):
        br.append(round(sum(0.4**k*eps_J(list(Qm.T),n,J) for J in itertools.combinations(range(n),k)),4)) if n<=7 else None
    print(f"n={n} (13/15)^n={(13/15)**n:.4f} slacks={[round(x,4) for x in out]} per-|J| 2-weighted terms/2={br} ({time.time()-t0:.1f}s/sample)",flush=True)
