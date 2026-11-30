"""Haar planes, larger n: eps_J depends (in law) only on |J|; sample 2 random J per size, scale by binom(n,k)."""
import sys, itertools, math, random, torch, time; sys.path.insert(0,'.'); from plib import *
torch.set_num_threads(3)
def eps_fast(vecs, n, J):
    k=len(J); rest=[t for t in range(n) if t not in J]; dJ,dc=3**k,3**(n-k)
    Ms=[v.reshape([3]*n).permute(list(J)+rest).reshape(dJ,dc) for v in vecs]; e=0.0
    for a in range(2):
        for b in range(2):
            if dJ<=dc:
                R=Ms[a]@Ms[b].conj().T
                if a==b: R=R-torch.eye(dJ,dtype=R.dtype)/dJ
                val=torch.linalg.matrix_norm(R,ord=2).item()
            elif a==b:
                ev=torch.linalg.eigvalsh(Ms[a].conj().T@Ms[a]).real; val=max(ev.max().item()-1/dJ,1/dJ)
            else:
                Qa,Ra=torch.linalg.qr(Ms[a].conj().T); Qb,Rb=torch.linalg.qr(Ms[b].conj().T)
                val=torch.linalg.matrix_norm(Ra.conj().T@(Qa.conj().T@Qb)@Rb,ord=2).item()
            e=max(e,val)
    return e
random.seed(0)
for n in [int(a) for a in sys.argv[1:]]:
    t0=time.time(); g=torch.Generator().manual_seed(n)
    Z=torch.randn(3**n,2,generator=g,dtype=torch.complex128); Qm,_=torch.linalg.qr(Z); V=list(Qm.T); del Z
    tot=0.0; ek=[]
    for k in range(1,n+1):
        Js=[tuple(sorted(random.sample(range(n),k))) for _ in range(2)]
        e=sum(eps_fast(V,n,J) for J in Js)/2; ek.append(e); tot+=math.comb(n,k)*0.4**k*e
    G=(13/15)**n
    print(f"n={n} (13/15)^n={G:.4f} 2*sum~{2*tot:.4f} slack~{G-2*tot:.4f} ratio 2sum/(13/15)^n={2*tot/G:.3f} eps_k*3^(n/2)={[round(x*3**(n/2),2) for x in ek[:n//2]]} ({time.time()-t0:.0f}s)",flush=True)
