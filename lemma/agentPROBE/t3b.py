import sys, torch, re; sys.path.insert(0,'.'); from plib import *
exec(open('t3.py').read().split("print('points:'")[0])   # reuse loader
rows=torch.load('t3_rows.pt'); key={(r[0],i) for i,r in enumerate(rows)}
for i,(src,n,C) in enumerate(pts):
    r=rows[i]
    if not (r[5]==9 and r[8]<0 and r[4]<1e-2): continue
    U,V,S=range_basis(C,r=None)
    loc=[flat_rank(list(U),n,(k,)) for k in range(n)]; locc=[flat_rank(list(V),n,(k,)) for k in range(n)]
    sv=(S[:2]/S[0]).tolist()
    # pair-trace norms (slice check) and S1 ratio
    nr=S.pow(2).sum(); T=C.reshape([3]*(2*n))
    s1=sum(torch.sum(torch.abs(torch.diagonal(T,dim1=k,dim2=n+k).sum(-1))**2).item() for k in range(n))/nr.item()
    print(f"{src:50s} n={n} q1/2={r[4]:.2e} q2/5={r[3]:.4f} sv2/sv1={sv[1]:.3f} S1/|C|^2={s1:.4f} local ranks range={loc} corange={locc} slack={r[8]:.2f}")
