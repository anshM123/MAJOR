"""certified anchor-free planes via SS-block Ritz lower bounds (Ritz>1 => not an anchor)."""
import numpy as np, sys, time
from ss_block import *
s=float(sys.argv[1]); ns=[int(x) for x in sys.argv[2].split(',')]; M=int(sys.argv[3])
rng=np.random.default_rng(11)
for n in ns:
    T=tensors(n,s); h=n//2
    planes={f"D{h},D{h+1}":(h,h+1), f"D{h-1},D{h+1}":(h-1,h+1), f"D{h-2},D{h+2}":(h-2,h+2)}
    for name,(k1,k2) in planes.items():
        vals=[]
        for th in np.linspace(0,np.pi,M,endpoint=False):
            c=np.zeros(n+1); c[k1]=np.cos(th); c[k2]=np.sin(th)
            MS,RS,F=ss_pencil(n,s,c,T=T); vals.append(ritz(MS,RS,F)[1].max())
        print(f"s={s} n={n} plane span({name}): min_theta SS-Ritz top = {min(vals):.4f}  (anchor-free certified: {min(vals)>1})",flush=True)
    # random symmetric (Haar on Sym^n C^2) vectors
    vals=[]
    for t in range(20):
        c=rng.normal(size=n+1)+1j*rng.normal(size=n+1)
        MS,RS,F=ss_pencil(n,s,c,T=T); vals.append(ritz(MS,RS,F)[1].max())
    vals=np.array(vals)
    print(f"s={s} n={n} 20 Haar-random symmetric v: SS-Ritz top min/median/max = {vals.min():.3f}/{np.median(vals):.3f}/{vals.max():.3f}; certified non-anchors: {(vals>1).sum()}/20",flush=True)
