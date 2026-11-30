import numpy as np, sys, time
from ss_block import *
ns=[int(x) for x in sys.argv[2].split(',')]
for s in [float(x) for x in sys.argv[1].split(',')]:
    out=[]
    for n in ns:
        T=tensors(n,s); MS,RS,F=ss_pencil(n,s,dicke_coeffs(n,n//2),T=T); ev,evd=ritz(MS,RS,F)
        out.append((n,evd.max(),ev.min()))
    print(f"s={s}: "+"  ".join(f"n={n}:{t:.3f}/{m:.3f}" for n,t,m in out),flush=True)
    r=[(out[i+1][1]/out[i][1])**(1/(out[i+1][0]-out[i][0])) for i in range(len(out)-1)]
    print("      per-site growth of top:", " ".join(f"{x:.4f}" for x in r),flush=True)
