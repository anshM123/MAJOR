import sys; sys.path.insert(0,'.')
import blib as B
m=int(sys.argv[1]); d=int(sys.argv[2]); t=eval(sys.argv[3]); st=sys.argv[4]; mode=sys.argv[5]; nr=int(sys.argv[6]) if len(sys.argv)>6 else 3
g,nm,top,vs,tm=B.adv(getattr(B,st),m,d,t,mode,nrand=nr,maxiter=300)
print(f'{st} {mode} m={m} d={d} t={t:.4f}: max gap {g:+.3e} from {nm}; top {[(a,float("%.3g"%b)) for a,b in top]} {tm:.0f}s',flush=True)
import numpy as np
if g>1e-7: np.save(f'cx_{st}_{mode}_m{m}_d{d}.npy', np.stack([v.reshape(-1) for v in vs]))
