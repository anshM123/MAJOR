import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *
rng=np.random.default_rng(0)
for nm in FAMS:
    U,V=fam(nm); ga=gall(U,V)
    print(f"{nm:8s}", {''.join(map(str,S)) or 'e':round(ga[S],4) for S in SUBS}, 'G3sum', round(sum(ga.values()),6))
vals=[G3(*rand_frame(rng)) for _ in range(200)]
print('random min G3 (incl empty)',min(vals))
# LU invariance check
U,V=fam('F1'); U2,V2=lu(U,V,rng); print('LU', G3(U,V), G3(U2,V2))
