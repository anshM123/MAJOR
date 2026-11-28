import sys; sys.path.insert(0,'.')
from ads3_label_graph import *
rng=np.random.default_rng(0)
n=5
P=random_config(rng,n,0.0)
P=random_config(rng,n,0.3)
print(P)
S,res,worst,sh,gam=run(P,n,'C0')
nm=lambda U:''.join('ABCDE'[i] for i in sorted(U))
for U in unions(n): print(nm(U), sorted(gam[U]))
for g,l in sh.items():
    print(g, [(''.join('ABCDE'[i] for i in W),round(x,3)) for W,x in l])
