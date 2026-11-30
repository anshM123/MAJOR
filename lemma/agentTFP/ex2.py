import numpy as np
from analyse import analyse, onex, word
print("== sec1 (n=4)")
n=4
e=[word([1 if j==i else 0 for j in range(n)]) for i in range(n)]; h=[word([0 if j==i else 1 for j in range(n)]) for i in range(n)]
z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
o=analyse(z,b,a,v,4); print('  L',np.round(o['L'],4),'edges',o['edges'])
print("== n=2 example of Addendum 18")
z=(np.sqrt(99)*word([0,0])+word([2,2]))/10; a=word([1,1])
o=analyse(z,z,a,-a,2); print('  L',o['L'])
print("== one-excitation family, random orthonormal u,w")
rng=np.random.default_rng(1)
for n in (4,5,6):
    Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
    o=analyse(*onex(Q[:,0],Q[:,1]),n)
