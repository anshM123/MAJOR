import sys, numpy as np, itertools
from bonlib import *
fn, n, d, m = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
z = np.load(fn); D = d**n
vs = [(z[2*k*D:(2*k+1)*D] + 1j*z[(2*k+1)*D:(2*k+2)*D]) for k in range(m)]
x = vs[0]/np.linalg.norm(vs[0]); y = (vs[1] if m==2 else vs[0]); y = y/np.linalg.norm(y)
print("value", val(x,y,n,d))
ov = overlaps(x,y,n,d)
for k in range(1,n+1):
    print(k, [round(ov[J],4) for J in itertools.combinations(range(n),k)])
mu = pattern_measure(x,y,n,d)
for k in range(n+1): print("mu level",k, round(sum(v for B,v in mu.items() if len(B)==k),5))
for J in [(i,) for i in range(n)]:
    print("spec x", J, np.round(np.linalg.eigvalsh(rdm(x,J,n,d)),4), "spec y", np.round(np.linalg.eigvalsh(rdm(y,J,n,d)),4))
