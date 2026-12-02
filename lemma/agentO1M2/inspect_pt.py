import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=150)
def schmidt(v): return np.linalg.svd(v.reshape(2,2), compute_uv=False)
def canon(vs):
    # fix global phases: make largest component real positive
    out=[]
    for v in vs:
        i=np.argmax(abs(v)); out.append(v*np.exp(-1j*np.angle(v[i])))
    return out
f=sys.argv[1]; t=float(sys.argv[2])
vs=canon(list(np.load(f)))
q=Q(*vs,2,2,t)
for n,v in zip(['phi0','phi1','chi0','chi1'],vs): print(n, v, 'schmidt', schmidt(v))
print('overlaps |<phi0|phi1>|',abs(np.vdot(vs[0],vs[1])),' |<chi0|chi1>|',abs(np.vdot(vs[2],vs[3])),' |<phi0|chi0>|',abs(np.vdot(vs[0],vs[2])),' |<phi1|chi1>|',abs(np.vdot(vs[1],vs[3])))
for k in ['aZ','B','Bp','e00','e11','e01','e10','gap','gapP1','gapPk']: print(k, float(np.real(q[k])))
print('piU',q['piU'].real,' piV',q['piV'].real)
