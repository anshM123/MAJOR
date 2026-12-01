import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tube_gen import nearest
f = sys.argv[1]; m = int(sys.argv[2])
z = np.load(f); p = z['U'][:,0]; q = z['V'][:,0]
p/=np.linalg.norm(p); q/=np.linalg.norm(q)
Y = np.outer(p, q.conj()); dims=[3]*m
d2, cp = nearest(Y, dims, None, sweeps=500, sites='none')
a = cp[2]
# rotate each site so that a_k -> |0>
Us=[]
for k in range(m):
    v=a[k]; M=np.eye(3,dtype=complex); M[:,0]=v
    Q,_=np.linalg.qr(M); Q[:,0]*= v[0]/Q[0,0]*abs(Q[0,0])/abs(v[0]) if abs(v[0])>1e-12 else 1
    Us.append(Q)
U=Us[0]
for k in range(1,m): U=np.kron(U,Us[k])
pp=U.conj().T@p; qq=U.conj().T@q
print("d=",np.sqrt(d2))
# amplitude by excitation pattern
def pat(i):
    dg=[]; 
    for _ in range(m): dg.append(i%3); i//=3
    return tuple(dg[::-1])
for name,v in (('p',pp),('q',qq)):
    ph=v[0]/abs(v[0]); v=v/ph
    big=[(pat(i),np.round(v[i],4)) for i in np.argsort(-abs(v)) [:14] if abs(v[i])>1e-3]
    print(name, big)
# local spectrum: rank of excitation subspace used per site
for k in range(m):
    T=pp.reshape([3]*m); T=np.moveaxis(T,k,0).reshape(3,-1)
    print('site',k,'p 1-site rdm eig',np.round(np.linalg.eigvalsh(T@T.conj().T),5))
