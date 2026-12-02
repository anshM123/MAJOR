"""Small exact counterexample to PT at n = 4 (qubit-supported, real, rank 2):
   C = (|x0><x1| + |x1><x0|) X^{(x)4}
   x0 = -7|1100> + 2|0011> + 3(|0110> + |1010>) - 3(|0101> + |1001>)
   x1 =  7|0010> - 3(|0001> + |0100> + |1000>)
Run: exact check (exactlib) + independent float check (subset sum, partial traces, brute-force frames)."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from exactlib import exact_pt
n=4; D=16
def ket(s): v=np.zeros(D,dtype=np.int64); v[int(s,2)]=1; return v
x0=-7*ket('1100')+2*ket('0011')+3*(ket('0110')+ket('1010'))-3*(ket('0101')+ket('1001'))
x1=7*ket('0010')-3*(ket('0001')+ket('0100')+ket('1000'))
Xn=np.zeros((D,D),dtype=np.int64)
for i in range(D): Xn[D-1-i,i]=1      # X^{(x)4}: flips all bits
y0=Xn@x1; y1=Xn@x0                   # C = x0 y0^T + x1 y1^T = (x0x1^T + x1x0^T) X^{(x)4}
oi=lambda v:(v.astype(object),np.zeros(D,dtype=np.int64).astype(object))
print('--- exact (integers / Q(sqrt rho)) ---')
r=exact_pt(oi(x0),oi(x1),oi(y0),oi(y1),n,2,verbose=True)
print('--- independent float check ---')
C=(np.outer(x0,x1)+np.outer(x1,x0))@Xn; C=C.astype(float)
print('rank C =',np.linalg.matrix_rank(C),' singular values',np.round(np.linalg.svd(C,compute_uv=False)[:3],6))
exec(open('verify.py').read().split("sv=np.linalg.svd(C")[0].split("fn=sys.argv[1]")[0])
s,rr=0.4,0.6
Uf,S_,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=C.conj().T@U; N=np.sum(C**2); mu=rr**n/3; d=2
src=open('verify.py').read(); src=src[src.index("# independent W-operator"):]
exec(src)
