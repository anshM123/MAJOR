import sys; sys.path.insert(0,'.')
from olib import *
from blocklp2 import fams
from scipy.optimize import linprog
n=int(sys.argv[1]); wn=sys.argv[2]; w=wT1 if wn=='T1' else wMON
A,names=fams(n,('q','mix','star','t1')); N=2**n
b=np.array([float(eta(n,2,w)[popc(R)]) for R in range(N)])
# variables f (N); constraints A f >= 0, f[0]=1 (Tr C =1), minimise b.f ; symmetric under S_n? not imposed
sol=linprog(b,A_ub=-A,b_ub=np.zeros(len(A)),A_eq=np.eye(N)[:1],b_eq=[1.],bounds=[(-5,5)]*N,method='highs')
f=sol.x; print('min target', sol.fun)
for R in range(N): print(format(R,'0%db'%n)[::-1], round(f[R],5))
tight=[names[i] for i in range(len(A)) if abs(A[i]@f)<1e-9]
print('n tight',len(tight)); print([t for t in tight if t[0]!='q'][:40])
