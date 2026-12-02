"""LP: is T1_n / MON_n (d=2) in the cone of: full patterns q_U>=0 (U subset of n+1 qubits), block stars (any qubit centre),
block T1_m (m<n, any qubit purifier, any block partition of the remaining n factors)?  f indexed by subsets of [n] (purifier L=n)."""
import sys; sys.path.insert(0,'.')
from olib import *
from blocklp import fidx, partitions3, target
from scipy.optimize import linprog
def setparts(elems):
    elems=list(elems)
    if not elems: yield []; return
    first=elems[0]
    for rest in setparts(elems[1:]):
        for i in range(len(rest)):
            yield rest[:i]+[rest[i]|{first}]+rest[i+1:]
        yield rest+[frozenset([first])]
def omega(m, k):
    t=float(T_); return (-t)**(m-k)*(1+t)**k - (1+t)*(k==m) + t*(k==0)
def fams(n, use=('q','star','t1')):
    N=n+1; rows=[]; names=[]
    allf=list(range(N))
    if 'q' in use:
        for U in range(2**N):
            if popc(U)%2: continue
            r=np.zeros(2**n)
            for X in range(2**N):
                r[fidx(frozenset(j for j in range(N) if X>>j&1),n)] += (-1)**popc(X&U)/2**N
            rows.append(r); names.append(('q',U))
    if 'mix' in use:
        for X in range(1,2**N-1):
            Y=frozenset(j for j in range(N) if X>>j&1); k=len(Y)
            r=np.zeros(2**n); r[fidx(Y,n)]+=1; r[0]-=1/2**min(k,N-k)
            rows.append(r); names.append(('mix',X))
    if 'star' in use:
        for c in allf:
            for A in partitions3([x for x in allf if x!=c]):
                r=np.zeros(2**n)
                for Ak in A:
                    r[fidx(Ak,n)]+=1; r[fidx(frozenset([c]),n)]+=1; r[fidx(Ak|{c},n)]-=2
                rows.append(r); names.append(('star',c,A))
    if 't1' in use:
        for p in allf:
            rest=[x for x in allf if x!=p]
            for P in setparts(rest):
                m=len(P)
                if m>=n or m<2: continue
                r=np.zeros(2**n)
                for sel in range(2**m):
                    Y=frozenset().union(*[P[i] for i in range(m) if sel>>i&1]) if sel else frozenset()
                    r[fidx(Y,n)] += omega(m,popc(sel))
                rows.append(r); names.append(('t1',p,tuple(P)))
    return np.array(rows), names
def test(n, w, use):
    A,names=fams(n,use); b=np.array([float(x) for x in [eta(n,2,w)[popc(R)] for R in range(2**n)]])
    m=A.shape[0]; N=2**n
    c=np.r_[np.zeros(m),np.ones(2*N)]
    sol=linprog(c,A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun, sol.x[:m], names
if __name__=='__main__':
    for n in [3,4,5]:
        for wn,w in [('T1',wT1),('MON',wMON)]:
            for use in [('q','mix'),('q','mix','star'),('q','mix','star','t1')]:
                v,_,_=test(n,w,use); print(n,wn,use,'resid',round(v,8),flush=True)
