"""Non-symmetric LP in p_T coordinates.  Valid families (conjectural GS for m>=4, proved for m=3):
   for every measured set J and every partition of the remaining sites into m>=3 blocks: GS_m(blocks) >= 0
   (GS_m = sum_{a<b} [f(B_a B_b L) - f(B_a L) - f(B_b L) + f(L)], f(QL) = f(sites \\ J \\ Q) on the branch),
   plus p_T >= 0 and mixedness.  Optionally: convexity Delta^2 b_j on blocks.  Target T1_n / MON_n."""
import sys; sys.path.insert(0,'.')
from olib import *
from plp import rows_f_to_p
from blocklp2 import setparts
from scipy.optimize import linprog
def gs_rowf(blocks, sites):
    """GS_m on blocks; returns dict over f'(R') with R' subset of sites (branch)."""
    S=frozenset(sites); rf={}
    def add(Qblocks,c):
        Q=frozenset().union(*Qblocks) if Qblocks else frozenset()
        R=S-Q; rf[R]=rf.get(R,0)+c
    m=len(blocks)
    for a in range(m):
        for b in range(a+1,m):
            add([blocks[a],blocks[b]],1); add([blocks[a]],-1); add([blocks[b]],-1); add([],1)
    return rf
def families(n,d,maxm=None,minm=3,J_ok=True):
    allT=[frozenset(j for j in range(n) if m>>j&1) for m in range(2**n)]; idx={T:i for i,T in enumerate(allT)}
    rows=[];names=[]
    for T in allT:
        r=np.zeros(2**n); r[idx[T]]=1; rows.append(r); names.append(('pos',))
    for Jm in range(2**n):
        J=frozenset(j for j in range(n) if Jm>>j&1)
        if J and not J_ok: continue
        sites=[j for j in range(n) if j not in J]
        if len(sites)<3: continue
        for P in setparts(sites):
            m=len(P)
            if m<minm or (maxm and m>maxm): continue
            rp=rows_f_to_p(gs_rowf(P,sites),sites); r=np.zeros(2**n)
            for T,c in rp.items(): r[idx[T]]+=c
            rows.append(r); names.append(('gs',tuple(sorted(J)),m))
    # symmetrise rows under S_n would be nicer; keep raw
    return np.array(rows),names,allT
def test(n,d,w,**kw):
    A,names,allT=families(n,d,**kw)
    A=np.unique(np.round(A,12),axis=0)
    b=np.array([float(w(len(T),n,d)) for T in allT]); m=len(A); N=2**n
    sol=linprog(np.r_[np.zeros(m),np.ones(2*N)],A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun
if __name__=='__main__':
    for n,d in [(4,2),(5,2),(5,3),(6,2)]:
        for wn,w in [('T1',wT1),('MON',wMON)]:
            print(n,d,wn,'GS_3 blocks only:',round(test(n,d,w,maxm=3),6),' GS_{<=n} blocks:',round(test(n,d,w),6),flush=True)
