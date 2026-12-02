"""LP: T1_n / MON_n in cone of { p_T>=0, GS_m on (measured, block-partitioned) branches (m<=n),
   T1_m on (measured, block-partitioned) branches (m<n: induction hypothesis, any local dims) }."""
import sys; sys.path.insert(0,'.')
from olib import *
from plp import rows_f_to_p
from plp2 import gs_rowf
from blocklp2 import setparts
from scipy.optimize import linprog
def t1_rowf(blocks, sites):
    """T1 on blocks via Phi1 = sum_R omega(|R|) f(R) with R a union of blocks (sites-only purities)."""
    t=float(T_); m=len(blocks); rf={}
    for sel in range(2**m):
        R=frozenset().union(*[blocks[i] for i in range(m) if sel>>i&1]) if sel else frozenset()
        k=bin(sel).count('1'); om=(-t)**(m-k)*(1+t)**k-(1+t)*(k==m)+t*(k==0)
        rf[R]=rf.get(R,0)+om
    return rf
def families(n,use_gs=True,use_t1=True,gs_max=None):
    allT=[frozenset(j for j in range(n) if m>>j&1) for m in range(2**n)]; idx={T:i for i,T in enumerate(allT)}
    rows=[]
    for T in allT:
        r=np.zeros(2**n); r[idx[T]]=1; rows.append(r)
    for Jm in range(2**n):
        J=frozenset(j for j in range(n) if Jm>>j&1); sites=[j for j in range(n) if j not in J]
        if len(sites)<2: continue
        for P in setparts(sites):
            m=len(P); fs=[]
            if use_gs and m>=3 and (gs_max is None or m<=gs_max): fs.append(gs_rowf(P,sites))
            if use_t1 and 2<=m<n: fs.append(t1_rowf(P,sites))
            for rf in fs:
                rp=rows_f_to_p(rf,sites); r=np.zeros(2**n)
                for T,c in rp.items(): r[idx[T]]+=c
                rows.append(r)
    A=np.unique(np.round(np.array(rows),12),axis=0)
    # symmetrise: average each row over S_n orbit -> aggregated by |T| (target is symmetric, so this is lossless)
    sz=np.array([len(T) for T in allT])
    As=np.array([[r[sz==k].sum() for k in range(n+1)] for r in A])
    # row r . p with p_T = P_k/C(n,k) symmetric: sum_T r_T P_{|T|}/C = (r aggregated)/C
    As=As/np.array([math.comb(n,k) for k in range(n+1)])[None,:]
    return np.unique(np.round(As,12),axis=0)
def test(n,d,w,**kw):
    A=families(n,**kw); b=np.array([float(w(k,n,d)) for k in range(n+1)]); m=len(A); N=n+1
    sol=linprog(np.r_[np.zeros(m),np.ones(2*N)],A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun
if __name__=='__main__':
    for n,d in [(4,2),(5,2),(5,3),(6,2),(6,3)]:
        out=[]
        for wn,w in [('T1',wT1),('MON',wMON)]:
            out.append(f"{wn}: T1ind {test(n,d,w,use_gs=False):.4f}  GS+T1ind {test(n,d,w):.4f}")
        print(n,d,' | '.join(out),flush=True)
