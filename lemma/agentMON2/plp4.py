"""d=2: GS (and T1 induction) with ANY qubit factor as purifier (sites or L), any block partition of the other factors,
   plus measurement of sites (2-design).  Work in full q-pattern coords of the pure (n+1)-qubit state? Simpler: f-coords.
   f(X) for X subset of factors F=[n] u {L}: f(X) = f(R) via purity.  Then p via Walsh on sites."""
import sys; sys.path.insert(0,'.')
from olib import *
from blocklp2 import setparts
from scipy.optimize import linprog
def build(n, use_t1=True, use_gs=True, measure=True):
    N=n+1; L=n
    allT=[frozenset(j for j in range(n) if m>>j&1) for m in range(2**n)]; idx={T:i for i,T in enumerate(allT)}
    def fR(X):   # X subset of factors (no measured ones) -> R subset of sites with f(X)=f(R) on the FULL pure state
        X=frozenset(X)
        if L in X: return frozenset(range(n))-(X-{L})
        return X
    rows=[]
    for T in allT:
        r=np.zeros(2**n); r[idx[T]]=1; rows.append(r)
    def add_rowf(rf, J):
        # rf: dict over R subset of (sites\J) of purity f on the branch after measuring J; in p-coords (J symmetric):
        # branch f'(R) averaged = sum_{T subset sites\J} (-1)^{|R cap T|} p_T  (times const)
        r=np.zeros(2**n)
        for R,c in rf.items():
            for T in allT:
                if T & J: continue
                r[idx[T]]+=c*(-1)**len(R&T)
        rows.append(r)
    for Jm in range(2**n if measure else 1):
        J=frozenset(j for j in range(n) if Jm>>j&1)
        factors=[x for x in range(N) if x not in J]
        sitesb=[j for j in range(n) if j not in J]
        def fbranch(X):  # purity on branch pure state over factors; express as f'(R), R subset sitesb
            X=frozenset(X)
            if L in X: return frozenset(sitesb)-(X-{L})
            return X
        for pur in factors:   # purifier
            others=[x for x in factors if x!=pur]
            for P in setparts(others):
                m=len(P)
                # functional over subsets Q of blocks: purity of (Q u pur) ; GS: sum_{a<b}[f(BaBb pur)-f(Ba pur)-f(Bb pur)+f(pur)]
                if use_gs and m>=3:
                    rf={}
                    def add(Qb,c):
                        X=frozenset().union(*Qb) if Qb else frozenset(); X=X|{pur}; R=fbranch(X); rf[R]=rf.get(R,0)+c
                    for a in range(m):
                        for b in range(a+1,m):
                            add([P[a],P[b]],1); add([P[a]],-1); add([P[b]],-1); add([],1)
                    add_rowf(rf,J)
                if use_t1 and 2<=m<n:
                    t=float(T_); rf={}
                    for sel in range(2**m):
                        X=frozenset().union(*[P[i] for i in range(m) if sel>>i&1]) if sel else frozenset()
                        k=bin(sel).count('1'); om=(-t)**(m-k)*(1+t)**k-(1+t)*(k==m)+t*(k==0)
                        R=fbranch(X); rf[R]=rf.get(R,0)+om     # sites-only purities of the C' = Tr_pur
                    add_rowf(rf,J)
    A=np.unique(np.round(np.array(rows),12),axis=0)
    sz=np.array([len(T) for T in allT])
    As=np.array([[r[sz==k].sum() for k in range(n+1)] for r in A])/np.array([math.comb(n,k) for k in range(n+1)])[None,:]
    return np.unique(np.round(As,12),axis=0)
def test(n,w,**kw):
    A=build(n,**kw); b=np.array([float(w(k,n,2)) for k in range(n+1)]); m=len(A); N=n+1
    sol=linprog(np.r_[np.zeros(m),np.ones(2*N)],A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun
if __name__=='__main__':
    for n in [4,5,6]:
        print(n,'T1',round(test(n,wT1),6),'MON',round(test(n,wMON),6),'| GS only:',round(test(n,wT1,use_t1=False),6),flush=True)
