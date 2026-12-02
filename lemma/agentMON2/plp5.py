"""Add SLOCC damping: if sum_T mu_T p_T >= 0 is valid for all rank-2 PSD C, then so is sum_T mu_T prod_{j in T} rho_j p_T
   for rho in [0,1]^n (random local K with LU twirl: E p_T(KCK^+) = prod_{j in T} a_j prod_{j notin T} b_j p_T, a/b in [0,1]).
   Test LP: T1_n / MON_n in cone of damped {block/measured STAR (proved), GS (conj), T1_{<n} (induction)}."""
import sys; sys.path.insert(0,'.')
from olib import *
from plp import rows_f_to_p
from plp2 import gs_rowf
from plp3 import t1_rowf
from blocklp2 import setparts
from scipy.optimize import linprog
def base_rows(n, use_gs, use_t1, gs_min=3):
    allT=[frozenset(j for j in range(n) if m>>j&1) for m in range(2**n)]; idx={T:i for i,T in enumerate(allT)}
    rows=[]
    for Jm in range(2**n):
        J=frozenset(j for j in range(n) if Jm>>j&1); sites=[j for j in range(n) if j not in J]
        if len(sites)<2: continue
        for P in setparts(sites):
            m=len(P); fs=[]
            if m==3 or (use_gs and m>=gs_min and m>=3): fs.append(gs_rowf(P,sites))
            if use_t1 and 2<=m<n: fs.append(t1_rowf(P,sites))
            for rf in fs:
                rp=rows_f_to_p(rf,sites); r=np.zeros(2**n)
                for T,c in rp.items(): r[idx[T]]+=c
                rows.append(r)
    return np.unique(np.round(np.array(rows),12),axis=0), allT
def damped(rows, allT, n, grid):
    out=[rows]
    for rho in itertools.product(grid, repeat=n):
        fac=np.array([np.prod([rho[j] for j in T]) for T in allT])
        out.append(rows*fac[None,:])
    return np.unique(np.round(np.concatenate(out),12),axis=0)
def symm(A, allT, n):
    sz=np.array([len(T) for T in allT])
    As=np.array([[r[sz==k].sum() for k in range(n+1)] for r in A])/np.array([math.comb(n,k) for k in range(n+1)])[None,:]
    return np.unique(np.round(As,12),axis=0)
def test(n,d,w,use_gs,use_t1,grid):
    R,allT=base_rows(n,use_gs,use_t1)
    A=symm(damped(R,allT,n,grid),allT,n)
    pos=np.eye(n+1); A=np.r_[A,pos]
    b=np.array([float(w(k,n,d)) for k in range(n+1)]); m=len(A); N=n+1
    sol=linprog(np.r_[np.zeros(m),np.ones(2*N)],A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun
if __name__=='__main__':
    grid=[0,0.25,0.5,0.75,1.0]
    for n in [4,5]:
        for (g,t) in [(False,False),(False,True),(True,True)]:
            print(n,'GS' if g else '-','T1ind' if t else '-', 'T1 resid',round(test(n,2,wT1,g,t,grid),6),'MON resid',round(test(n,2,wMON,g,t,grid),6),flush=True)
