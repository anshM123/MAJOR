"""LP in pattern coordinates p_T (T subset [n], rank-2 C, purifier L).  Valid families:
  pos : p_T >= 0
  mix : Tr rho_Y^2 >= (Tr C)^2 / 2^{min(|Y|,|Y^c|)} (qubit sites) / d-version
  star: block star (now PROVED for all block dims, centre L; for d=2 centre may be any qubit factor),
        applied to the post-measurement pure state after measuring any set J of sites (2-design average => J symmetric).
Question: is MON_n (or T1_n) in the cone?"""
import sys; sys.path.insert(0,'.')
from olib import *
from blocklp import partitions3
from scipy.optimize import linprog
def rows_f_to_p(rowf, sites):
    """rowf: dict {frozenset R' subset sites: coeff} for f'(R'); returns dict over T' subset sites of p-coeffs."""
    out={}
    sites=list(sites)
    for tm in range(2**len(sites)):
        T=frozenset(sites[i] for i in range(len(sites)) if tm>>i&1)
        out[T]=sum(c*(-1)**len(R&T) for R,c in rowf.items())
    return out
def fconv(X, sites, Lname='L'):
    """f of factor subset X of sites u {L} -> f'(R') with R' subset sites (purity of pure state)."""
    if Lname in X: return frozenset(sites)-(X-{Lname})
    return frozenset(X)
def families(n,d,J_max=None,site_centres=True,use_mix=True):
    rows=[]; names=[]
    allT=[frozenset(j for j in range(n) if m>>j&1) for m in range(2**n)]
    idx={T:i for i,T in enumerate(allT)}
    for T in allT:
        r=np.zeros(2**n); r[idx[T]]=1; rows.append(r); names.append(('pos',tuple(sorted(T))))
    if use_mix:
        for Ym in range(1,2**(n+1)-1):
            Y=frozenset([j for j in range(n) if Ym>>j&1]+(['L'] if Ym>>n&1 else []))
            k=len(Y); dimY=d**len(Y-{'L'})*(2 if 'L' in Y else 1); dimC=d**(n-len(Y-{'L'}))*(1 if 'L' in Y else 2)
            rf={}; R=fconv(Y,range(n)); rf[R]=rf.get(R,0)+1; rf[frozenset()]=rf.get(frozenset(),0)-1/min(dimY,dimC)
            rp=rows_f_to_p(rf,range(n)); r=np.zeros(2**n)
            for T,c in rp.items(): r[idx[T]]+=c
            rows.append(r); names.append(('mix',tuple(sorted(map(str,Y)))))
    for Jm in range(2**n):
        J=frozenset(j for j in range(n) if Jm>>j&1)
        if J_max is not None and len(J)>J_max: continue
        sites=[j for j in range(n) if j not in J]
        factors=sites+['L']
        centres=['L']+(sites if (d==2 and site_centres) else [])
        for c in centres:
            others=[x for x in factors if x!=c]
            if len(others)<3: continue
            for A in partitions3(others):
                rf={}
                for Ak in A:
                    for X,coef in [(Ak,1),(frozenset([c]),1),(Ak|{c},-2)]:
                        R=fconv(X,sites); rf[R]=rf.get(R,0)+coef
                rp=rows_f_to_p(rf,sites); r=np.zeros(2**n)
                for T,cf in rp.items(): r[idx[T]]+=cf
                rows.append(r); names.append(('star',tuple(sorted(J)),c,tuple(tuple(sorted(map(str,a))) for a in A)))
    return np.array(rows),names,allT
def test(n,d,w=wMON,**kw):
    A,names,allT=families(n,d,**kw)
    b=np.array([float(w(len(T),n,d)) for T in allT])
    m=len(A); N=2**n
    sol=linprog(np.r_[np.zeros(m),np.ones(2*N)],A_eq=np.c_[A.T,np.eye(N),-np.eye(N)],b_eq=b,bounds=[(0,None)]*(m+2*N),method='highs')
    return sol.fun,sol.x[:m],names
if __name__=='__main__':
    for n,d in [(3,2),(3,3),(4,2),(4,3),(5,2)]:
        for wn,w in [('T1',wT1),('MON',wMON)]:
            v,_,_=test(n,d,w); print(n,d,wn,'resid',round(v,8),flush=True)
