"""LP over symmetric pattern vectors P_k (k=0..n): constraints P_k>=0, sum P_k = 1 (TrC=1),
 b_j = avg_{|Q|=j} Tr rho_{QL}^2 = a_{n-j} (sites purity avg), a_m = avg_{|R|=m} f(R), f(R)=sum_T (-1)^{|R cap T|} p_T.
 Convexity constraints Delta^2 b_j >= 0 (selected j).  Minimise T1 or MON."""
import sys; sys.path.insert(0,'.')
from olib import *
from scipy.optimize import linprog
def a_coeffs(n):
    # a_m as linear functional of P_k: avg over |R|=m of sum_T (-1)^{|R cap T|} p_T, symmetric p_T = P_k/C(n,k)
    A=np.zeros((n+1,n+1))
    for m in range(n+1):
        for k in range(n+1):
            # E over random R of size m of (-1)^{|R cap T|} for fixed T of size k: Krawtchouk
            s=sum(math.comb(k,i)*math.comb(n-k,m-i)*(-1)**i for i in range(0,min(k,m)+1))/math.comb(n,m)
            A[m,k]=s
    return A
def run(n,d,w,js,extra_mix=True):
    A=a_coeffs(n); B=A[::-1]  # b_j = a_{n-j}
    rows=[]; 
    for j in js: rows.append(B[j+2]-2*B[j+1]+B[j])
    rows=np.array(rows) if rows else np.zeros((0,n+1))
    Aub=-rows; bub=np.zeros(len(rows))
    if extra_mix:  # a_m >= 1/min(d^m, 2 d^{n-m})
        mix=np.array([A[m] for m in range(1,n+1)]); lb=np.array([1/min(d**m,2*d**(n-m)) for m in range(1,n+1)])
        Aub=np.r_[Aub,-mix]; bub=np.r_[bub,-lb]
    c=np.array([float(w(k,n,d)) for k in range(n+1)])
    sol=linprog(c,A_ub=Aub,b_ub=bub,A_eq=[np.ones(n+1)],b_eq=[1],bounds=[(0,1)]*(n+1),method='highs')
    return sol.fun, sol.x
if __name__=='__main__':
    for n in range(3,10):
        for d in [2,3]:
            out=[]
            for wn,w in [('T1',wT1),('MON',wMON)]:
                v1,_=run(n,d,w,[0]); vall,x=run(n,d,w,list(range(n-1)))
                out.append(f'{wn}: GS-only {v1:+.4f}  all-convex {vall:+.6f}')
            print(n,d,' | '.join(out),flush=True)
