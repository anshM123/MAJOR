# Relaxation of pencil-FO1 by sector-Gram data + ALL sector-diagonal PPT tests (= vertex weight tests w in {-2,4}^n).
# Data (torus-twirled, S_n-symmetrised, levels k=0..n):
#   A_k : 2x2 PSD block of M_k on span{|11>,|22>} (the pencil),  c_k,d_k >= 0 : cross dyads x1y2^dag, x2y1^dag.
#   sum A_k = I, sum c = sum d = 1;  slice: A_k (s1,s2)^T = 0 for k>=2, i.e. A_k = mu_k u u^T, u=(s2,-s1)/sqrt(S)
#   vertex test j (j sites at w=4, n-j at w=-2): T_j = sum_k e_k(j) M_k, need T_j^Gamma >= 0:
#        (T_A)_11>=0, (T_A)_22>=0, [[T_c, (T_A)_12],[conj, T_d]] >= 0
#   even case: sum_{k>=2} (1-(-2)^k) mu_k <= -delta*(something)  [H1 = u1^2 * that]
# objective: max <psi, A_1 psi> over the data, psi on a grid; prints the max.
import cvxpy as cp, numpy as np, sys
from math import comb
def ek(n,j,k):
    return sum(comb(j,i)*comb(n-j,k-i)*4**i*(-2)**(k-i) for i in range(max(0,k-(n-j)),min(j,k)+1))/comb(n,k)
def solve(n,rho,H1max,psi,extra=None,ret=False):
    s1,s2=1/np.sqrt(1+rho**2),rho/np.sqrt(1+rho**2); u=np.array([s2,-s1])
    A0=cp.Variable((2,2),hermitian=True); A1=cp.Variable((2,2),hermitian=True)
    mu=cp.Variable(n+1,nonneg=True); c=cp.Variable(n+1,nonneg=True); d=cp.Variable(n+1,nonneg=True)
    U=np.outer(u,u)
    A=[A0,A1]+[mu[k]*U for k in range(2,n+1)]
    cons=[A0>>0,A1>>0,mu[0]==0,mu[1]==0,sum(A)==np.eye(2),cp.sum(c)==1,cp.sum(d)==1]
    for j in range(n+1):
        e=[ek(n,j,k) for k in range(n+1)]
        TA=sum(e[k]*A[k] for k in range(n+1)); Tc=e@c; Td=e@d
        cons+=[cp.real(TA[0,0])>=0,cp.real(TA[1,1])>=0,
               cp.bmat([[cp.reshape(Tc,(1,1)),cp.reshape(TA[0,1],(1,1))],[cp.reshape(cp.conj(TA[0,1]),(1,1)),cp.reshape(Td,(1,1))]])>>0]
    H1=u[0]**2*sum((1-(-2)**k)*mu[k] for k in range(2,n+1))
    if H1max is not None: cons.append(H1<=H1max)
    if extra: cons+=extra(A,c,d,mu)
    obj=cp.real(cp.quad_form(psi,A1)) if False else cp.real(np.conj(psi)@A1@psi)
    pr=cp.Problem(cp.Maximize(obj),cons); pr.solve(solver='CLARABEL')
    if ret: return pr.value,dict(A0=A0.value,A1=A1.value,mu=mu.value,c=c.value,d=d.value,H1=H1.value)
    return pr.value
def best(n,rho,H1max,ng=13):
    bv=-1;barg=None
    for th in np.linspace(0,np.pi/2,ng):
        for ph in np.linspace(0,np.pi,ng):
            psi=np.array([np.cos(th),np.exp(1j*ph)*np.sin(th)])
            v=solve(n,rho,H1max,psi)
            if v is not None and v>bv: bv,barg=v,(th,ph)
    return bv,barg
if __name__=='__main__':
    n=int(sys.argv[1]); rho=float(sys.argv[2]); H=None if sys.argv[3]=='none' else float(sys.argv[3])
    print(n,rho,H,best(n,rho,H))
