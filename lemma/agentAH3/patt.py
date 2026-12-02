# pattern quantities: chi_T=<u0v1|Pi_T|u1v0>, e_aT, d^U_T ; test pattern-Ptolemy for odd T
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import unpack
def pat(F,n):
    out={}
    for T in subsets(n):
        s=0
        for J in subsets(n): s=s+((-1)**len(set(J)&set(T)))*F[J]
        out[T]=s/2**n
    return out
def pats(u0,u1,v0,v1):
    n=u0.ndim
    return (pat(all_f(u0,v1,u1,v0),n),pat(all_f(u0,v0,u0,v0),n),pat(all_f(u1,v1,u1,v1),n),pat(all_f(u0,u1,u0,u1),n),pat(all_f(v0,v1,v0,v1),n))
if __name__=='__main__':
    T=tuple(int(c) for c in sys.argv[1]) if sys.argv[1]!='e' else (); d=int(sys.argv[2]); n=3; D=d**n
    rng=np.random.default_rng(int(sys.argv[3]))
    def r(p):
        u0,u1,v0,v1=unpack(p,n,d,None)
        chi,e0,e1,dU,dV=pats(u0,u1,v0,v1)
        return chi[T].abs()/(sqrtp(e0[T].real*e1[T].real)+sqrtp(dU[T].real*dV[T].real)+1e-12)
    best=0
    for s in range(8):
        def fg(x):
            p=torch.tensor(x,requires_grad=True); v=r(p); (-v).backward(); return -v.item(),p.grad.numpy().copy()
        res=minimize(fg,rng.standard_normal(8*D),jac=True,method='L-BFGS-B'); best=max(best,-res.fun)
    print('pattern',T,'max |chi|/(sqrt(ee)+sqrt(dd)) =',best)
