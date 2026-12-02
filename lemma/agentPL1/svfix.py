# Generalisations: C_S = U R_S diag(s) R'_S^dag V^dag (same range/corange/singular values)  [SVR]
#                  C_S = U_S diag(s) V_S^dag arbitrary isometries                              [SVO]
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
from scipy.linalg import expm
d=int(sys.argv[1]); mode=sys.argv[2]; starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4])); n=d*d
def herm(p): return np.array([[p[0],p[1]+1j*p[2]],[p[1]-1j*p[2],p[3]]])
def iso(p):
    Z=(p[:2*n]+1j*p[2*n:4*n]).reshape(n,2); Q,_=np.linalg.qr(Z); return Q
def obj(p):
    s=np.array([1.0,np.exp(-p[0]**2)])
    k=1
    if mode=='SVR':
        U=iso(p[k:k+4*n]); k+=4*n; V=iso(p[k:k+4*n]); k+=4*n
        tot=0
        for S in ['A','B','AB']:
            R=expm(1j*herm(p[k:k+4])); R2=expm(1j*herm(p[k+4:k+8])); k+=8
            tot+=ell(U@R@np.diag(s)@R2.conj().T@V.conj().T,d,S)
    else:
        tot=0
        for S in ['A','B','AB']:
            U=iso(p[k:k+4*n]); k+=4*n; V=iso(p[k:k+4*n]); k+=4*n
            tot+=ell(U@np.diag(s)@V.conj().T,d,S)
    return tot+2*s[0]*s[1]
dim={'SVR':1+8*n+24,'SVO':1+24*n}[mode]
best=[]
for st in range(starts):
    r=minimize(obj,rng.standard_normal(dim),method='L-BFGS-B',options={'maxiter':3000}); best.append(r.fun)
print(mode,'d=%d'%d,sorted(best)[:4])
