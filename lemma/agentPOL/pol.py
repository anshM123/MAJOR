import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
"""agentPOL library (numpy). Order A,B,C,L. Frames U=(u0,u1) -> psi.
Key formula (to be checked): g_j(U,V) = inf_{A in SL2} 4 Tr[(I x A) rho (I x A)^+ (I x sig_L - sig)], rho=rho_jL^U, sig=rho_jL^V.
"""
import numpy as np
from scipy.optimize import minimize
from rslib import *
Sy = Y; SS = np.kron(Y,Y)
def Psi_j(psi, j):
    T = psi.reshape(2,2,2,2); return np.moveaxis(T,[j,3],[0,1]).reshape(4,4)
def tl(r): return SS @ r.conj() @ SS
def sqrtm_psd(r):
    w,Q=np.linalg.eigh((r+r.conj().T)/2); return Q@np.diag(np.sqrt(np.clip(w,0,None)))@Q.conj().T
def fid(r,s):
    a=sqrtm_psd(r); return np.sum(np.linalg.svd(a@sqrtm_psd(s),compute_uv=False))**2
def redL(r): return np.einsum('ajak->jk', r.reshape(2,2,2,2))
def VA(A, r, s):
    B=np.kron(I2,A); rA=B@r@B.conj().T
    Q=np.kron(I2,redL(s))-s
    return 4*np.real(np.trace(rA@Q))
def Aof(p):
    M=(p[:4]+1j*p[4:]).reshape(2,2); d=np.linalg.det(M); return M/np.sqrt(d)
def ginf(r, s, rng, nst=8):
    best=1e9; bp=None
    for _ in range(nst):
        f=lambda p: VA(Aof(p),r,s) if abs(np.linalg.det((p[:4]+1j*p[4:]).reshape(2,2)))>1e-8 else 1e6
        res=minimize(f, rng.standard_normal(8), method='BFGS', options={'gtol':1e-11})
        if res.fun<best: best=res.fun; bp=res.x
    return best, Aof(bp)
def frame_psi(U): return psi_of(U[0],U[1])
