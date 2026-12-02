# check: (1) general basis formula g = min_{q,O} sqrt((1-a+.b+)(1-a-.b-)) - Re<z',z>  (via Lorentz param)
#        (2) u=v: g = min_q [C+C- - t_perp(q)]
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
from fos import *
rng = np.random.default_rng(9)
def sph(x): 
    v = np.array([np.sin(x[0])*np.cos(x[1]), np.sin(x[0])*np.sin(x[1]), np.cos(x[0])]); return v
def basis(q):
    t = np.array([1., 0, 0]) if abs(q[0]) < 0.9 else np.array([0, 1., 0])
    e1 = np.cross(q, t); e1 /= np.linalg.norm(e1); e2 = np.cross(q, e1); return e1, e2
def val(x, a, T, ap, Tp):
    q = sph(x[:2]); O = Rot.from_rotvec(x[2:5]).as_matrix(); p = O @ q
    e1, e2 = basis(q); f1, f2 = O @ e1, O @ e2
    w = T @ q; wp = Tp @ p
    A = 1 - a @ ap - w @ wp; B = a @ wp + ap @ w
    if A < abs(B): return 9.0
    return np.sqrt(A*A - B*B) - (T @ e1) @ (Tp @ f1) - (T @ e2) @ (Tp @ f2)
def val_uv(x, a, T):
    q = sph(x); w = T @ q
    Cp = np.sqrt(max(1 - (a+w)@(a+w), 0)); Cm = np.sqrt(max(1 - (a-w)@(a-w), 0))
    return Cp*Cm - (T@T.T).trace() + w @ w
e1m = 0; e2m = 0
for trial in range(4):
    U = rand_frame(rng); V = rand_frame(rng)
    g = gvals(U, V); guv = gvals(U, U)
    psi = psi_from(U); phi = psi_from(V)
    for j in range(3):
        R = Rmat(psi, j); S = Rmat(phi, j)
        a, T, ap, Tp = R[1:, 0], R[1:, 1:], S[1:, 0], S[1:, 1:]
        b = min(minimize(val, np.concatenate([rng.uniform(0, 3, 2), rng.standard_normal(3)]), args=(a, T, ap, Tp), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-10, fatol=1e-12)).fun for _ in range(6))
        bu = min(minimize(val_uv, rng.uniform(0, 3, 2), args=(a, T), method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12)).fun for _ in range(6))
        e1m = max(e1m, abs(b - g[j])); e2m = max(e2m, abs(bu - guv[j]))
        print(trial, j, round(g[j], 7), round(b, 7), '| uv', round(guv[j], 7), round(bu, 7))
print('max err general', e1m, ' u=v', e2m)
