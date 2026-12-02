import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from lib import *
# W_S basis: site pair basis: singlet s, triplets; real orthonormal basis of C^2(u)(x)C^2(v) per site
s = np.array([0,1,-1,0])/np.sqrt(2)
t1 = np.array([1,0,0,0.]); t2=np.array([0,0,0,1.]); t3=np.array([0,1,1,0])/np.sqrt(2)
site = [s,t1,t2,t3]  # index 0 = singlet
# full basis vectors on (u1 v1)(u2 v2)(u3 v3) ordering -> convert to (u1u2u3)(v1v2v3)
def to_uv(vec6):
    # vec6 indexed by (u1,v1,u2,v2,u3,v3)
    T = vec6.reshape([2]*6).transpose(0,2,4,1,3,5)
    return T.reshape(64)
B = {}
for idx in itertools.product(range(4), repeat=3):
    v = kron(site[idx[0]], site[idx[1]], site[idx[2]])
    B[idx] = to_uv(v)
def basis_S(S):
    return np.array([B[idx] for idx in B if all(idx[j]==0 for j in S)]).T
BS = {S: basis_S(S) for S in SUBS}
def total_from_Psi(Psi):
    tot=0; vals={}
    for S in SUBS:
        tau = BS[S].T @ Psi @ BS[S]
        sv = np.linalg.svd(tau, compute_uv=False)
        vals[S] = 2**len(S)*(sv.sum()-2*sv[0]); tot += vals[S]
    return tot, vals
# check against physical
rng=np.random.default_rng(3)
U,V = rand_frame(rng)
wU = np.outer(U[0],U[1])-np.outer(U[1],U[0]); wV=np.outer(V[0],V[1])-np.outer(V[1],V[0])
Psi = np.kron(wU, wV)  # index (hu,hv),(hu',hv')
tot, vals = total_from_Psi(Psi)
ga = gall(U,V); print('check', max(abs(vals[S]-ga[S]) for S in SUBS))
# abstract: random isometry Z, Psi = Z Z^T
mins=[]
for trial in range(2000):
    Z = rng.standard_normal((64,4))+1j*rng.standard_normal((64,4)); Z,_=np.linalg.qr(Z)
    mins.append(total_from_Psi(Z@Z.T)[0])
print('abstract random min', min(mins))
