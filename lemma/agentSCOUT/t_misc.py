import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from scout import *
from hull import support, Gvec
from fams import families
rng = np.random.default_rng(2)
# (1) n=2 identity: (q_{2/5} - mu_2||C||^2)/(9/25) = (5/9)*4*q_{1/2} + (2/9)(||C||^2 - |TrC|^2/2)
for _ in range(3):
    U = rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); V = rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); C = U@V.conj().T
    lhs = (q_direct(C,2,0.4) - mu(2)*np.vdot(C,C).real)/(9/25)
    rhs = (5/9)*4*q_direct(C,2,0.5) + (2/9)*(np.vdot(C,C).real - abs(np.trace(C))**2/2)
    print("n=2 identity:", lhs, rhs)
# (2) identify vertex V4 of the n=2 hull
val, C = support(np.array([0, np.sqrt(.5), -np.sqrt(.5)]), 2, list(families(2).values()), 4, rng)
C = C/np.linalg.norm(C); print("V4 G =", Gvec(C,2), " sv:", np.round(np.linalg.svd(C,compute_uv=False)[:3],4))
h = trnorms(C,2); print("V4 h:", {tuple(sorted(J)):round(v,4) for J,v in h.items()})
# (3) TN-orth equivalence check: for C = s0 u0 v0^+ + s1 u1 v1^+ (orthonormal frames),
#   TN slack * (1/r^n) = s0^2 k00 + s1^2 k11 + 2 s0 s1 Re X + (4/3) s0 s1,  k = <uv|Mt - I|uv>, X = <u0 v1|Mt|u1 v0>
n = 3; D = 27
for _ in range(3):
    Q1,_ = np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))); Q2,_ = np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))
    s0, s1 = 1.3, 0.4; u0,u1 = Q1.T; v0,v1 = Q2.T
    C = s0*np.outer(u0,v0.conj()) + s1*np.outer(u1,v1.conj())
    t = 0.4; tn = (q_direct(C,n,t) - (1-t)**(n-1)*(np.vdot(C,C).real - t*(s0+s1)**2))/(1-t)**n
    Mt = lambda v: apply_M(v, n)/0.6**n
    k = lambda a,b: np.vdot(np.kron(a,b), Mt(np.kron(a,b))).real - 1
    X = np.vdot(np.kron(u0,v1), Mt(np.kron(u1,v0)))
    print("TN-orth:", tn, s0**2*k(u0,v0) + s1**2*k(u1,v1) + 2*s0*s1*X.real + (4/3)*s0*s1)
