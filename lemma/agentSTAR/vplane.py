"""V_plane: V restricted to POVMs whose elements lie in coordinate planes of B.
V_plane(x) = V_coarse({K_pi^+ K_pi}) + sum_pi (Tr s/Tr s_pi) Vq(s_pi),  K_pi = diag(sqrt x_pi,a, sqrt x_pi,b) : C^3 -> C^2.
Vq = qubit V (two-outcome projective optimum, exact for qubit B)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from slib import *
sx = np.array([[0, 1], [1, 0]]); syy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1])
def blM(M): return np.real(np.trace(M)), np.array([2*M[0, 1].real, -2*M[0, 1].imag, (M[0, 0]-M[1, 1]).real])
def steer(s, E, d):  # unnormalised L-state for POVM element E on B (d x d)
    R4 = s.reshape(2, d, 2, d); return np.einsum('lamb,ba->lm', R4, E)
PAU = [np.eye(2), sx, syy, sz]
def Vq(s4, rng=None):
    """qubit-B V of unnormalised 4x4 (order L,B'), degree 2, closed form:
    tr^2 * lambda_max of the pencil ((T-ab^T)^T(T-ab^T), I-bb^T)  (two-outcome projective optimum, exact for qubit B)."""
    from scipy.linalg import eigh
    tot = np.real(np.trace(s4))
    if tot < 1e-14: return 0.0
    r = s4/tot; R = np.array([[np.real(np.trace(r @ np.kron(PAU[m], PAU[n]))) for n in range(4)] for m in range(4)])
    a, b, T = R[1:, 0], R[0, 1:], R[1:, 1:]; A = (T - np.outer(a, b)); A = A.T @ A
    Bm = np.eye(3) - np.outer(b, b) + 1e-13*np.eye(3)
    return tot**2*eigh(A, Bm, eigvals_only=True)[-1]
def Vcoarse(s, Es):
    tot = np.real(np.trace(s)); out = 0; S = blM(steer(s, np.eye(3), 3))[1]
    for E in Es:
        p, v = blM(steer(s, E, 3)); out += np.sum(v**2)/p
    return tot*out - np.sum(S**2)
def Vplane_x(s, y, rng):
    x = 1/(1+np.exp(-np.asarray(y)))  # x[0]=x_{01,0}, x[1]=x_{01,1}, x[2]=x_{02,2}
    xs = {(0, 1): (x[0], x[1]), (0, 2): (1-x[0], x[2]), (1, 2): (1-x[1], 1-x[2])}
    tot = np.real(np.trace(s)); Es = []; out = 0
    for (a, b), (xa, xb) in xs.items():
        K = np.zeros((2, 3)); K[0, a] = np.sqrt(xa); K[1, b] = np.sqrt(xb)
        E = K.T @ K; Es.append(E)
        KK = np.kron(np.eye(2), K); sp = KK @ s @ KK.T
        pp = np.real(np.trace(sp))
        if pp > 1e-14: out += tot/pp*Vq(sp, rng)
    return out + Vcoarse(s, Es)
def Vplane(s, rng, starts=4):
    best = -1
    for _ in range(starts):
        o = minimize(lambda y: -Vplane_x(s, y, rng), 2*rng.standard_normal(3), method='Nelder-Mead', options={'maxiter': 400, 'xatol': 1e-6, 'fatol': 1e-10})
        best = max(best, -o.fun)
    return best
if __name__ == '__main__':
    import glob
    rng = np.random.default_rng(4)
    files = sorted(glob.glob('../agentCCKW/adv3_2_*.npy'))[:8] + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy'))[:4] + ['../agentCCKW/pv_counter.npy']
    for f in files:
        s = np.load(f); s = s/np.trace(s).real; P = psi_of_sigma(s)
        print(f'{os.path.basename(f):16s} sumC2 {lhs(P):.6f}  Vplane {Vplane(s, rng):.6f}  V2 {V2(P, rng)[0]:.6f}', flush=True)
    for f in ['np_3_1e-3.npy', 'np3_2_6_1e-3.npy']:
        P = np.load(f); s = sigma(P); print(f, f'sumC2 {lhs(P):.6f}  Vplane {Vplane(s, rng):.6f}  V2 {V2(P, rng)[0]:.6f}', flush=True)
