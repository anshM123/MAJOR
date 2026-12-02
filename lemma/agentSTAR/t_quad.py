"""Test (Q): min{Tr H : e^dag H e >= h(e) all unit e} <= V, where h(e) = C(compression of sigma to e^perp)^2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentCCKW')))
import numpy as np, glob
from scipy.optimize import linprog, minimize
from slib import *
from vproj import V3
rng = np.random.default_rng(7)
def perp(e):
    Q, _ = np.linalg.qr(np.column_stack([e, np.eye(3)])); return Q[:, 1:3]
def h(s, e): return C4(compF(s, perp(e/np.linalg.norm(e))))**2
def feats(e):  # e^dag H e = sum of real params: H = [[a,.,.],...] with 9 real params
    e = e/np.linalg.norm(e); M = np.outer(e.conj(), e)  # e^dag H e = sum_ij conj(e_i) H_ij e_j
    return np.real(np.array([M[0,0], M[1,1], M[2,2], 2*M[0,1].real, 2*M[0,2].real, 2*M[1,2].real, -2*M[0,1].imag, -2*M[0,2].imag, -2*M[1,2].imag]))
def Hmat(x):
    H = np.diag(x[:3]).astype(complex)
    for k, (i, j) in enumerate([(0,1),(0,2),(1,2)]): H[i, j] = x[3+k] + 1j*x[6+k]; H[j, i] = np.conj(H[i, j])
    return H
def minTrH(s, N=3000, rounds=4):
    E = [rng.standard_normal(3)+1j*rng.standard_normal(3) for _ in range(N)]
    hv = [h(s, e) for e in E]
    for rd in range(rounds):
        A = -np.array([feats(e) for e in E]); b = -np.array(hv)
        c = np.array([1, 1, 1, 0, 0, 0, 0, 0, 0.])
        res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)]*9, method='highs'); H = Hmat(res.x)
        # find worst violation by local search from active points
        act = np.argsort(A @ res.x - b)[-20:]
        new = []
        for i in act:
            f = lambda x: -(h(s, x[:3]+1j*x[3:]) - np.real(np.vdot(x[:3]+1j*x[3:], H @ (x[:3]+1j*x[3:])))/np.linalg.norm(x)**2)
            o = minimize(f, np.concatenate([E[i].real, E[i].imag]), method='Nelder-Mead', options={'maxiter': 800})
            new.append(o.x[:3]+1j*o.x[3:])
        E += new; hv += [h(s, e) for e in new]
    return res.fun, H
if __name__ == "__main__":
  files = sorted(glob.glob('../agentCCKW/adv3_2_*.npy'))[:10] + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy')) + ['np_3_1e-3.npy', 'np3_2_6_1e-3.npy']
  for f in files:
      P = psi_of_sigma(np.load(f)); s = sigma(P); s = s/np.trace(s).real; P = psi_of_sigma(s)
      L = lhs(P); t, H = minTrH(s); v3 = V3(s, rng, starts=10)
      print(f'{os.path.basename(f):18s} sumC2 {L:.6f}  minTrH {t:.6f}  V3 {v3:.6f}  ok? {t <= v3 + 1e-7}  eigH {np.round(np.linalg.eigvalsh(H), 4)}', flush=True)
