"""V_emb: max over isometries W: C^3 -> (C^2)^{x m} of sum_i C(rho_{L B_i})^2.  By OV's N-qubit monogamy (applied
to the pure state on L (B_1..B_m) C) V(sigma) >= V_emb.  Compare with sumC2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
sys.path.insert(0, os.path.abspath('../agentCCKW'))
from tlib import conc as concT4
def red(rhoE, m, i):  # rhoE: (2*2^m)x(2*2^m), order L,B1..Bm ; return rho_{L B_i}
    D = 2**m; R = rhoE.reshape([2]+[2]*m+[2]+[2]*m)
    # trace all B_j, j != i
    letters = 'abcdefghij'; L1, L2 = 'x', 'y'
    s1 = [L1] + [letters[j] if j != i else 'p' for j in range(m)]
    s2 = [L2] + [letters[j] if j != i else 'q' for j in range(m)]
    return torch.einsum(''.join(s1)+''.join(s2)+'->xpyq', R).reshape(4, 4)
def Vemb(P, rng, m=2, starts=4):
    s = torch.tensor(sigma(P)); s = s/torch.real(torch.trace(s)); D = 2**m; best = (-1, None)
    def f(x):
        p = torch.tensor(x, requires_grad=True); W = orthT(torch.complex(p[:3*D], p[3*D:]).reshape(D, 3))
        K = torch.kron(torch.eye(2, dtype=W.dtype), W); rE = K @ s @ K.conj().T
        v = -sum(concT4(red(rE, m, i))**2 for i in range(m)); v.backward()
        return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        o = minimize(f, rng.standard_normal(6*D), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        if -o.fun > best[0]: best = (-o.fun, o.x)
    return best
if __name__ == '__main__':
    rng = np.random.default_rng(2)
    for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy']:
        P = normP(np.load(f)); v2, _ = Vemb(P, rng, 2, 6); v3, _ = Vemb(P, rng, 3, 4)
        print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.6f}  Vemb2 {v2:.6f}  Vemb3 {v3:.6f}', flush=True)
