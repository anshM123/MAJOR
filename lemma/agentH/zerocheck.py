import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import Q_def, SA_SB
rng = np.random.default_rng(0)
def iso1():
    a = rng.standard_normal(3); b = rng.standard_normal(3); b -= (a@b)/(a@a)*a; b *= np.linalg.norm(a)/np.linalg.norm(b)
    return a + 1j*b
n = 5
v, vp = iso1(), iso1(); X = rng.standard_normal(27)
for pos in [(0, 1), (1, 4), (3, 4)]:
    # place v at pos[0], v' at pos[1], X on the rest
    rest = [s for s in range(n) if s not in pos]
    T = np.einsum('a,b,c->abc', v, vp, X).reshape([3]*5)
    order = list(pos) + rest
    T = np.transpose(T, np.argsort(order)).ravel(); T /= np.linalg.norm(T)
    Z = T.reshape([3]*5)
    c = np.array([0.6, 0.5j, 0.2]); xc = np.einsum('abcde,e->abcd', Z, c).ravel()
    SA, SB = SA_SB(xc, 4)
    w = np.array([0.3, 1.0, 0.4]); w /= np.linalg.norm(w); P = np.eye(3) - np.outer(w, w)
    z2 = np.einsum('abcde,fe->abcdf', Z, P).ravel(); z2b = np.einsum('abcde,fe->abcdf', Z.conj(), P).ravel()
    # q_5(P_a - P_b) with a = P z, b = P zbar  via S-type sums
    def qform(C):
        s = 0
        import itertools
        for r in range(6):
            for J in itertools.combinations(range(5), r):
                Ct = C.reshape([3]*10)
                keep = [s_ for s_ in range(5) if s_ not in J]
                M = np.einsum(Ct, list(range(10)), [k for k in keep] + [5+k for k in keep]) if False else None
                # partial trace over J
                idx = list(range(10))
                for j in J: idx[5+j] = idx[j]
                out = [k for k in keep] + [5+k for k in keep]
                M = np.einsum(Ct, idx, out)
                s += (-0.5)**r * np.linalg.norm(M)**2
        return s
    C = np.outer(z2, z2.conj()) - np.outer(z2b, z2b.conj())
    print(pos, 'Q5(z*)=%.2e' % Q_def(T, 5), ' slice Q-_4=%.3e Q+_4=%.3e' % (0.5*(SA-SB), 0.5*(SA+SB)), ' thin(real w) q5=%.3e' % qform(C))
