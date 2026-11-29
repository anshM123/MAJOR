"""Fast evaluation of twirled induction cuts  E_O Q^{-+}_{n-1}( (G_1..G_{n-2} (x) V) O z ).
Closed forms for the O(3)-twirl of (G(x)G)^dag {I,F,D} (G(x)G) and of the merged pair."""
import numpy as np, itertools
from scipy.optimize import minimize

trE = np.array([1., 3., 5.])

def site_coeffs(G):
    """returns dict O -> 3-vector c_j = Tr[E_j (GxG)^dag O (GxG)]/Tr E_j, O in I,F,D."""
    H = G.conj().T @ G
    S = G.conj().T @ G.conj()
    trH = np.real(np.trace(H)); trH2 = np.real(np.trace(H @ H)); trHHb = np.real(np.trace(H @ H.conj()))
    I_ = np.array([trHHb / 3, (trH**2 - trH2) / 2, (trH**2 + trH2) / 2 - trHHb / 3])
    F_ = np.array([trHHb / 3, -(trH**2 - trH2) / 2, (trH**2 + trH2) / 2 - trHHb / 3])
    ts = abs(np.trace(S))**2; ns = np.linalg.norm(S)**2
    D_ = np.array([ts / 3, 0.0, ns - ts / 3])
    return {'I': I_ / trE, 'F': F_ / trE, 'D': D_ / trE}

# basic two-site contractions.  H[a3,a4,a3',a4'] ; t(A,B) = Tr[(A_3 (x) B_4)(H (x) H)]
def pair_coeffs(V):
    H = (V.conj().T @ V).reshape(3, 3, 3, 3)
    S = (V.conj().T @ V.conj()).reshape(3, 3, 3, 3)  # S[a3,a4,b3,b4], rep1=(a3a4), rep2=(b3b4)
    # (H(x)H)[(a3 a4)(b3 b4),(a3' a4')(b3' b4')] = H[a3,a4,a3',a4'] H[b3,b4,b3',b4']
    # local ops on site 3 act on (a3,b3) ; matrix element A[(a3 b3),(a3' b3')]
    def t(A, B, M):
        # Tr[(A3 x B4) M] with M = H x H, sum over all
        return np.real(np.einsum('xyuv,zwst,uvst... ->', A, B, M) if False else 0)
    # implement directly with explicit op tensors
    I3 = np.eye(3)
    ops = {'I': np.einsum('ac,bd->abcd', I3, I3),            # [a,b,a',b']
           'F': np.einsum('ad,bc->abcd', I3, I3),
           'D': np.einsum('ab,cd->abcd', I3, I3)}
    HH = np.einsum('ijkl,mnop->imjnkolp', H, H)  # [a3,b3,a4,b4,a3',b3',a4',b4']
    ss = np.einsum('ijkl,mnop->ikjlmonp', S, S.conj())  # s[a3,b3,a4,b4] s*[a3',b3',a4',b4']
    out = {}
    names = ['I', 'F', 'D']
    T = {}
    for A in names:
        for B in names:
            # Tr[(A x B) HH] = sum A[a3',b3',a3,b3] B[a4',b4',a4,b4] HH[a3,b3,a4,b4,a3',b3',a4',b4']
            T[('H', A, B)] = np.real(np.einsum('pqab,rscd,abcdpqrs->', ops[A], ops[B], HH))
            T[('S', A, B)] = np.real(np.einsum('pqab,rscd,abcdpqrs->', ops[A], ops[B], ss))
    # E_j in terms of ops: E0 = D/3, E1 = (I - F)/2, E2 = (I + F)/2 - D/3
    Ecoef = [{'D': 1/3}, {'I': .5, 'F': -.5}, {'I': .5, 'F': .5, 'D': -1/3}]
    # (H x H) F  -> Tr[(A x B)(HxH)(F x F)] = T[(AF, BF)] with IF=F, FF=I, DF=D
    mulF = {'I': 'F', 'F': 'I', 'D': 'D'}
    res = {}
    for O in ['I', 'F', 'D']:
        M = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                val = 0
                for A, ca in Ecoef[i].items():
                    for B, cb in Ecoef[j].items():
                        if O == 'I':
                            val += ca * cb * T[('H', A, B)]
                        elif O == 'F':
                            val += ca * cb * T[('H', mulF[A], mulF[B])]
                        else:
                            val += ca * cb * T[('S', A, B)]
                M[i, j] = val / (trE[i] * trE[j])
        res[O] = M
    return res

def comb(c, a, b, cI):  # 2F - I  and 2D - I
    return {'X': 2 * c['F'] - c['I'], 'Y': 2 * c['D'] - c['I'], 'N': c['I']}

def cut_value(params, n, Etens, sign):
    k = n - 2
    Gs = [(params[18*s:18*s+9] + 1j*params[18*s+9:18*s+18]).reshape(3, 3) for s in range(k)]
    V = (params[18*k:18*k+27] + 1j*params[18*k+27:18*k+54]).reshape(3, 9)
    sc = [site_coeffs(G) for G in Gs]
    pc = pair_coeffs(V)
    vals = {}
    for key in ['X', 'Y', 'N']:
        vecs = [comb(c, 0, 0, 0)[key] for c in sc]
        mat = comb(pc, 0, 0, 0)[key]
        T = Etens
        for v in vecs:
            T = np.tensordot(v, T, axes=([0], [0]))
        vals[key] = np.real(np.tensordot(mat, T, axes=([0, 1], [0, 1])))
    return (vals['X'] + sign * vals['Y']) / 2 ** n, vals['N']

def cut_row_from(params, n, sign, C, RN):
    """linear functional on p (symmetric compositions) for this cut."""
    rows = []
    idx = {c: i for i, c in enumerate(C)}
    # e-tensor basis: unit e on composition c
    out = np.zeros(len(C))
    for i, c in enumerate(C):
        Et = np.zeros([3] * n)
        for tau in itertools.product(range(3), repeat=n):
            if (tau.count(0), tau.count(1), tau.count(2)) == c:
                Et[tau] = 1.0
        out[i] = cut_value(params, n, Et, sign)[0]
    return out @ RN

def etensor(e_comp, C, n):
    Et = np.zeros([3] * n)
    idx = {c: i for i, c in enumerate(C)}
    for tau in itertools.product(range(3), repeat=n):
        Et[tau] = e_comp[idx[(tau.count(0), tau.count(1), tau.count(2))]]
    return Et
