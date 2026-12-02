"""agentFOS library: FO# at d=2, n=3 in Pauli/Bloch form.
psi = (u0|0>_L + u1|1>_L)/sqrt2 on A,B,C,L (index order A,B,C,L), normalised; rho_L = I/2 for orthonormal frames.
R_j[mu,nu] = <sigma_mu^(j) sigma_nu^(L)>  (4x4, R[0,0]=1).
Sector value (orthonormal frames):  g_j = min_{Lambda in SO+(1,3)} [ Lambda_00 - sum_i s_i^T Lambda r_i ],  r_i = R_j[i,:] (i=1..3)
   computed exactly as  r2+r3+r4-r1 of the 4x4 two-copy matrix P_j  (agentT23 gval).
Components: (D^j)^2 = (3+m_j-m_k-m_l)/8, (D^ABC)^2 = (sum m - 1)/8,  m_j = tau_j - a_j.
FO#  : Exc := sum_j g_j + 2 sum_j D^j_U D^j_V - 6 D^ABC_U D^ABC_V >= 0.
"""
import numpy as np, itertools
sy = np.array([[0, -1j], [1j, 0]])
PA = [np.eye(2), np.array([[0, 1], [1, 0]], dtype=complex), sy, np.diag([1., -1.]).astype(complex)]
J = np.kron(sy, sy)

def op(site_ops):  # dict site(0..3)->2x2
    M = np.array([[1.0 + 0j]])
    for s in range(4): M = np.kron(M, site_ops.get(s, np.eye(2)))
    return M

PAULI2 = {(j, mu, nu): op({j: PA[mu], 3: PA[nu]}) for j in range(3) for mu in range(4) for nu in range(4)}

def psi_from(U):
    return (np.kron(U[0], [1, 0]) + np.kron(U[1], [0, 1])) / np.sqrt(2)

def Rmat(psi, j):
    return np.array([[np.real(np.vdot(psi, PAULI2[(j, mu, nu)] @ psi)) for nu in range(4)] for mu in range(4)])

def rho2(psi, j):
    """2-qubit marginal on (j, L), ordered j then L."""
    T = psi.reshape(2, 2, 2, 2)
    T = np.moveaxis(T, [j, 3], [0, 1]).reshape(4, 4)
    return T @ T.conj().T

def gval_P(P):
    P = (P + P.conj().T) / 2
    w, Q = np.linalg.eigh(P)
    sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ J @ P.conj() @ J @ sq
    r = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R + R.conj().T) / 2), 0, None)))[::-1]
    return r[1] + r[2] + r[3] - r[0]

FSW = np.zeros((16, 16))
for a in range(4):
    for b in range(4): FSW[4 * a + b, 4 * b + a] = 1

def Pj(U, V, j):
    """4x4 P_j[(k,l),(k',l')] = <u_k v_l|(1-F_j)|u_k' v_l'>, via the (j)-marginal transition operators."""
    # <u_k v_l|(1-F_j)|u_k' v_l'> = <u_k|u_k'><v_l|v_l'> - Tr[ X_{k'k} Y_{l'l} ]  with X_{k'k}=Tr_{rest}|u_k'><u_k| on site j
    def red(x, y):
        X = np.moveaxis(x.reshape(2, 2, 2), j, 0).reshape(2, 4); Y = np.moveaxis(y.reshape(2, 2, 2), j, 0).reshape(2, 4)
        return X @ Y.conj().T   # Tr_rest |x><y|
    P = np.zeros((4, 4), dtype=complex)
    for k in range(2):
        for l in range(2):
            for k2 in range(2):
                for l2 in range(2):
                    a = np.vdot(U[k], U[k2]) * np.vdot(V[l], V[l2])
                    b = np.trace(red(U[k2], U[k]) @ red(V[l2], V[l]))  # <u_k v_l|F|u_k' v_l'> = Tr[(|u_k'><u_k|)_j (|v_l'><v_l|)_j] ... swap
                    P[2 * k + l, 2 * k2 + l2] = a - b
    return P

def gvals(U, V):
    return [gval_P(Pj(U, V, j)) for j in range(3)]

def am(psi):
    a = []; m = []
    for j in range(3):
        R = Rmat(psi, j); aj = np.sum(R[1:, 0] ** 2); tj = np.sum(R[1:, 1:] ** 2)
        a.append(aj); m.append(tj - aj)
    return np.array(a), np.array(m)

def comps(psi):
    _, m = am(psi)
    D = [(3 + m[j] - m[(j + 1) % 3] - m[(j + 2) % 3]) / 8 for j in range(3)]
    X = (m.sum() - 1) / 8
    return np.sqrt(np.clip(D, 0, None)), np.sqrt(max(X, 0))

def excess(U, V, c=-3.0):
    g = gvals(U, V); DU, XU = comps(psi_from(U)); DV, XV = comps(psi_from(V))
    return sum(g) + 2 * np.dot(DU, DV) + 2 * c * XU * XV, g, DU, DV, XU, XV

def kron(*a):
    out = np.array([1.0 + 0j])
    for x in a: out = np.kron(out, x)
    return out

def families():
    e = np.eye(2, dtype=complex)
    phi = (kron(e[0], e[0]) + kron(e[1], e[1])) / np.sqrt(2)
    phim = (kron(e[0], e[0]) - kron(e[1], e[1])) / np.sqrt(2)
    psi = (kron(e[0], e[1]) + kron(e[1], e[0])) / np.sqrt(2)
    k = lambda s: kron(*[e[int(ch)] for ch in s])
    ghz = (k('000') + k('111')) / np.sqrt(2)
    return {
        'onesite': ([k('000'), k('100')], [k('000'), k('100')]),
        'GHZ': ([k('000'), k('111')], [k('000'), k('111')]),
        'F2': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], phi), kron(e[1], phi)]),
        'F1': ([kron(e[0], phi), kron(e[1], phi)], [k('001'), k('101')]),
        'recomb': ([k('000'), k('001')], [k('110'), k('111')]),
        'Bell': ([kron(phi, e[0]), kron(psi, e[0])], [kron(psi, e[0]), kron(phi, e[0])]),
        'BellSame': ([kron(phi, e[0]), kron(psi, e[0])], [kron(phi, e[0]), kron(psi, e[0])]),
        'F4': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], phim), kron(e[1], phim)]),
        'F4psi': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], psi), kron(e[1], psi)]),
        'GHZvs0': ([ghz, k('000')], [ghz, k('000')]),
    }

def rand_frame(rng):
    Z = rng.standard_normal((8, 2)) + 1j * rng.standard_normal((8, 2)); Q, _ = np.linalg.qr(Z)
    return [Q[:, 0], Q[:, 1]]

def orth(U):
    Q, _ = np.linalg.qr(np.stack(U, 1)); return [Q[:, 0], Q[:, 1]]
