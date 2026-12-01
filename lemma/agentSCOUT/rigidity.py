"""(b) Is the sharp functional l(g) = sum_T ((7/3)^|T| - 1/3) g(T) the ONLY valid linear inequality in the
sector/purity coordinates that touches the equality face?  Any valid inequality lam >= 0 that appears in a
positive decomposition of l must (i) vanish at every equality point C0 and (ii) be stationary there along every
rank-2 tangent direction.  We compute the space Lambda of such lam (in h-coordinates h_J = ||Tr_J C||^2,
an invertible linear image of g)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np, itertools
from scout import *
from fams import equality

def embed(TJ, n, J):
    """Tr_J C (on J^c) -> (Tr_J C) (x) I_J as 3^n matrix, sites in original order."""
    keep = [j for j in range(n) if j not in J]
    T = TJ.reshape((3,)*(2*len(keep)))
    # build full tensor with identity on J
    out = np.zeros((3,)*(2*n), complex)
    full = T
    for j in sorted(J):
        pass
    # einsum construction
    letters = 'abcdefghijklmnop'
    rows = [letters[i] for i in range(n)]; cols = [letters[n+i].upper() if False else letters[n+i] for i in range(n)]
    src = ''.join(rows[j] for j in keep) + ''.join(cols[j] for j in keep)
    ops = [T]; subs = [src]
    for j in J:
        ops.append(np.eye(3)); subs.append(rows[j]+cols[j])
    res = np.einsum(','.join(subs)+'->'+''.join(rows)+''.join(cols), *ops)
    return res.reshape(3**n, 3**n)

def tangent_basis(C0, n):
    D = 3**n
    u, s, vh = np.linalg.svd(C0); U = u[:, :2]; V = vh[:2].conj().T
    dirs = []
    for a in range(D):
        for k in range(2):
            for ph in (1, 1j):
                E = np.zeros((D, 2), complex); E[a, k] = ph
                dirs.append(E@V.conj().T); dirs.append(U@E.conj().T)
    return dirs

Js = lambda n: [frozenset(J) for k in range(n+1) for J in itertools.combinations(range(n), k)]

def constraints(n, sharp=True):
    rows = []
    P = np.diag([1, 1, 0]).astype(complex); E0 = np.zeros((3, 3)); E0[0, 0] = 1
    for j in range(n):
        C0 = np.array([[1.0+0j]])
        for i in range(n): C0 = np.kron(C0, P if i == j else E0)
        h0 = trnorms(C0, n); JJ = Js(n)
        rows.append(np.array([h0[J] for J in JJ]))
        G = {J: embed(ptrace(C0, n, J), n, J) for J in JJ}
        for N in tangent_basis(C0, n):
            rows.append(np.array([2*np.vdot(G[J], N).real for J in JJ]))
    A = np.array(rows)
    return A, Js(n)

if __name__ == "__main__":
    for n in (1, 2, 3, 4):
        A, JJ = constraints(n)
        sv = np.linalg.svd(A, compute_uv=False)
        rk = (sv > 1e-9*sv[0]).sum()
        # the sharp functional in h-coords: (q - mu||C||^2) = sum_J (-s)^|J| h_J - mu h_empty
        ell = np.array([(-S)**len(J) for J in JJ]); ell[0] -= mu(n)
        print(f"n={n}: coordinates {len(JJ)}, rank of constraints {rk}, dim Lambda = {len(JJ)-rk}; "
              f"|A ell| = {np.abs(A@ell).max():.2e}")
        # S_n symmetric version: coordinates = |J| levels
        L = np.zeros((len(JJ), n+1))
        for i, J in enumerate(JJ): L[i, len(J)] = 1
        As = A@L; svs = np.linalg.svd(As, compute_uv=False); rks = (svs > 1e-9*svs[0]).sum()
        print(f"      permutation-symmetric coords {n+1}: rank {rks}, dim Lambda_sym = {n+1-rks}")
