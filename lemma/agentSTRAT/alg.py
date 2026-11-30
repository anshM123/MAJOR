"""Per-site commutant algebras for the twirled doubled system and their irreps.

Strands: (A, B, B') for a site, group U (x) Ubar (x) Ubar, d = 3;
         (L, L', L'') for the logical register, d = 2.
The DPS level-2 extension of the doubled state omega on (L A^n):(L' B^n) lives (after twirling)
in  Alg_L (x) Alg^{(x) n}.
"""
import numpy as np, itertools

def perm_op(perm, d, k):
    D = d ** k
    M = np.zeros((D, D))
    for idx in itertools.product(range(d), repeat=k):
        out = [0] * k
        for i in range(k):
            out[perm[i]] = idx[i]
        a = np.ravel_multi_index(idx, (d,) * k)
        b = np.ravel_multi_index(out, (d,) * k)
        M[b, a] = 1
    return M

def ptrans(M, d, k, sys):
    T = M.reshape((d,) * (2 * k))
    axes = list(range(2 * k))
    for s in sys:
        axes[s], axes[s + k] = axes[s + k], axes[s]
    return T.transpose(axes).reshape(d ** k, d ** k)

def span_basis(ops):
    V = np.array([o.ravel() for o in ops])
    U, s, Vt = np.linalg.svd(V, full_matrices=False)
    r = (s > 1e-9).sum()
    return [Vt[i].reshape(ops[0].shape) for i in range(r)]

def irreps(basis, rng):
    """basis: list of real matrices spanning a *-algebra closed under transpose.
    returns list of (W, mult): W real isometry D x m with rho(a) = W.T a W an irrep."""
    D = basis[0].shape[0]
    herm = span_basis([b + b.T for b in basis] + [1j * (b - b.T) for b in basis])
    herm = [np.real(h) if np.abs(np.imag(h)).max() < 1e-12 else h for h in herm]
    # center
    nb = len(basis)
    Bv = np.array([b.ravel() for b in basis]).T  # D^2 x nb
    rows = []
    for b in basis:
        comm = [ (bi @ b - b @ bi).ravel() for bi in basis]
        rows.append(np.array(comm).T)
    Amat = np.vstack(rows)
    _, s, Vt = np.linalg.svd(Amat)
    null = Vt[(s > 1e-9).sum():]
    cen = [sum(c * b for c, b in zip(v, basis)) for v in null]
    z = sum(rng.normal() * (c + c.T) for c in cen)
    ev, evec = np.linalg.eigh(z)
    # group eigenvalues
    groups = []
    for i, e in enumerate(ev):
        if groups and abs(e - groups[-1][0]) < 1e-7:
            groups[-1][1].append(i)
        else:
            groups.append([e, [i]])
    h = sum(rng.normal() * (b + b.T) for b in basis)
    out = []
    for e, idx in groups:
        P = evec[:, idx]
        hh = P.T @ h @ P
        w, v = np.linalg.eigh(hh)
        vec = P @ v[:, 0]
        cyc = np.array([b @ vec for b in basis]).T
        U, s, _ = np.linalg.svd(cyc, full_matrices=False)
        m = (s > 1e-9).sum()
        W = U[:, :m]
        mult = len(idx) // m
        out.append((W, mult))
    return out

def site_data(d):
    k = 3
    perms = list(itertools.permutations(range(3)))
    basis = span_basis([ptrans(perm_op(p, d, k), d, k, [0]) for p in perms])
    Om = np.zeros(d * d);
    for i in range(d): Om[i * d + i] = 1
    Pi = np.outer(Om, Om) / d          # projector on max-ent of strands 0,1
    PiI = np.kron(Pi, np.eye(d))
    swap12 = perm_op((0, 2, 1), d, 3)
    return basis, PiI, swap12

if __name__ == "__main__":
    rng = np.random.default_rng(1)
    for d in (3, 2):
        basis, PiI, S = site_data(d)
        print("d =", d, "dim alg", len(basis))
        # check commutation with U x Ubar x Ubar
        from scipy.stats import unitary_group
        U = unitary_group.rvs(d, random_state=3)
        G = np.kron(np.kron(U, U.conj()), U.conj())
        print(" comm err", max(np.abs(G @ b - b @ G).max() for b in basis))
        irr = irreps(basis, rng)
        for W, mult in irr:
            rS = W.T @ S @ W; rP = W.T @ PiI @ W
            print("  irrep m=%d mult=%d" % (W.shape[1], mult), "rho(swap)=", np.round(rS, 4).tolist(),
                  "rho(Pi)=", np.round(rP, 4).tolist())
            # closure check
            err = max(np.abs(b @ W - W @ (W.T @ b @ W)).max() for b in basis)
            print("   invariance err", err)
