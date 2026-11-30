"""Solve the Clifford-symmetrised Gram SDP (gramsdp.py) for min q_N over ((N,2,2))_3 codes.

usage: python3 solve_gram.py N [flags]
flags: real   (impose the symmetry of real projectors: types 5 <-> 6)
       noG    (drop the G-based PSD constraints)  noproj (drop projector rows)  nocap (drop 3^N I - G caps)
       noshadow
"""
import sys, time, pickle, os
import numpy as np
import cvxpy as cp
import gramsdp as GS

TR = [0, 2, 1, 3, 4, 6, 5]


def build(N, flags=()):
    t0 = time.time()
    md = GS.Model(N)
    cache = f'model_N{N}.pkl'
    if os.path.exists(cache):
        with open(cache, 'rb') as fh:
            Gm, blocks = pickle.load(fh)
    else:
        Gm = md.Gmap()
        blocks = md.blocks()
        with open(cache, 'wb') as fh:
            pickle.dump((Gm, blocks), fh)
    print(f'model built N={N}: M={md.M}, blocks={len(blocks)}, {time.time()-t0:.1f}s', flush=True)
    return md, Gm, blocks


def solve(N, flags=(), solver='CLARABEL', verbose=False):
    md, Gm, blocks = build(N, flags)
    M = md.M
    sc = 3.0 ** N
    y = cp.Variable(M)
    cons = []
    # hermiticity / symmetries
    for i, n in enumerate(md.mons):
        nt = tuple(n[t] for t in TR)
        j = md.idx[nt]
        if j > i:
            cons.append(y[i] == y[j])
        if 'real' in flags:
            nr = list(n); nr[5], nr[6] = n[6], n[5]
            j2 = md.idx[tuple(nr)]
            if j2 > i:
                cons.append(y[i] == y[j2])
    cons.append(y[md.diag_index(0)] == 4)
    if 'noproj' not in flags:
        R, lhs = md.proj_rows()
        Rm = 2 / 3 ** N * R
        for k in range(N + 1):
            row = np.zeros(M, complex); row[lhs[k]] += 1; row -= Rm[k]
            cons.append(row.real @ y == 0)
            if abs(row.imag).max() > 1e-12:
                cons.append(row.imag @ y == 0)
    # balance
    cons.append(Gm[md.diag_index(1)].real @ y == 0)
    cons.append(y[md.diag_index(1)] == 0)
    # enumerators
    Ac = md.Aj_coeffs()
    Bc = md.Bj_coeffs(Gm).real
    if 'noshadow' not in flags:
        Sh = md.shadow_matrix() @ Ac
        cons.append(Sh @ y >= 0)
    cons.append(Ac @ y >= 0)
    cons.append(Bc @ y - Ac @ y >= 0)
    Iv = md.identity_vec()
    Hm = np.eye(M)
    fam = {'H': (Hm / sc, 0.0)}
    if 'noG' not in flags:
        fam['G'] = (Gm / sc, 0.0)
        fam['GH'] = ((Gm - 0.5 * Hm) / sc, 0.0)
        if 'nocap' not in flags:
            fam['capG'] = (-Gm / sc, 1.0)
            fam['capGH'] = (-(Gm - 0.5 * Hm) / sc, 1.0)
    nblk = 0
    for mu, C, info in blocks:
        s = C.shape[0]
        Cf = C.reshape(s * s, M)
        CI = Cf @ Iv
        for name, (Lmap, cI) in fam.items():
            A = Cf @ Lmap  # (s*s, M)
            const = cI * CI
            Re = (A.real @ y + const.real)
            Im = (A.imag @ y + const.imag)
            if s == 1:
                cons.append(Re >= 0)
                continue
            ReM = cp.reshape(Re, (s, s), order='C'); ImM = cp.reshape(Im, (s, s), order='C')
            if abs(A.imag).max() < 1e-13 and abs(const.imag).max() < 1e-13:
                X = ReM
            else:
                X = cp.bmat([[ReM, -ImM], [ImM, ReM]])
            Xs = (X + X.T) / 2
            cons.append(Xs >> 0)
            nblk += 1
    qc = md.q_coeffs(Bc)
    obj = cp.Minimize(qc @ y)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    prob.solve(solver=solver, verbose=verbose)
    print(f'N={N} flags={flags}: status {prob.status}, min q = {prob.value:.6f}  ({time.time()-t0:.1f}s, {nblk} PSD blocks)',
          flush=True)
    yv = y.value
    A = Ac @ yv; B = Bc @ yv
    print('  A =', np.round(A, 4))
    print('  B =', np.round(B, 4))
    return prob.value, yv, md


if __name__ == '__main__':
    N = int(sys.argv[1])
    flags = tuple(sys.argv[2:])
    val, yv, md = solve(N, flags)
    np.save(f'y_N{N}_{"_".join(flags) or "base"}.npy', yv)
