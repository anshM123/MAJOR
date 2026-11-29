"""Block-by-block exclusion test of agent D's exact two-replica pseudo-enumerator (n = 4 or 5).
Pins every degree-4 moment to the witness, then for a set of degree-6 PSD blocks maximises the common
minimum-eigenvalue margin t (t <= 1).  t < 0 means that set of blocks alone excludes the witness."""
import numpy as np, sys, itertools, contextlib, io
import scipy.sparse as sp
import clarabel
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from rep3 import Relax, MIDX

coef = {'I': (1, 1, 1), 'F': (1, -1, 1), 'D': (3, 0, 0)}
slot4 = {'I': ((0, 3), (1, 4), (2, 5)), 'F': ((0, 4), (1, 3), (2, 5)), 'D': ((0, 1), (2, 5), (3, 4))}


def witness_pins(R):
    n = R.n
    with contextlib.redirect_stdout(io.StringIO()):
        import exact_cert
    C, p, ok, Q = exact_cert.exact_vertex(n)
    _, RN = exact_cert.sym_exact(exact_cert.Nq, n)
    e = exact_cert.matvec(RN, p)
    cidx = {c: i for i, c in enumerate(C)}
    pins = {}
    for O in itertools.product('IFD', repeat=n):
        tot = Fr(0)
        for tau in itertools.product(range(3), repeat=n):
            w = 1
            for s in range(n):
                w *= coef[O[s]][tau[s]]
            if w:
                tot += w * e[cidx[(tau.count(0), tau.count(1), tau.count(2))]]
        o = R.orbit_of([MIDX[tuple(sorted(slot4[x]))] for x in O])
        assert pins.get(o, tot) == tot
        pins[o] = tot
    return pins, Q


def margin(R, keep, pins):
    nx = R.norb + 1
    E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits] + [(o, float(v)) for o, v in pins.items()]
    Aeq = np.zeros((len(E), nx)); beq = np.zeros(len(E))
    for r, (o, v) in enumerate(E):
        Aeq[r, o] = 1; beq[r] = v
    As, bs, cones = [sp.csr_matrix(Aeq)], [beq], [clarabel.ZeroConeT(len(E))]
    t_ub = np.zeros((1, nx)); t_ub[0, -1] = 1
    As.append(sp.csr_matrix(t_ub)); bs.append(np.array([1.0])); cones.append(clarabel.NonnegativeConeT(1))
    nb = 0
    for bl in R.blocks:
        if not keep(bl):
            continue
        nb += 1
        bname, lam, size, pairs, rows = bl
        order = sorted(range(len(pairs)), key=lambda r: (pairs[r][1], pairs[r][0]))
        scale = np.array([1.0 if pairs[r][0] == pairs[r][1] else np.sqrt(2) for r in order])
        diag = np.array([1.0 if pairs[r][0] == pairs[r][1] else 0.0 for r in order])
        Ablk = np.hstack([-(rows[order] * scale[:, None]), diag[:, None]])
        As.append(sp.csr_matrix(Ablk)); bs.append(np.zeros(len(order)))
        cones.append(clarabel.NonnegativeConeT(1) if size == 1 else clarabel.PSDTriangleConeT(size))
    if nb == 0:
        return None
    q = np.zeros(nx); q[-1] = -1
    st = clarabel.DefaultSettings(); st.verbose = False
    s = clarabel.DefaultSolver(sp.csc_matrix((nx, nx)), q, sp.vstack(As).tocsc(), np.concatenate(bs), cones, st)
    sol = s.solve()
    return -sol.obj_val, str(sol.status)


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    R = Relax(n)
    pins, Qw = witness_pins(R)
    print('witness Q = %s; %d pinned degree-4 orbits; Q recomputed from pins = %.6f' % (
        Qw, len(pins), sum(R.obj[o] * float(v) for o, v in pins.items())))
    print('all blocks          :', margin(R, lambda bl: True, pins))
    print('charge-1 (z z zbar) :', margin(R, lambda bl: bl[0] == 'zzzb', pins))
    print('charge-3 (z z z)    :', margin(R, lambda bl: bl[0] == 'zzz', pins))
    res = []
    for lam in sorted(set(bl[1] for bl in R.blocks)):
        for b in ['zzzb', 'zzz']:
            m = margin(R, lambda bl, lam=lam, b=b: bl[1] == lam and bl[0] == b, pins)
            res.append((m[0], b, lam, m[1]))
    res.sort()
    print('single blocks, most violating first:')
    for r in res[:25]:
        print('   margin %.4e  %-5s %s  %s' % r)
