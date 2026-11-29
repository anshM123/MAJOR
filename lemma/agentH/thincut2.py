"""Agent H: two-replica LP + thin-copy localizers (from EP_{n-1} via thin-copy removal):
    E[ q_n(K C L^dag) ] >= 0,  C = P_z -/+ P_zbar,  K = k_1 (x) ... (x) k_{n-1} (x) P,  L = l_1 (x) ... (x) P,
P = I - |w><w| (a plane at the last site), k_s, l_s arbitrary 3x3.  K C L^dag has rank <= 2 and is thin at the
last copy, so q_n >= 0 follows from EP_{n-1} (thin-copy removal, [WZ Thm 7.2], [T2 Lemma 6.1]).
Cutting planes: alternating minimisation over k_s, l_s (each a Hermitian form), then re-solve the LP."""
import numpy as np, sys, itertools, time
from rep2 import Relax2, F2, q_loc_value, q_loc_row, solve_lp

I3 = np.eye(3)


def Pw(th):
    w = np.array([np.cos(th), 1j * np.sin(th), 0]); w = w / np.linalg.norm(w)
    return I3 - np.outer(w, w.conj())


def terms_of(ks, ls, P, sign):
    K = F2(list(ks) + [P], None); L = F2(list(ls) + [P], None)
    Kb = F2(list(ks) + [P], None, conj=True); Lb = F2(list(ls) + [P], None, conj=True)
    return [(1.0, K, L), (float(sign), Kb, Lb)]


def val(Lf, ks, ls, P, sign):
    return np.real(q_loc_value(Lf, terms_of(ks, ls, P, sign)))


def herm_form(f, shape):
    d = int(np.prod(shape)); E = np.eye(d)
    dg = np.array([f(E[i].reshape(shape)) for i in range(d)])
    M = np.diag(dg).astype(complex)
    for i in range(d):
        for j in range(i + 1, d):
            a = f((E[i] + E[j]).reshape(shape)); b = f((E[i] + 1j * E[j]).reshape(shape))
            M[i, j] = (a - dg[i] - dg[j]) / 2 - 1j * (b - dg[i] - dg[j]) / 2
            M[j, i] = np.conj(M[i, j])
    return M


def search(Lf, n, P, sign, rng, sweeps=10):
    cr = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
    ks = [cr(3, 3) for _ in range(n - 1)]; ls = [cr(3, 3) for _ in range(n - 1)]
    ks = [k / np.linalg.norm(k) for k in ks]; ls = [l / np.linalg.norm(l) for l in ls]
    last = None
    for sw in range(sweeps):
        for s in range(n - 1):
            for side in (0, 1):
                def f(v):
                    kk = list(ks); ll = list(ls)
                    if side == 0:
                        kk[s] = v
                    else:
                        ll[s] = v
                    return val(Lf, kk, ll, P, sign)
                M = herm_form(f, (3, 3))
                w, V = np.linalg.eigh(M)
                if side == 0:
                    ks[s] = V[:, 0].reshape(3, 3)
                else:
                    ls[s] = V[:, 0].reshape(3, 3)
        v = val(Lf, ks, ls, P, sign)
        if last is not None and abs(v - last) < 1e-12:
            break
        last = v
    return v, ks, ls


def base_cuts(R, n, thetas):
    cuts = []
    for th in thetas:
        for nthin in range(1, n + 1):
            mats = [I3] * (n - nthin) + [Pw(th)] * nthin
            for sign in (-1, 1):
                cuts.append(q_loc_row(R, terms_of(mats[:-1], mats[:-1], mats[-1], sign)))
    return cuts


if __name__ == '__main__':
    n = int(sys.argv[1]); iters = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    rng = np.random.default_rng(0)
    R = Relax2(n)
    print('n=%d orbits %d, base LP %.6f' % (n, R.norb, solve_lp(R).fun), flush=True)
    thetas = np.linspace(0, np.pi / 4, 9)
    cuts = base_cuts(R, n, thetas)
    res = solve_lp(R, extra=cuts)
    print('thin-copy base cuts: %.6f' % res.fun, flush=True)
    for it in range(iters):
        Lf = R.full(res.x)
        best = None
        for th in thetas[[0, 2, 4, 6, 8]]:
            for sign in (-1, 1):
                for trial in range(2):
                    v, ks, ls = search(Lf, n, Pw(th), sign, rng)
                    if best is None or v < best[0]:
                        best = (v, ks, ls, th, sign)
        print(' it %d: most violated %.3e (theta %.3f sign %d)' % (it, best[0], best[3], best[4]), flush=True)
        if best[0] > -1e-10:
            break
        row = q_loc_row(R, terms_of(best[1], best[2], Pw(best[3]), best[4]))
        cuts.append(row / np.abs(row).max())
        res = solve_lp(R, extra=cuts)
        print('   LP: %.6f' % res.fun, flush=True)
    np.save('thincut2_n%d_x.npy' % n, res.x)
