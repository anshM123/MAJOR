"""Agent I: cutting-plane interior-point method for the PPT-constrained four-replica certificate.

Relaxation of PPT: for chosen directions q in the K2 (partially transposed) blocks, impose q^T (Gamma_s Y) q >= 0
(rank-one cuts), or V^T (Gamma_s Y) V >= 0 (small PSD cuts).  Moment side (solved by pd2 = G's HKM primal-dual):
    min c.x  s.t.  sqrt(d_k) G1_k(x) - [Gamma^T B(s)]_k >= 0 for all K1 blocks k (triv: with x; non-triv: B only),
                   S_cut >= 0,      B(s) = sum_cuts V S_cut V^T
Its value is an UPPER bound on the PPT value (a moment witness); the dual matrices X_k are the certificate Yhat_k.
Rounds add the negative eigenvectors of Gamma_s(Yhat) as new cuts.
usage: python3 cpppt.py n lams obj iso ptmode rounds [maxcuts_per_block]"""
import sys, os, time, pickle
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG')
import numpy as np
import ppt, pd2

HERE = os.path.dirname(os.path.abspath(__file__))


class CutMaps:
    """R(q) = Gamma_s^T(q q^T) in K1 coordinates, batched over many q (K2 block kappa')."""
    def __init__(self, Ld, use=None):
        self.Ld = Ld
        self.use = use
        n, ms, N = Ld.n, Ld.ms, Ld.N
        self.pre = {}
        for s in Ld.sites:
            rest = N // ms[s]
            perm = [t for t in range(n) if t != s] + [s]
            K1r = []
            for ki, k in enumerate(Ld.K1.kappas):
                if use is not None and ki not in use:
                    K1r.append(None); continue
                d, m = k['d'], k['m']
                T = k['Uf'].reshape(ms + [d * m])
                T = np.transpose(T, perm + [n]).reshape(rest, ms[s], d, m)
                K1r.append(np.ascontiguousarray(T))
            K2r = []
            for k in Ld.K2[s].kappas:
                d, m = k['d'], k['m']
                T = k['Uf'].reshape(ms + [d * m])
                T = np.transpose(T, perm + [n]).reshape(rest, ms[s], d, m)
                K2r.append(np.ascontiguousarray(T))
            self.pre[s] = (K1r, K2r, rest, ms[s])

    def R(self, s, k2, Q):
        """Q: (C, m') columns = directions in K2 block k2 at site s.  Returns list over K1 kappas of (C, m, m)."""
        K1r, K2r, rest, ns = self.pre[s]
        T2 = K2r[k2]                                     # (rest, ns, d', m')
        # u_{c,a} = U'_a q_c / d'^(1/4)  -> (C, d', rest, ns)
        Uq = np.einsum('rjam,cm->carj', T2, Q, optimize=True)
        C, d2 = Uq.shape[0], Uq.shape[1]
        Uq = Uq.reshape(C * d2, rest, ns)
        out = []
        for T1 in K1r:
            if T1 is None:
                out.append(None); continue
            rr, _, d, m = T1.shape
            acc = np.zeros((C * d2, m, m))
            for a in range(d):
                W = np.einsum('rik,crj->cijk', T1[:, :, a, :], Uq, optimize=True)   # (C d2, ns, ns, m)
                acc += np.einsum('cijk,cjil->ckl', W, W, optimize=True)
            acc = acc.reshape(C, d2, m, m).sum(axis=1)
            out.append(0.5 * (acc + acc.transpose(0, 2, 1)))
        return out


def upper(M):
    iu = np.triu_indices(M.shape[-1])
    return M[..., iu[0], iu[1]]


class CP:
    def __init__(self, n, lams, obj, iso, ptmode, no_std=False):
        self.P = ppt.Problem(n, lams, obj, iso, ptmode)
        P = self.P
        self.skip = set()
        if no_std:     # replica-standard K1 components never meet the twisted subspace
            for li, Ld in enumerate(P.L):
                for ki, k in enumerate(Ld.K1.kappas):
                    if k['label'][1] == (2, 1):
                        self.skip.add((li, ki))
        self.maps = [CutMaps(Ld, None if not no_std else {ki for ki in range(len(Ld.K1.kappas)) if (li, ki) not in self.skip})
                     for li, Ld in enumerate(P.L)]
        self.f = P.Nn.shape[1]
        # triv K1 data in upper-entry convention:  F0 = sqrt(d) G1(x0), A_x = sqrt(d) rows @ N
        self.triv = {}
        for li, Ld in enumerate(P.L):
            rows = pickle.load(open(os.path.join(HERE, 'rows_n%d_%s.pkl' % (n, ''.join(map(str, Ld.lam)))), 'rb'))
            rd = {lab: (r, rw) for lab, r, rw in rows}
            for ki, k in enumerate(Ld.K1.kappas):
                if k['triv']:
                    r, rw = rd[k['label']]
                    B = np.sqrt(k['d']) * rw
                    self.triv[(li, ki)] = (pd2.unpack(B @ P.x0, r), np.ascontiguousarray(B @ P.Nn))
            del rows, rd
        # cuts: per lam list of (s, k2, V (m', r))
        self.cuts = [[] for _ in P.L]
        self.coef = [[] for _ in P.L]     # per cut: list over K1 kappas of (nvars_cut, svec_m) coefficient (upper)

    def add_cut(self, li, s, k2, V):
        r = V.shape[1]
        mp = self.maps[li]
        if r == 1:
            Rl = mp.R(s, k2, V.T)
            coefs = [None if X is None else -upper(X) for X in Rl]                # (1, svec)
        else:
            iu = np.triu_indices(r)
            Qs = []
            for a, b in zip(*iu):
                Qs.append(V[:, a] if a == b else V[:, a] + V[:, b])
            Rl = mp.R(s, k2, np.array(Qs))
            Rd = mp.R(s, k2, V.T)                          # (r, m, m) singles
            coefs = []
            for ki in range(len(Rl)):
                if Rl[ki] is None:
                    coefs.append(None); continue
                X = Rl[ki].copy()
                for e, (a, b) in enumerate(zip(*iu)):
                    if a != b:
                        X[e] -= Rd[ki][a] + Rd[ki][b]
                coefs.append(-upper(X))
        self.cuts[li].append((s, k2, V))
        self.coef[li].append(coefs)

    def blocks(self):
        P = self.P
        f = self.f
        blocks, keys = [], []
        off = f
        scols = []
        for li, Ld in enumerate(P.L):
            cols_l = []
            for (s, k2, V) in self.cuts[li]:
                r = V.shape[1]; nv = r * (r + 1) // 2
                cols_l.append(np.arange(off, off + nv)); off += nv
            scols.append(cols_l)
        self.nvar = off
        for li, Ld in enumerate(P.L):
            cl = np.concatenate(scols[li]) if scols[li] else np.zeros(0, int)
            for ki, k in enumerate(Ld.K1.kappas):
                m = k['m']
                if (li, ki) in getattr(self, 'skip', ()):
                    continue
                parts, cols = [], []
                if k['triv']:
                    F0, Ax = self.triv[(li, ki)]
                    parts.append(Ax); cols.append(np.arange(f))
                else:
                    F0 = np.zeros((m, m))
                if len(cl):
                    parts.append(np.concatenate([c[ki] for c in self.coef[li]], axis=0).T)
                    cols.append(cl)
                if not parts:
                    continue
                blocks.append((m, F0, np.concatenate(cols), np.ascontiguousarray(np.hstack(parts))))
                keys.append(('K1', li, ki))
            for ci, (s, k2, V) in enumerate(self.cuts[li]):
                r = V.shape[1]; nv = r * (r + 1) // 2
                blocks.append((r, np.zeros((r, r)), scols[li][ci], np.eye(nv)))
                keys.append(('cut', li, ci))
        return blocks, keys

    def solve(self, tol=1e-8, maxit=60):
        P = self.P
        blocks, keys = self.blocks()
        c = np.zeros(self.nvar); c[:self.f] = P.Nn.T @ P.c
        print('  pd: %d variables (%d moments + %d cut), %d blocks' % (self.nvar, self.f, self.nvar - self.f, len(blocks)), flush=True)
        pobj, dobj, y, Xs, inf = pd2.solve(blocks, c, P.c @ P.x0, tol=tol, maxit=maxit)
        self.Ys = [[np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas] for Ld in P.L]
        for key, X in zip(keys, Xs):
            if key[0] == 'K1':
                self.Ys[key[1]][key[2]] = X
        self.y = y
        return pobj, dobj, inf

    def pt_report(self, select_tol=1e-6, maxper=None, verbose=True):
        """PT spectra of current certificate; returns candidate cuts (li, s, k2, Q)."""
        P = self.P
        new = []
        worst = {}
        for li, Ld in enumerate(P.L):
            G = Ld.gam(self.Ys[li])
            for s in Ld.sites:
                mn = 0; nn = 0; mx = 0
                for k2, Z in enumerate(G[s]):
                    w, V = np.linalg.eigh(Z)
                    mx = max(mx, w.max())
                    sel = np.where(w < -select_tol * max(1.0, abs(w).max()))[0]
                    if maxper is not None:
                        sel = sel[:maxper]
                    if len(sel):
                        new.append((li, s, k2, V[:, sel]))
                    mn = min(mn, w.min()); nn += len(sel)
                worst[(Ld.lam, s)] = (mn, mx, nn)
                if verbose:
                    print('    PT lam %s site %d (j=%d): min eig %.3e  max %.3e  #viol %d' % (Ld.lam, s, Ld.lam[s], mn, mx, nn), flush=True)
        return new, worst


def certificate_from_nopt(cp, fn):
    d = pickle.load(open(fn, 'rb'))
    P = cp.P
    lamidx = {Ld.lam: li for li, Ld in enumerate(P.L)}
    cp.Ys = [[np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas] for Ld in P.L]
    for (lam, ki), X in zip(d['keys'], d['Xs']):
        if lam in lamidx:
            cp.Ys[lamidx[lam]][ki] = X


if __name__ == '__main__':
    n = int(sys.argv[1]); lams = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]
    obj, iso, ptmode, rounds = sys.argv[3], bool(int(sys.argv[4])), sys.argv[5], int(sys.argv[6])
    maxper = int(sys.argv[7]) if len(sys.argv) > 7 else None
    tag = 'n%d_%s_%s_iso%d_%s' % (n, sys.argv[2].replace(',', '-'), obj, iso, ptmode)
    t0 = time.time()
    cp = CP(n, lams, obj, iso, ptmode)
    nf = os.path.join(HERE, 'nopt_n%d_%s_%s_iso%d.pkl' % (n, sys.argv[2].replace(',', '-'), obj, iso))
    if os.path.exists(nf):
        certificate_from_nopt(cp, nf)
    else:
        print('  (no nopt certificate; solving without cuts first)')
        cp.solve()
    hist = []
    for rd in range(rounds):
        new, worst = cp.pt_report(maxper=maxper)
        if not new:
            print('ROUND %d: certificate is PPT on all imposed sites' % rd, flush=True)
            break
        tc = time.time()
        for (li, s, k2, Q) in new:
            for q in Q.T:
                cp.add_cut(li, s, k2, q[:, None])
        print('ROUND %d: added %d cuts (total %d) in %.0fs' % (rd, sum(Q.shape[1] for *_, Q in new),
              sum(len(c) for c in cp.cuts), time.time() - tc), flush=True)
        pobj, dobj, inf = cp.solve()
        hist.append((rd, pobj, dobj, inf))
        print('ROUND %d RESULT: upper bound (moment) %.8e  certificate t %.8e  pinf %.1e dinf %.1e  (%.0fs)' % (
            rd, pobj, dobj, inf['pinf'], inf['dinf'], time.time() - t0), flush=True)
        pickle.dump(dict(hist=hist, Ys=cp.Ys, cuts=cp.cuts), open(os.path.join(HERE, 'cp_%s.pkl' % tag), 'wb'))
    cp.pt_report()
