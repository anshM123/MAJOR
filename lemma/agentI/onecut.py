"""Agent I: certificates that are SUMS of pieces, each PPT across ONE single-site cut (relaxation of "PPT across
123|4" that lives in the S4-symmetric moment space):

    Ytilde_lam = sum_{s in site-orbit reps} avg_Stab( Y^(lam,s) ),   Y^(lam,s) >= 0, PPT across s,
    Y^(lam,s) invariant under H'_s = (Stab cap Fix s) x S3.

A genuine certificate PPT across 123|4 symmetrises (over S4) to one of this form, so the optimal value here is an
UPPER bound for the 123|4 problem; it is >= the every-site value.  PPT across s is imposed through the twist
reduction (W_tw(s)), exactly as in twistsolve.py.  Identity rows for the H'_s-blocks are obtained from my H-block rows
by branching (U_{kappa,a}^T U'^(1)_{kappa'}).
usage: python3 onecut.py n lams obj iso [ptmode]"""
import sys, os, time, pickle, types
sys.dont_write_bytecode = True
import numpy as np
import ppt, cpppt, twist, pd2

HERE = os.path.dirname(os.path.abspath(__file__))


def piece(Ld, s):
    L2 = types.SimpleNamespace()
    L2.lam, L2.n, L2.N, L2.ms = Ld.lam, Ld.n, Ld.N, Ld.ms
    L2.K1 = Ld.K2[s]; L2.K2 = {s: Ld.K2[s]}; L2.sites = [s]
    L2.embed, L2.compress = ppt.LamData.embed, ppt.LamData.compress
    L2.pt = Ld.pt
    L2.gam = lambda Ys, L2=L2: {s: L2.compress(L2.K2[s], L2.pt(L2.embed(L2.K1, Ys), s))}
    return L2


class OneCut(cpppt.CP):
    def __init__(self, n, lams, obj, iso, ptmode='all'):
        P0 = ppt.Problem(n, lams, obj, iso, ptmode)
        self.P0 = P0
        P = types.SimpleNamespace(Nn=P0.Nn, x0=P0.x0, c=P0.c, L=[])
        self.P = P
        self.f = P0.Nn.shape[1]
        self.triv = {}
        self.skip = set()
        self.maps = []
        self.tw = []
        XN = np.hstack([P0.x0[:, None], P0.Nn])        # (norb, f+1)
        for Ld in P0.L:
            rows = pickle.load(open(os.path.join(HERE, 'rows_n%d_%s.pkl' % (n, ''.join(map(str, Ld.lam)))), 'rb'))
            rd = {lab: (r, rw) for lab, r, rw in rows}
            G1 = {}
            for ki, k in enumerate(Ld.K1.kappas):
                if k['triv']:
                    r, rw = rd[k['label']]
                    V = rw @ XN                               # (svec, f+1)
                    iu = np.triu_indices(r)
                    St = np.zeros((V.shape[1], r, r)); St[:, iu[0], iu[1]] = V.T
                    St = St + St.transpose(0, 2, 1); St[:, np.arange(r), np.arange(r)] /= 2
                    G1[ki] = St
            del rows, rd
            tw = twist.twisted(Ld)
            for s in Ld.sites:
                L2 = piece(Ld, s)
                li = len(P.L)
                P.L.append(L2)
                for k2i, k2 in enumerate(L2.K1.kappas):
                    if k2['label'][1] == (2, 1):
                        self.skip.add((li, k2i)); continue
                    if not k2['triv']:
                        continue
                    U1p = k2['U'][:, 0, :]
                    acc = None
                    for ki, St in G1.items():
                        U = Ld.K1.kappas[ki]['U']
                        for a in range(U.shape[1]):
                            C = U[:, a, :].T @ U1p                # (m, m')
                            T = np.einsum('pk,fpq,ql->fkl', C, St, C, optimize=True)
                            acc = T if acc is None else acc + T
                    acc *= np.sqrt(k2['d'])
                    up = cpppt.upper(acc)                         # (f+1, svec')
                    self.triv[(li, k2i)] = (pd2.unpack(up[0], k2['m']), np.ascontiguousarray(up[1:].T))
                use = {ki for ki in range(len(L2.K1.kappas)) if (li, ki) not in self.skip}
                self.maps.append(cpppt.CutMaps(L2, use))
                self.tw.append(tw[s])
            print('  pieces for lam %s built' % (Ld.lam,), flush=True)
        self.cuts = [[] for _ in P.L]
        self.coef = [[] for _ in P.L]


if __name__ == '__main__':
    n = int(sys.argv[1]); lams = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]
    obj, iso = sys.argv[3], bool(int(sys.argv[4]))
    ptmode = sys.argv[5] if len(sys.argv) > 5 else 'all'
    t0 = time.time()
    oc = OneCut(n, lams, obj, iso, ptmode)
    for li, L2 in enumerate(oc.P.L):
        s = L2.sites[0]
        for k2, V in enumerate(oc.tw[li]):
            if V.shape[1]:
                oc.add_cut(li, s, k2, V)
    print('  cuts built %.0fs' % (time.time() - t0), flush=True)
    pobj, dobj, inf = oc.solve(tol=1e-8)
    print('ONECUT n=%d lams=%s obj=%s iso=%d pt=%s: moment (upper bound) %.8e  certificate %.8e  pinf %.1e dinf %.1e  (%.0fs)' % (
        n, sys.argv[2], obj, iso, ptmode, pobj, dobj, inf['pinf'], inf['dinf'], time.time() - t0), flush=True)
