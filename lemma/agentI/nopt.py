"""Agent I: certificate WITHOUT PT constraints in my isotypic bases (G's pdsolve), then the PT spectrum of that
(analytic-centre) certificate.  usage: python3 nopt.py n lams obj iso"""
import sys, os, time, pickle
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG')
import numpy as np
import rep4, ppt
from barrier import LMI
import pd2

HERE = os.path.dirname(os.path.abspath(__file__))

def setup(n, iso):
    R = rep4.Relax4(n, btypes=(), verbose=False)
    nx = R.norb
    E = [np.eye(nx)[[R.norm]], R.Rel]; e = [np.ones(1), np.zeros(R.Rel.shape[0])]
    if iso:
        zi = np.where(R.zero)[0]; Z = np.zeros((len(zi), nx)); Z[np.arange(len(zi)), zi] = 1
        E.append(Z); e.append(np.zeros(len(zi)))
    return R, np.vstack(E), np.concatenate(e)

def triv_blocks(n, lams):
    out = []
    import sym
    for lam in lams:
        B = sym.IsoBasis(lam, sym.groups_of(lam))
        rows = pickle.load(open(os.path.join(HERE, 'rows_n%d_%s.pkl' % (n, ''.join(map(str, lam)))), 'rb'))
        rd = {lab: (r, rw) for lab, r, rw in rows}
        for ki, k in enumerate(B.kappas):
            if k['triv']:
                r, rw = rd[k['label']]
                out.append(((lam, ki), r, np.sqrt(k['d']) * rw))
    return out

if __name__ == '__main__':
    n = int(sys.argv[1]); lams = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]
    which = sys.argv[3]; iso = bool(int(sys.argv[4]))
    R, E, e = setup(n, iso)
    tb = triv_blocks(n, lams)
    keys = [k for k, _, _ in tb]
    c = R.objm if which == 'Qm' else R.objp
    P = LMI([(r, rw) for _, r, rw in tb], E, e, c)
    blocks = [(b[0], b[1], np.arange(P.f), b[2]) for b in P.B]
    pobj, dobj, y, Xs, inf = pd2.solve(blocks, P.c, P.c0, tol=1e-9)
    P.Xs = Xs
    print('NOPT n=%d lams=%s %s iso=%d: primal %.8e dual %.8e' % (n, sys.argv[2], which, iso, pobj, dobj), flush=True)
    tag = 'n%d_%s_%s_iso%d' % (n, sys.argv[2].replace(',', '-'), which, iso)
    pickle.dump(dict(keys=keys, Xs=P.Xs, x=P.x0 + P.N @ y), open(os.path.join(HERE, 'nopt_%s.pkl' % tag), 'wb'))
    # PT spectrum of this certificate
    for lam in lams:
        Ld = ppt.LamData(lam, 'all')
        Ys = [np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas]
        for (l, ki), X in zip(keys, P.Xs):
            if l == lam:
                Ys[ki] = X
        G = Ld.gam(Ys)
        for s in Ld.sites:
            ev = [np.linalg.eigvalsh(Z) for Z in G[s]]
            mn = min(v.min() for v in ev); mx = max(v.max() for v in ev)
            nneg = sum(int((v < -1e-7 * mx).sum()) for v in ev)
            print('  lam %s PT site %d (j=%d): min eig %.3e  max eig %.3e  #neg %d' % (lam, s, lam[s], mn, mx, nneg), flush=True)
