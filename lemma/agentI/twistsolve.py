"""Agent I: the reduced ("twisted") PPT problem.  By twist.py, Y PPT across s  <=>  (up to strictness)
V_tw^T Gamma_s(Y) V_tw >= 0 on W_tw(s), because c (I - P) is free.  Solve it as ONE round of cpppt with PSD cuts
V_tw per K2 block (exact, not iterated).  usage: python3 twistsolve.py n lams obj iso ptmode"""
import sys, os, time, pickle
sys.dont_write_bytecode = True
import numpy as np
import cpppt, twist

if __name__ == '__main__':
    n = int(sys.argv[1]); lams = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]
    obj, iso, ptmode = sys.argv[3], bool(int(sys.argv[4])), sys.argv[5]
    t0 = time.time()
    cp = cpppt.CP(n, lams, obj, iso, ptmode, no_std=True)
    for li, Ld in enumerate(cp.P.L):
        tw = twist.twisted(Ld)
        for s, Vs in tw.items():
            for k2, V in enumerate(Vs):
                if V.shape[1]:
                    cp.add_cut(li, s, k2, V)
    # drop K1 blocks that do not see the cuts (replica-standard components)
    print('  cuts built %.0fs' % (time.time() - t0), flush=True)
    for li, Ld in enumerate(cp.P.L):
        for ki, k in enumerate(Ld.K1.kappas):
            if (li, ki) in cp.skip:
                continue
            mx = max((np.abs(c[ki]).max() for c in cp.coef[li]), default=0)
            print('    lam %s K1 block %s m=%d: max |cut coef| %.2e' % (Ld.lam, k['label'], k['m'], mx), flush=True)
            if mx < 1e-10 and not k['triv']:
                cp.skip = getattr(cp, 'skip', set()); cp.skip.add((li, ki))
    pobj, dobj, inf = cp.solve(tol=1e-9)
    print('TWIST n=%d lams=%s obj=%s iso=%d pt=%s: moment (upper bound) %.8e  certificate %.8e  pinf %.1e dinf %.1e  (%.0fs)' % (
        n, sys.argv[2], obj, iso, ptmode, pobj, dobj, inf['pinf'], inf['dinf'], time.time() - t0), flush=True)
    tag = 'n%d_%s_%s_iso%d_%s' % (n, sys.argv[2].replace(',', '-'), obj, iso, ptmode)
    pickle.dump(dict(Ys=cp.Ys, y=cp.y, pobj=pobj, dobj=dobj, inf=inf), open('tw_%s.pkl' % tag, 'wb'))
    # full PT check of the certificate after adding c (I - P)
    for li, Ld in enumerate(cp.P.L):
        G = Ld.gam(cp.Ys[li])
        Pp = [np.eye(k['m']) * np.sqrt(k['d']) if not k['triv'] else np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas]
        GP = Ld.gam(Pp)
        for s in Ld.sites:
            mn0 = min(np.linalg.eigvalsh(Z).min() for Z in G[s])
            res = []
            for c in [0, 1, 10, 100, 1e3, 1e4]:
                res.append(min(np.linalg.eigvalsh(Z + c * Zp).min() for Z, Zp in zip(G[s], GP[s])))
            print('  lam %s site %d: min eig Gamma(Y + c(I-P)) for c=0,1,10,1e2,1e3,1e4: %s' % (Ld.lam, s, ' '.join('%.2e' % r for r in res)), flush=True)
