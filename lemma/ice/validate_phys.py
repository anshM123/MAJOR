"""Validation of the site-reduced relaxation on physical pairs (random a, b): every PSD piece is PSD, every
equality holds, the objective equals q_k(t, C), and the reduced coordinates reconstruct the full moments."""
import sys, os, time, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'lib'))
import symred, relax, test_phys


def svec_to_mat(v, m):
    I, J, w = symred.svec_index(m)
    M = np.zeros((m, m)); M[I, J] = v / w; M[J, I] = v / w
    return M


def check(S, trials=2, seed=1, t=0.5, extra=None):
    P = S.P
    R = relax.Relaxation(P.ns, P.r, families=S.fams, gram_classes=[], t=t, verbose=False)
    rng = np.random.default_rng(seed)
    A_eq, b_eq = S.assemble()
    worst = dict(psd=0.0, eq=0.0, obj=0.0, rec=0.0)
    for tr in range(trials):
        a, b = test_phys.random_pair(P.ns, rng)
        X, _ = R.physical(a, b)
        y = np.concatenate([S.FV[f].extract(X[f]) for f in S.fams])
        for f in S.fams:
            rec = S.FV[f].embed(S.FV[f].extract(X[f]))
            worst['rec'] = max(worst['rec'], np.abs(rec - X[f]).max())
        H = int(np.prod(P.ns[:-1])); d = P.ns[0]
        C = a.reshape(H, 2) @ b.reshape(H, 2).conj().T
        q = test_phys.qk(C, d, P.k, t)
        worst['obj'] = max(worst['obj'], abs(S.c @ y - q))
        worst['eq'] = max(worst['eq'], np.abs(A_eq @ y - b_eq).max())
        for p in S.psd:
            ev = np.linalg.eigvalsh(svec_to_mat(p['A'] @ y, p['m']))
            worst['psd'] = min(worst['psd'], ev[0] / max(1.0, abs(ev[-1])))
        if extra:
            for name, fn in extra.items():
                worst[name] = min(worst.get(name, 0.0), fn(y))
        print(f'  trial {tr}: q = {q:+.6e}, c.y = {S.c @ y:+.6e}', flush=True)
    return worst


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, default=1)
    ap.add_argument('--variant', default='tomar2')
    a = ap.parse_args()
    t0 = time.time()
    S = symred.build(a.k, a.variant)
    print('built', time.time() - t0, S.stats())
    w = check(S)
    print('WORST', w)
