"""Agent I: the twisted subspace W_tw(s) = kernel of I - P^{Gamma_s} (P = projector on the replica-trivial subspace),
in K2-block coordinates.  Adding c (I - P) to a certificate changes nothing in the identity, keeps PSD, and
makes Gamma_s positive off W_tw; so PPT across s <=> (up to strictness) V^T Gamma_s(Y) V >= 0 on W_tw."""
import sys
sys.dont_write_bytecode = True
import numpy as np
import ppt

def twisted(Ld, tol=1e-8):
    N = Ld.N
    Ys = [np.eye(k['m']) * np.sqrt(k['d']) if k['triv'] else np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas]
    P = Ld.embed(Ld.K1, Ys)                 # = projector on replica-trivial subspace
    assert np.abs(P @ P - P).max() < 1e-9
    out = {}
    for s in Ld.sites:
        PG = Ld.pt(P, s)
        ev = np.linalg.eigvalsh(PG)
        assert ev.max() < 1 + 1e-9 and ev.min() > -1 - 1e-9
        Z = Ld.compress(Ld.K2[s], PG)
        Vs = []
        for k2, (k, Zk) in enumerate(zip(Ld.K2[s].kappas, Z)):
            # Z is in scaled coords: Zhat = sqrt(d) * (compression); eigenvalue-1 space of the unscaled compression
            w, V = np.linalg.eigh(Zk / np.sqrt(k['d']))
            sel = w > 1 - tol
            Vs.append(V[:, sel])
        out[s] = Vs
        print('  lam %s site %d (j=%d): dim W_tw = %d (of N=%d), eig(P^G) range [%.3f, %.3f], per K2 block %s' % (
            Ld.lam, s, Ld.lam[s], int((ev > 1 - tol).sum()), N, ev.min(), ev.max(), [v.shape[1] for v in Vs]), flush=True)
    return out

if __name__ == '__main__':
    lams = [tuple(int(c) for c in x) for x in sys.argv[1].split(',')]
    for lam in lams:
        Ld = ppt.LamData(lam, 'all')
        twisted(Ld)
