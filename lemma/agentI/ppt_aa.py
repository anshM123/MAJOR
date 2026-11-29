"""Agent I: Anderson-accelerated (type II, safeguarded) ADMM for ppt.Problem.
usage: python3 ppt_aa.py n lams [--obj Qp --iso 0 --pt all --rho 0.05 --maxit 3000 --mem 10]"""
import sys, time, pickle
sys.dont_write_bytecode = True
import numpy as np
import ppt


class Flat:
    def __init__(self, shapes):
        self.shapes = shapes
        self.offs = np.cumsum([0] + [a * b for a, b in shapes])
    def pack(self, mats):
        return np.concatenate([M.ravel() for M in mats])
    def unpack(self, v):
        return [v[self.offs[i]:self.offs[i + 1]].reshape(s) for i, s in enumerate(self.shapes)]


def make_map(P, rho, alpha):
    L = P.L
    sh1 = [(k['m'], k['m']) for Ld in L for k in Ld.K1.kappas]
    sh2 = [(k['m'], k['m']) for Ld in L for s in Ld.sites for k in Ld.K2[s].kappas]
    F1, F2 = Flat(sh1), Flat(sh2)
    n1, n2 = F1.offs[-1], F2.offs[-1]
    def split1(lst):
        out, i = [], 0
        for Ld in L:
            out.append(lst[i:i + len(Ld.K1.kappas)]); i += len(Ld.K1.kappas)
        return out
    def split2(lst):
        out, i = [], 0
        for Ld in L:
            d = {}
            for s in Ld.sites:
                d[s] = lst[i:i + len(Ld.K2[s].kappas)]; i += len(Ld.K2[s].kappas)
            out.append(d)
        return out
    def flat2(dl):
        return [M for Ld, d in zip(L, dl) for s in Ld.sites for M in d[s]]
    def T(w, diag=False):
        Z1 = split1(F1.unpack(w[:n1])); U1 = split1(F1.unpack(w[n1:2 * n1]))
        Z2 = split2(F2.unpack(w[2 * n1:2 * n1 + n2])); U2 = split2(F2.unpack(w[2 * n1 + n2:]))
        Ys = []
        for li, Ld in enumerate(L):
            V = [Z - U for Z, U in zip(Z1[li], U1[li])]
            if Ld.sites:
                W = Ld.gamT({s: [Z - U for Z, U in zip(Z2[li][s], U2[li][s])] for s in Ld.sites})
                V = [a + b for a, b in zip(V, W)]
            Ys.append([v / (1.0 + len(Ld.sites)) for v in V])
        v0 = P.tri_vec(Ys) - (P.g / rho) / P.wt
        nu = P.Minv @ (P.A @ v0 - P.beta)
        v = v0 - (P.A.T @ nu) / P.wt
        P.tri_set(Ys, v)
        nZ1, nU1, nZ2, nU2 = [], [], [], []
        rp = 0.0; mn = 0.0
        for li, Ld in enumerate(L):
            for ki, Y in enumerate(Ys[li]):
                q = alpha * Y + (1 - alpha) * Z1[li][ki]
                Zn, _ = ppt.psd_proj(q + U1[li][ki])
                nU1.append(U1[li][ki] + q - Zn); nZ1.append(Zn)
                rp += np.sum((Y - Zn) ** 2)
                if diag:
                    mn = min(mn, np.linalg.eigvalsh(Y).min())
            if Ld.sites:
                G = Ld.gam(Ys[li])
                for s in Ld.sites:
                    for ki, Y in enumerate(G[s]):
                        q = alpha * Y + (1 - alpha) * Z2[li][s][ki]
                        Zn, _ = ppt.psd_proj(q + U2[li][s][ki])
                        nU2.append(U2[li][s][ki] + q - Zn); nZ2.append(Zn)
                        rp += np.sum((Y - Zn) ** 2)
                        if diag:
                            mn = min(mn, np.linalg.eigvalsh(Y).min())
        wn = np.concatenate([F1.pack(nZ1), F1.pack(nU1), F2.pack(nZ2) if nZ2 else np.zeros(0),
                             F2.pack(nU2) if nU2 else np.zeros(0)])
        info = dict(t=P.tvalue(Ys), dual=(P.c @ (P.x0 + rho * P.Nn @ nu[:P.Nn.shape[1]])) if P.fixt is None else nu[-1] * rho, rp=np.sqrt(rp), mineig=mn, Ys=Ys, nu=nu)
        return wn, info
    return T, 2 * (n1 + n2)


def solve_aa(P, rho=0.05, alpha=1.0, maxit=3000, mem=10, every=50, w0=None, reg=1e-10, verbose=True, save=None):
    T, dim = make_map(P, rho, alpha)
    w = np.zeros(dim) if w0 is None else w0
    fw, info = T(w)
    g = fw - w
    dS, dG = [], []
    t0 = time.time()
    nacc = 0
    for it in range(maxit):
        # Anderson candidate
        if dS:
            S = np.array(dS).T; Gm = np.array(dG).T
            Mtx = Gm.T @ Gm
            Mtx += reg * np.trace(Mtx) / len(dS) * np.eye(len(dS)) + 1e-300 * np.eye(len(dS))
            gam = np.linalg.solve(Mtx, Gm.T @ g)
            cand = fw - (S + Gm) @ gam
            fc, ic = T(cand, diag=(it % every == 0))
            gc = fc - cand
            if np.linalg.norm(gc) <= np.linalg.norm(g):
                nacc += 1
                wn, fwn, gn, infon = cand, fc, gc, ic
            else:
                wn = fw
                fwn, infon = T(wn, diag=(it % every == 0)); gn = fwn - wn
        else:
            wn = fw
            fwn, infon = T(wn, diag=(it % every == 0)); gn = fwn - wn
        dS.append(wn - w); dG.append(gn - g)
        if len(dS) > mem:
            dS.pop(0); dG.pop(0)
        w, fw, g, info = wn, fwn, gn, infon
        if verbose and it % every == 0:
            print('  it %5d  t %+.7e  dual %+.7e  |g| %.2e  r_p %.1e  minY %.1e  acc %d  (%.0fs)' % (
                it, info['t'], info['dual'], np.linalg.norm(g), info['rp'], info['mineig'], nacc,
                time.time() - t0), flush=True)
            if save:
                np.save(save, w)
    return info, w


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int); ap.add_argument('lams')
    ap.add_argument('--obj', default='Qp'); ap.add_argument('--iso', type=int, default=0)
    ap.add_argument('--pt', default='all'); ap.add_argument('--maxit', type=int, default=3000)
    ap.add_argument('--rho', type=float, default=0.05); ap.add_argument('--every', type=int, default=50)
    ap.add_argument('--mem', type=int, default=10); ap.add_argument('--alpha', type=float, default=1.0)
    ap.add_argument('--save', default=None); ap.add_argument('--fixt', type=float, default=None); ap.add_argument('--warm', default=None)
    a = ap.parse_args()
    lams = [tuple(int(c) for c in s) for s in a.lams.split(',')]
    P = ppt.Problem(a.n, lams, a.obj, bool(a.iso), a.pt, fixt=a.fixt)
    w0 = np.load(a.warm) if a.warm else None
    info, w = solve_aa(P, a.rho, a.alpha, a.maxit, a.mem, a.every, w0=w0, save=a.save)
    print('RESULT-AA n=%d lams=%s obj=%s iso=%d pt=%s: t %.7e dual %.7e r_p %.1e' % (
        a.n, a.lams, a.obj, a.iso, a.pt, info['t'], info['dual'], info['rp']), flush=True)
    if a.save:
        np.save(a.save, w)
