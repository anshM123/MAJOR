"""torch search on the rank-2 slice (pair-trace penalty) for the charge inequality.
mode 'rand'  : minimise slice penalty only (random slice points)
mode 'max'   : maximise S1/S  (near-maximisers)
mode 'neg'   : maximise (N - 2 S_B)/S, N = generic fully-thick negative part  sum_A w_A max(0,-F(|A|,0))
mode 'theta' : maximise (Theta - 2 S_B)/S, Theta = sum_A w_A c_|A|
mode 'true'  : maximise (-sum int q - 2 S_B)/S  (= (S1-2S)/(S); EP says <= 0)
usage: python tkopt.py n mode nstart seed
"""
import sys, torch, numpy as np, itertools
from tklib import F, ck
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CD = torch.complex128


def trJ(X, Y, J, n):
    r = X.shape[-1]
    TX = X.reshape((3,) * n + (r,)); TY = Y.reshape((3,) * n + (r,))
    TX = torch.movedim(TX, list(J), list(range(len(J)))).reshape(3 ** len(J), -1, r)
    TY = torch.movedim(TY, list(J), list(range(len(J)))).reshape(3 ** len(J), -1, r)
    return torch.einsum('kar,kbr->ab', TX, TY.conj())


def opT(M, m):
    T = M.reshape((3,) * (2 * m))
    perm = [a for j in range(m) for a in (j, m + j)]
    return T.permute(perm).reshape((9,) * m)


def Bn2(x, y, n):
    w0 = torch.einsum('a,b->ab', x, y).reshape((3,) * (2 * n))
    w = w0
    for i in range(n):
        w = w - w.transpose(i, n + i)
    return torch.real(torch.sum(w0.conj() * w))


# basis with first vector I/sqrt3 (9-dim)
_v = np.eye(3).reshape(9) / np.sqrt(3)
_B = np.linalg.qr(np.column_stack([_v, np.random.default_rng(0).standard_normal((9, 8))]))[0]
_B[:, 0] = _v
BB = torch.tensor(_B.T, dtype=CD)


def wA(T):
    m = T.ndim
    S = T
    for j in range(m):
        S = torch.movedim(torch.tensordot(BB, S, dims=([1], [j])), 0, j)
    P2 = torch.abs(S) ** 2
    for j in range(m):
        a = P2.narrow(j, 0, 1)
        b = P2.sum(dim=j, keepdim=True) - a
        P2 = torch.cat([b, a], dim=j)
    return P2  # (2,)*m


from functools import lru_cache
@lru_cache(None)
def coefs(m):
    """for each A in {0,1}^m: exact fully-thick coefficient F(|A|,0), neg part, c_|A|"""
    shp = (2,) * m
    I = np.zeros(shp); Ng = np.zeros(shp); Th = np.zeros(shp)
    for A in itertools.product([0, 1], repeat=m):
        k = sum(A); f = float(F(k, 0))
        I[A] = f; Ng[A] = max(0, -f); Th[A] = float(ck(k))
    return [torch.tensor(a) for a in (I, Ng, Th)]


def quantities(p, n, need=('all',)):
    X = torch.complex(p[0], p[1]); Y = torch.complex(p[2], p[3])
    pairs = list(itertools.combinations(range(n), 2))
    Qx, Rx = torch.linalg.qr(X); Qy, Ry = torch.linalg.qr(Y)
    U, s, Vh = torch.linalg.svd(Rx @ Ry.conj().T)
    Xs = Qx @ U; Ys = Qy @ Vh.conj().T
    S = torch.sum(s ** 2)
    pen = sum(torch.sum(torch.abs(trJ(X, Y, J, n)) ** 2) for J in pairs) / S
    Xc = Xs * s.to(CD); Ye = Ys * torch.tensor([1., -1.], dtype=CD)
    S1 = 0.; Q = 0.; Ng = 0.; Th = 0.
    I, NG, TH = coefs(n - 1)
    for i in range(n):
        S1 = S1 + torch.sum(torch.abs(trJ(Xc, Ys, (i,), n)) ** 2)
        T = opT(trJ(Xc, Ye, (i,), n), n - 1)
        W = wA(T)
        Q = Q + torch.sum(W * I); Ng = Ng + torch.sum(W * NG); Th = Th + torch.sum(W * TH)
    SB = s[0] ** 2 * Bn2(Xs[:, 0], Ys[:, 0], n) + s[1] ** 2 * Bn2(Xs[:, 1], Ys[:, 1], n)
    WE = wA(opT(Xc @ Ye.conj().T, n))
    cnt = torch.tensor(np.indices((2,) * n).sum(axis=0))
    Hk = torch.stack([torch.sum(WE * (cnt == k)) for k in range(n + 1)])
    R1 = (Xs[:, :1] * s[0]).to(CD); Y1 = Ys[:, :1]
    tri = sum(torch.sum(torch.abs(trJ(R1, Y1, J, n)) ** 2) for J in itertools.combinations(range(n), 3)) / S
    return dict(tri=tri, Hk=Hk, S=S, pen=pen, S1=S1, Q=Q, N=Ng, Th=Th, SB=SB, s=s, Xs=Xs, Ys=Ys)


def objective(q, mode):
    S = q['S']
    if mode == 'rand': return 0. * S
    if mode == 'max': return q['S1'] / S
    if mode == 'neg': return (q['N'] - 2 * q['SB']) / S
    if mode == 'theta': return (q['Th'] - 2 * q['SB']) / S
    if mode == 'true': return (-q['Q'] - 2 * q['SB']) / S
    if mode == 'budget': return (q['Th'] / 2 - q['SB']) / S
    if mode == 'tf': return (q['Hk'][2] - q['Hk'][1] - 2 * q['SB'] / 3) / S


def search(n, mode, nstart, seed, lams=(3., 30., 300., 3e3, 3e4, 3e5), iters=300, dump=None, p0=None, eps=0., gap=None):
    torch.manual_seed(seed); D = 3 ** n; out = []
    for st in range(nstart):
        p = torch.randn(4, D, 2) if p0 is None else p0.clone() + eps * torch.randn(4, D, 2)
        p.requires_grad_(True)
        for lam in lams:
            opt = torch.optim.LBFGS([p], max_iter=iters, line_search_fn='strong_wolfe',
                                    tolerance_grad=1e-11, tolerance_change=1e-14)
            def closure():
                opt.zero_grad(); q = quantities(p, n)
                loss = -objective(q, mode) + lam * (q['pen'] + (q['tri'] if mode in ('budget', 'tf') else 0.))
                if gap is not None: loss = loss + lam * torch.relu(q['s'][1] / q['s'][0] - gap) ** 2
                loss.backward(); return loss
            try:
                opt.step(closure)
            except Exception as ex:
                print("err", ex); break
        with torch.no_grad():
            q = quantities(p, n)
        S = q['S'].item()
        rec = dict(tri=q['tri'].item(), pen=q['pen'].item(), R=q['S1'].item() / S, twoSB=2 * q['SB'].item() / S,
                   negsumq=-q['Q'].item() / S, N=q['N'].item() / S, Th=q['Th'].item() / S,
                   idD=(2 * S - 2 * q['SB'] - q['Q'] - q['S1']).item() / S, Hk=(q['Hk'] / S).numpy().tolist(), s2s1=(q['s'][1] / q['s'][0]).item())
        print(f"[{mode} n={n} st={st}] pen {rec['pen']:.1e} tri {rec['tri']:.1e} R {rec['R']:.6f} 2SB/S {rec['twoSB']:.6f} -sumq/S {rec['negsumq']:.6f} "
              f"N/S {rec['N']:.6f} Th/S {rec['Th']:.6f} idD {rec['idD']:.1e} Hk/S {np.round(rec['Hk'],5)} s2/s1 {rec['s2s1']:.3f}", flush=True)
        out.append((rec, q['Xs'].numpy(), q['Ys'].numpy(), q['s'].numpy()))
    if dump:
        np.save(dump, np.array([(o[1], o[2], o[3]) for o in out], dtype=object), allow_pickle=True)
    return out


if __name__ == '__main__':
    n, mode, ns, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    search(n, mode, ns, seed, dump=f"pts_{mode}_{n}_{seed}.npy")
