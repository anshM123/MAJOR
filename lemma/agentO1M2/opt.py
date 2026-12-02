"""adversarial maximisation of an (O1)-type gap at given m, d, t.  usage: python3 -I opt.py m d t nstarts [mode] [stat]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2lib import *
import torch

def params_to_states(P, m, d, mode):
    D = d**m
    vs = []
    for k in range(4):
        re = P[k, 0]; im = P[k, 1] if mode != 'real' else torch.zeros_like(P[k, 1])
        v = torch.complex(re, im); vs.append(v/torch.linalg.norm(v))
    if mode in ('tpa', 'tpareal'):  # phi0, chi0 products: overwrite with product of per-site vectors
        for k in (0, 2):
            v = None
            for j in range(m):
                a = torch.complex(P[k, 0, j*d:(j+1)*d], P[k, 1, j*d:(j+1)*d] if mode == 'tpa' else torch.zeros(d))
                a = a/torch.linalg.norm(a)
                v = a if v is None else torch.kron(v, a)
            vs[k] = v
    if mode == 'diag':
        vs[1] = vs[0]; vs[3] = vs[2]
    if mode == 'hs':
        vs[1] = vs[0]
    return vs

def stat_fn(name):
    if name == 'O1': return lambda q, t: q['gap']
    if name == 'P1': return lambda q, t: q['gapP1']
    if name == 'Pk': return lambda q, t: q['gapPk']
    if name in ('T3', 'Tri', 'C3', 'S4p', 'AQ', 'S4e', 'S4', 'S4c', 'S4c0', 'LC', 'S4t', 'S4t0'):
        return lambda q, t: QXcache(q, t)['gap'+name]
    if name == 'S4COV':   # coverage of S4' by proved bounds on o (Thm 3, Prop S)
        def f(q, t):
            qx = QXcache(q, t)
            X = qx['Beven'] - (2*t-1)*qx['Bodd'] + (1-t)/t*qx['s00']
            F1 = qx['T3'] - X
            F2 = qx['sqpi0'] + (qx['s00'] + qx['a'].real)/(4*t) - X
            return torch.minimum(F1, F2)
        return f
    if name == 'MINCH':   # best proved chain at the point (coverage diagnostic), t <= 1/sqrt2
        def f(q, t):
            qx = QXcache(q, t)
            F1 = qx['gapC3']
            F2 = t*(qx['sqpi0'] + (qx['s00'] + qx['a'].real)/(4*t)) + t*qx['absc'] - t*qx['B'] - qx['s00']
            return torch.minimum(F1, F2)
        return f
    if name.startswith('O1R+'):   # region e01 e10 >= (1+eta) e00 e11 (penalised)
        eta = float(name[4:] or 0)
        return lambda q, t: q['gap'] - 1e4*torch.relu((1+eta)*q['e00']*q['e11'] - q['e01']*q['e10'])**2
    if name.startswith('O1R-'):
        eta = float(name[4:] or 0)
        return lambda q, t: q['gap'] - 1e4*torch.relu(q['e01']*q['e10'] - (1-eta)*q['e00']*q['e11'])**2
    raise ValueError

_cur = {}
def QXcache(q, t):
    return _cur['qx']
def run(m, d, t, nst, mode='free', stat='O1', seed=0, init=None, iters=300):
    D = d**m; f = stat_fn(stat)
    g = torch.Generator().manual_seed(seed)
    best = (-1e9, None)
    for s in range(nst):
        if init is not None and s == 0:
            P0 = init.clone()
        else:
            P0 = torch.randn(4, 2, D, generator=g)
        P = P0.clone().requires_grad_(True)
        opt = torch.optim.LBFGS([P], lr=1, max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-14)
        def closure():
            opt.zero_grad()
            vs = params_to_states(P, m, d, mode)
            _cur['qx'] = QX(*vs, m, d, t)
            val = -f(Q(*vs, m, d, t), t)
            val.backward(); return val
        try:
            opt.step(closure)
        except Exception as ex:
            continue
        with torch.no_grad():
            vs = params_to_states(P, m, d, mode)
            _cur['qx'] = QX(*vs, m, d, t)
            val = float(f(Q(*vs, m, d, t), t))
        if val > best[0]:
            best = (val, [v.detach().numpy().copy() for v in vs], P.detach().clone())
    return best

if __name__ == '__main__':
    m, d, t, nst = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    mode = sys.argv[5] if len(sys.argv) > 5 else 'free'; stat = sys.argv[6] if len(sys.argv) > 6 else 'O1'
    b = run(m, d, t, nst, mode, stat)
    vs = b[1]; qq = brute(*vs, m, d, t) if m <= 3 else None
    print(f"m={m} d={d} t={t:.4f} mode={mode} stat={stat} best={b[0]:.3e}" + (f" brute_gap={qq['gap']:.3e}" if qq else ''))
    np.save(f"best_{stat}_{mode}_m{m}_d{d}_t{t:.4f}.npy", np.array(vs))
