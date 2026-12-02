"""T8: AH_2 (d=3, t=2/3) adversarial search restricted to ENTANGLED frames:
every vector has a fixed Schmidt spectrum, so the search cannot collapse to the product/one-site
tight cases. Reports max R = sum|z_S| / (t D_U D_V + sqrt(e0 e1)) (violation iff R > 1)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, time
torch.set_num_threads(1); torch.set_default_dtype(torch.float64)
from t2_ah2adv import Lexp
from acore import ah_slack, h_slack

def unit(p):
    Q, R = torch.linalg.qr(torch.complex(p[:9].reshape(3, 3), p[9:].reshape(3, 3)))
    return Q
def vecs(par, specs):
    out = []
    for i in range(4):
        U = unit(par[36*i:36*i+18]); V = unit(par[36*i+18:36*i+36])
        out.append(U@torch.diag(specs[i]).to(torch.complex128)@V.T)
    return out
def ratio(par, specs, t):
    u0, u1, v0, v1 = vecs(par, specs)
    zs = [t**len(S)*Lexp(S, u0, v1, u1, v0) for S in ('A', 'B', 'AB')]
    e0 = sum(t**len(S)*Lexp(S, u0, v0, u0, v0).real for S in ('A', 'B', 'AB'))
    e1 = sum(t**len(S)*Lexp(S, u1, v1, u1, v1).real for S in ('A', 'B', 'AB'))
    def D(a, b):
        return torch.sqrt(torch.clamp(1-((a.conj()*b).sum()).abs()**2, min=1e-30))
    den = t*D(u0, u1)*D(v0, v1)+torch.sqrt(torch.clamp(e0*e1, min=1e-30))
    R = sum(torch.sqrt(z.real**2+z.imag**2+1e-30) for z in zs)/den
    if PEN:
        R = R-100*(torch.relu(DMIN-D(u0, u1))**2+torch.relu(DMIN-D(v0, v1))**2)
    return R
PEN = False; DMIN = 0.5

SPECS = {
    'max-ent': [1, 1, 1],
    'bell-like': [1, 1, 0],
    'mixed': [0.9, 0.4, 0.17],
    'weak': [1, 0.15, 0.05],
}
if __name__ == '__main__':
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    t = 2/3
    if len(sys.argv) > 3:
        PEN = True; DMIN = float(sys.argv[3])
        print(f'penalised: D_U, D_V >= {DMIN}')
    nst = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    combos = [('max-ent',)*4, ('bell-like',)*4, ('mixed',)*4, ('weak',)*4,
              ('max-ent', 'bell-like', 'bell-like', 'max-ent'), ('weak', 'max-ent', 'max-ent', 'weak'),
              ('bell-like', 'weak', 'mixed', 'max-ent')]
    gbest = 0
    for combo in combos:
        specs = []
        for c in combo:
            s = torch.tensor(SPECS[c], dtype=torch.float64); specs.append(s/torch.linalg.norm(s))
        best = 0; t0 = time.time()
        for _ in range(nst):
            par = torch.tensor(rng.standard_normal(144)).requires_grad_(True)
            opt = torch.optim.LBFGS([par], lr=1, max_iter=500, line_search_fn='strong_wolfe',
                                    tolerance_grad=1e-13, tolerance_change=1e-15)
            def cl():
                opt.zero_grad(); l = -ratio(par, specs, t); l.backward(); return l
            try:
                opt.step(cl)
            except Exception:
                pass
            with torch.no_grad():
                R = float(ratio(par, specs, t))
                fr = [x.numpy().reshape(9) for x in vecs(par, specs)]
            s, lhs, rhs = ah_slack(*fr, t=t)
            DU = np.sqrt(max(1-abs(np.vdot(fr[0], fr[1]))**2, 0)); DV = np.sqrt(max(1-abs(np.vdot(fr[2], fr[3]))**2, 0))
            R = lhs/rhs
            if PEN and min(DU, DV) < DMIN-1e-3:
                continue
            best = max(best, R)
            if R > gbest:
                gbest = R
                np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'best_entangled.npy'), np.array(fr))
        print(f'{"/".join(combo):40s} max R = {best:.8f}  (R-1 = {best-1:+.2e})  {time.time()-t0:.0f}s', flush=True)
    print(f'overall max R = {gbest:.10f}')
