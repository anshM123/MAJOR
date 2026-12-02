"""T2: adversarial search for AH_2 at d=3 directly from the definitions.
Maximise R = sum_S |z_S| / (t D_U D_V + sqrt(e0 e1)); a violation is R > 1.
Overlaps <u0,u1> = cu, <v0,v1> = cv fixed (real; phases are gauge)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, time
torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)
d = 3
from acore import ah_slack, h_slack

def G(K, p, q, r, s):
    # <p (x) q | F_K | r (x) s>, vectors as (d,d) tensors [a,b]
    if K == '':
        return (p.conj()*r).sum()*(q.conj()*s).sum()
    if K == 'A':
        return torch.einsum('ab,cd,cb,ad->', p.conj(), q.conj(), r, s)
    if K == 'B':
        return torch.einsum('ab,cd,ad,cb->', p.conj(), q.conj(), r, s)
    if K == 'AB':
        return (p.conj()*s).sum()*(q.conj()*r).sum()

def Lexp(S, p, q, r, s):
    if S == 'A':
        return G('', p, q, r, s)-G('A', p, q, r, s)
    if S == 'B':
        return G('', p, q, r, s)-G('B', p, q, r, s)
    return G('', p, q, r, s)-G('A', p, q, r, s)-G('B', p, q, r, s)+G('AB', p, q, r, s)

def frame(par, cu, cv):
    vs = [torch.complex(par[i*18:i*18+9].reshape(3, 3), par[i*18+9:i*18+18].reshape(3, 3))
          for i in range(4)]
    def pair(a, b, c):
        a = a/torch.sqrt((a.abs()**2).sum())
        if c is None:
            return a, b/torch.sqrt((b.abs()**2).sum())
        b = b-(a.conj()*b).sum()*a
        b = b/torch.sqrt((b.abs()**2).sum())
        return a, c*a+np.sqrt(1-c*c)*b
    u0, u1 = pair(vs[0], vs[1], cu)
    v0, v1 = pair(vs[2], vs[3], cv)
    return u0, u1, v0, v1

def ratio(par, cu, cv, t, mode='AH'):
    u0, u1, v0, v1 = frame(par, cu, cv)
    zs = [t**len(S)*Lexp(S, u0, v1, u1, v0) for S in ('A', 'B', 'AB')]
    e0 = sum(t**len(S)*Lexp(S, u0, v0, u0, v0).real for S in ('A', 'B', 'AB'))
    e1 = sum(t**len(S)*Lexp(S, u1, v1, u1, v1).real for S in ('A', 'B', 'AB'))
    def D(a, b):
        return torch.sqrt(torch.clamp(((a.abs()**2).sum()*(b.abs()**2).sum()-((a.conj()*b).sum()).abs()**2), min=1e-30))
    den = t*D(u0, u1)*D(v0, v1)+torch.sqrt(torch.clamp(e0*e1, min=1e-30))
    num = sum(torch.sqrt(z.real**2+z.imag**2+1e-30) for z in zs) if mode == 'AH' else (sum(zs)).abs()
    return num/den

def to_np(par, cu, cv):
    return [x.detach().numpy().reshape(9) for x in frame(par, cu, cv)]

def seeds(rng):
    e = np.eye(3)
    k = lambda a, b: np.kron(e[a], e[b])
    phi = (k(0, 0)+k(1, 1))/np.sqrt(2); psi = (k(0, 1)+k(1, 0))/np.sqrt(2)
    ghz = (k(0, 0)+k(1, 1)+k(2, 2))/np.sqrt(3)
    out = {
        'bell': [phi, psi, psi, phi],
        'bell2': [phi, (k(0,1)-k(1,0))/np.sqrt(2), psi, phi],
        'ghz': [ghz, k(0, 1), k(1, 0), ghz],
        'ghz2': [ghz, (k(0,0)+np.exp(2j*np.pi/3)*k(1,1)+np.exp(4j*np.pi/3)*k(2,2))/np.sqrt(3), ghz, k(2, 1)],
        '4.1': [k(0, 0), k(0, 1), k(1, 0), k(1, 1)],
        'prodspec': [np.kron(e[0], e[0]), np.kron((e[0]+e[1])/np.sqrt(2), e[0]), np.kron(e[1], e[0]), np.kron(e[1]*1.0, e[0])],
        'alt': [k(0, 0), k(1, 1), k(1, 1), k(0, 0)],
    }
    return out

def from_vecs(vecs, rng, noise):
    par = []
    for v in vecs:
        v = np.asarray(v, dtype=complex)+noise*(rng.standard_normal(9)+1j*rng.standard_normal(9))
        par += list(v.real)+list(v.imag)
    return torch.tensor(par)

def run(par0, cu, cv, t, mode='AH', iters=300):
    par = par0.clone().requires_grad_(True)
    opt = torch.optim.LBFGS([par], lr=1, max_iter=iters, line_search_fn='strong_wolfe',
                            tolerance_grad=1e-14, tolerance_change=1e-16)
    def closure():
        opt.zero_grad()
        loss = -ratio(par, cu, cv, t, mode)
        loss.backward()
        return loss
    try:
        opt.step(closure)
    except Exception as ex:
        pass
    return par.detach(), float(ratio(par.detach(), cu, cv, t, mode))

if __name__ == '__main__':
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    t = float(sys.argv[2]) if len(sys.argv) > 2 else 2/3
    nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    best = (0, None)
    t0 = time.time()
    overlaps = [(None, None), (0.0, 0.0), (0.3, 0.6), (0.7, 0.2), (0.9, 0.9), (0.5, -0.5)]
    for cu, cv in overlaps:
        starts = [('rand', torch.tensor(rng.standard_normal(72))) for _ in range(nrand)]
        for name, vecs in seeds(rng).items():
            for noise in (0.05, 0.3):
                starts.append((name+f'/{noise}', from_vecs(vecs, rng, noise)))
        loc = []
        for name, p0 in starts:
            par, R = run(p0, cu, cv, t)
            u0, u1, v0, v1 = to_np(par, cu, cv)
            s, lhs, rhs = ah_slack(u0, u1, v0, v1, t=t)   # independent numpy evaluation
            loc.append((R, name, s))
            if R > best[0]:
                best = (R, (cu, cv, name, s, lhs, rhs))
                np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'best_t{t:.3f}.npy'),
                        np.array([u0, u1, v0, v1]))
        loc.sort(key=lambda x: -x[0])
        print(f'overlaps {cu},{cv}: top R = ' + ', '.join(f'R-1={r-1:+.2e}({n},slack {s:.1e})' for r, n, s in loc[:3]), flush=True)
    print(f't={t}: max R-1 = {best[0]-1:+.3e}  info={best[1]}  time {time.time()-t0:.0f}s')
