"""Four-state inequalities for the orthogonal-site class O1 (u_k = |k> phi_k, v_k = |k> chi_k), spectator on m sites.
 Uses agentSLT/slt.py conventions for purities (Walsh transforms).
 quantities for unit phi0, phi1, chi0, chi1 in (C^d)^{(x) m}:
   x_R(a,b) = <a b|F_R|a b> = Tr rho^a_R rho^b_R ;  laws pi^U = walsh(x(phi0,phi1)), pi^V = walsh(x(chi0,chi1))
   e(a,b) = sum_R (1+t)^{m-|R|} (-t)^{|R|} x_R(a,b) - 1      (energy <ab|G-1|ab>)
   B = sum_{E even} t^|E| sqrt(pi^U pi^V) + sum_{E odd} t^{|E|-1} sqrt(pi^U pi^V)
 statements (gap must be <= 0):
   O1  : t|<p|G|q>| - tB - sqrt(e00 e11)              (exactly AH_tw on O1)
   O1p : t|<p|G|q>| - tB - sqrt(e01 e10)              (K1-chain form, (p,q) energies)
   S   : |<phi0|phi1><chi0|chi1>| - B - kappa sqrt(e01 e10)   (sufficient for O1p)
 p = phi0 (x) chi1, q = phi1 (x) chi0.
"""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentSLT'))
import numpy as np, torch
from scipy.optimize import minimize
import slt

def xR(X, Y, m, d):
    """x_R = <X Y|F_R|X Y> = Tr rho^X_R rho^Y_R  (torch or numpy), via slt.purities."""
    a, b, x = slt.purities(X, Y, m, d)
    return x

def cross(X1, Y1, X2, Y2, m, d):
    """c_R = <X1 Y1|F_R|X2 Y2> = Tr[ Tr_{R^c}|X2><X1| Tr_{R^c}|Y2><Y1| ]  (complex), torch."""
    out = []
    for R in range(1 << m):
        p, r = slt.perm_for(R, m)
        A1 = X1.permute(*p).reshape(d ** r, -1); A2 = X2.permute(*p).reshape(d ** r, -1)
        B1 = Y1.permute(*p).reshape(d ** r, -1); B2 = Y2.permute(*p).reshape(d ** r, -1)
        MX = A2 @ A1.conj().T      # Tr_{R^c} |X2><X1|  (on R)
        MY = B2 @ B1.conj().T
        out.append(torch.einsum('ac,ca->', MX, MY))
    return torch.stack(out)

def quantities(ph, m, d, t):
    p0, p1, c0, c1 = ph
    pc = slt.popcount(m)
    w = torch.tensor([(1 + t) ** (m - k) * (-t) ** k for k in pc])
    en = lambda X, Y: (w * xR(X, Y, m, d)).sum() - 1
    piU = slt.walsh(xR(p0, p1, m, d), m); piV = slt.walsh(xR(c0, c1, m, d), m)
    cw = torch.tensor([t ** k if k % 2 == 0 else t ** (k - 1) for k in pc])
    B = (cw * torch.sqrt(torch.clamp(piU, min=0) * torch.clamp(piV, min=0) + 1e-300)).sum()
    Z = (w.to(torch.complex128) * cross(p0, c1, p1, c0, m, d)).sum()     # <p|G|q>
    e00, e11, e01, e10 = en(p0, c0), en(p1, c1), en(p0, c1), en(p1, c0)
    ov = torch.abs(torch.vdot(p0.reshape(-1), p1.reshape(-1)) * torch.vdot(c0.reshape(-1), c1.reshape(-1)))
    sq = lambda a, b: torch.sqrt(torch.clamp(a, min=0) * torch.clamp(b, min=0) + 1e-300)
    kap = (1 - t) / t
    # Lemma R lower bounds for the (p,q) energies (agentSLT): kappa e >= R = 1 - max(q_0, sqrt((1-mu)_+))
    def Rlow(X, Y):
        q0 = slt.walsh(xR(X, Y, m, d), m)[0]
        mu = 0.5 * sum(1 - xR(X, Y, m, d)[1 << j] for j in range(m))
        return 1 - torch.maximum(q0, torch.sqrt(torch.clamp(1 - mu, min=1e-300)))
    Rp, Rq = Rlow(p0, c1), Rlow(p1, c0)
    B0 = torch.sqrt(torch.clamp(piU[0], min=0) * torch.clamp(piV[0], min=0) + 1e-300)
    extra = dict(S2=ov - B0 - sq(Rp, Rq), S2B=ov - B - sq(Rp, Rq), Rp=Rp, Rq=Rq,
                 LRp=kap * e01 - Rp, LRq=kap * e10 - Rq)
    # one-sided (phi0 = phi1 = phi := p0): S1 and S3
    sp = slt.walsh(xR(p0, p0, m, d), m); s0 = slt.walsh(xR(c0, c0, m, d), m); s1 = slt.walsh(xR(c1, c1, m, d), m)
    nu = slt.walsh(xR(c0, c1, m, d), m)
    ev = torch.tensor([t ** k if k % 2 == 0 else 0.0 for k in pc])
    Bnu = (ev * sq(sp, nu)).sum(); B0s = (ev * sq(sp, s0)).sum(); B1s = (ev * sq(sp, s1)).sum()
    ovc = torch.abs(torch.vdot(c0.reshape(-1), c1.reshape(-1)))
    ee0, ee1 = en(p0, c0), en(p0, c1)
    extra['S1'] = ovc - Bnu - kap * sq(ee0, ee1)
    extra['S3'] = ovc - Bnu - sq(1 - B0s, 1 - B1s)
    r0 = lambda a, b: torch.sqrt(torch.clamp(a[0], min=0) * torch.clamp(b[0], min=0) + 1e-300)
    extra['S30p'] = ovc - torch.sqrt(torch.clamp(nu[0], min=1e-300)) - sq(1 - torch.sqrt(torch.clamp(s0[0], min=1e-300)), 1 - torch.sqrt(torch.clamp(s1[0], min=1e-300)))
    extra['S30'] = ovc - r0(sp, nu) - sq(1 - r0(sp, s0), 1 - r0(sp, s1))
    extra['Osplit'] = t * ov + t * torch.abs(Z - torch.vdot(p0.reshape(-1), p1.reshape(-1)) * torch.vdot(c1.reshape(-1), c0.reshape(-1))) - t * B - sq(e00, e11)
    return dict(**extra, O1=t * torch.abs(Z) - t * B - sq(e00, e11), O1p=t * torch.abs(Z) - t * B - sq(e01, e10),
                S=ov - B - kap * sq(e01, e10), B=B, Z=Z)

def unpack(x, m, d):
    D = d ** m; z = torch.complex(x[:4 * D], x[4 * D:]).reshape(4, D)
    return [(v / torch.linalg.norm(v)).reshape((d,) * m) for v in z]

def run(m, d, t, stmt, nrand, seed, maxiter=300):
    rng = np.random.default_rng(seed); D = d ** m
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        v = quantities(unpack(p, m, d), m, d, t)[stmt]; (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = []
    for i in range(nrand):
        starts.append(('rand%d' % i, rng.standard_normal(8 * D)))
        # near-product starts (tight region)
        b = np.zeros((4, D)); b[:, 0] = 1
        z = b + 0.3 * rng.standard_normal((4, D)); starts.append(('nprod%d' % i, np.concatenate([z.reshape(-1), 0.3 * rng.standard_normal(4 * D)])))
    # SLT-type start: phi0 = phi1 = |0..0>, chi0 = chi1 = W ; anchored-type: phi0 = chi0 = 0, phi1 = chi1 = W
    zero = np.zeros(D); zero[0] = 1
    W = np.zeros(D)
    for j in range(m): W[d ** j] = 1
    W /= np.linalg.norm(W)
    for nm, vecs in [('slt', [zero, zero, W, W]), ('anch', [zero, W, zero, W]), ('mix', [zero, W, W, zero])]:
        z = np.stack(vecs) + 0.05 * rng.standard_normal((4, D))
        starts.append((nm, np.concatenate([z.reshape(-1), 0.05 * rng.standard_normal(4 * D)])))
    best = (-1e9, None); t0 = time.time(); res_all = []
    for nm, x0 in starts:
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        res_all.append((nm, -r.fun))
        if -r.fun > best[0]: best = (-r.fun, r.x, nm)
    top = sorted(res_all, key=lambda a: -a[1])[:3]
    print(f'FOURSTATE m={m} d={d} t={t:.4f} stmt={stmt}: max gap {best[0]:+.4e} (from {best[2]}); top3 '
          f'{[(a, round(b, 7)) for a, b in top]}; {len(starts)} starts {time.time()-t0:.0f}s', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    m, d, t, stmt, nrand, seed = int(a[1]), int(a[2]), float(eval(a[3])), a[4], int(a[5]), int(a[6])
    b = run(m, d, t, stmt, nrand, seed)
    if b[0] > -1e-7: np.save(f'fs_{stmt}_m{m}_d{d}.npy', b[1])
