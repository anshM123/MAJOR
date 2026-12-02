"""agentTPA exploration: TPA with phi0=|0..0>, chi0=(x)(c_j|0>+s_j|1>) (d=2); f=phi1, g=chi1.
K_j = V_j D - t s_j J  (V=[[c,-s],[s,c]], D=diag(1,-t), J=[[0,1],[-1,0]]);  Z = <g|(x)K_j|f>.
usage: python3 -I explore.py m t stmt real(0/1) nstart seed
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import tpalib as T
torch.set_default_dtype(torch.float64)

def sitemats(th, t):
    c, s = torch.cos(th), torch.sin(th)
    V = torch.stack([torch.stack([c, -s]), torch.stack([s, c])])
    D = torch.diag(torch.tensor([1.0, -t]))
    J = torch.tensor([[0., 1.], [-1., 0.]])
    return V, D, J, c, s

def app(ops, v, m):
    w = v.reshape((2,) * m)
    for j, O in enumerate(ops):
        w = torch.tensordot(O.to(w.dtype), w, dims=([1], [j])).movedim(0, j)
    return w.reshape(-1)

def evalq(th, f, g, m, t):
    """returns dict with q (tpalib) and split pieces"""
    loc = []
    for j in range(m):
        a = torch.zeros(2, dtype=torch.complex128); a[0] = torch.cos(th[j]); a[1] = torch.sin(th[j]); loc.append(a)
    c0 = loc[0]
    for a in loc[1:]: c0 = torch.kron(c0, a)
    p0 = torch.zeros(2 ** m, dtype=torch.complex128); p0[0] = 1
    q = T.q_all(p0.reshape((2,) * m), f.reshape((2,) * m), c0.reshape((2,) * m), g.reshape((2,) * m), m, 2, t)
    mats = [sitemats(th[j], t) for j in range(m)]
    A = [V @ D for (V, D, J, c, s) in mats]
    Z0 = torch.vdot(g.reshape(-1), app(A, f.reshape(-1), m))
    q['Z0'] = Z0
    return q

def stmt(name, q, t):
    if name == 'RS':   # |Z - Z0| <= sqrt(e00 e11)
        return (q['Z'] - q['Z0']).abs() - q['ee']
    if name == 'P1':
        return q['P1']
    if name == 'Z0':   # |Z0| <= B'
        return q['Z0'].abs() - q['Bp']
    raise ValueError

def main():
    m, t, name, real, ns, seed = int(sys.argv[1]), float(eval(sys.argv[2])), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    rng = np.random.default_rng(seed); D = 2 ** m
    best = -1e9
    for k in range(ns):
        th = torch.tensor(rng.uniform(0, np.pi / 2, m) if k % 2 else rng.uniform(0, 0.3, m))
        nf = D if real else 2 * D
        def unpack(p):
            if real:
                f = p[:D].to(torch.complex128); g = p[D:].to(torch.complex128)
            else:
                f = torch.complex(p[:D], p[D:2 * D]); g = torch.complex(p[2 * D:3 * D], p[3 * D:])
            return f / torch.linalg.norm(f), g / torch.linalg.norm(g)
        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            f, g = unpack(p)
            v = stmt(name, evalq(th, f, g, m, t), t)
            (-v).backward()
            return -v.item(), np.nan_to_num(p.grad.numpy().copy())
        x0 = rng.standard_normal(2 * nf)
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 300})
        if -r.fun > best:
            best = -r.fun; bx = (th.numpy(), r.x)
    print(f'EXPL m={m} t={t:.4f} stmt={name} real={real}: max gap {best:+.3e} th={np.round(bx[0],3)}', flush=True)
    return bx

if __name__ == '__main__':
    main()
