"""agentO1 adversarial search: maximise gap of a statement (gap > 0 = counterexample).
usage: python3 -I adv.py m d t stmt mode nrand seed [maxiter]
 modes: free | prodphi (phi0, phi1 products) | phi0z (phi0 = |0..0>) | prodall | z00 (phi0 = phi1 = |0..0>: half-spectator)
"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import o1lib as L
import stmts

def prodvec(p, m, d):
    """p: real tensor 2*m*d -> product unit vector (d,)*m"""
    z = torch.complex(p[:m * d], p[m * d:]).reshape(m, d)
    v = None
    for j in range(m):
        a = z[j] / torch.linalg.norm(z[j])
        v = a if v is None else torch.kron(v, a)
    return v.reshape((d,) * m)

def layout(m, d, mode):
    D = d ** m
    if mode == 'free': return ['g', 'g', 'g', 'g']
    if mode == 'prodphi': return ['p', 'p', 'g', 'g']
    if mode == 'prodall': return ['p', 'p', 'p', 'p']
    if mode == 'phi0z': return ['z', 'g', 'g', 'g']
    if mode == 'z00': return ['z', 'z', 'g', 'g']
    if mode == 'prodchi0': return ['p', 'g', 'p', 'g']
    raise ValueError(mode)

def sizes(m, d, kinds):
    return [2 * d ** m if k == 'g' else (2 * m * d if k == 'p' else 0) for k in kinds]

def unpack(x, m, d, kinds):
    out = []; i = 0
    for k, s in zip(kinds, sizes(m, d, kinds)):
        seg = x[i:i + s]; i += s
        if k == 'g':
            D = d ** m; v = torch.complex(seg[:D], seg[D:]); out.append((v / torch.linalg.norm(v)).reshape((d,) * m))
        elif k == 'p':
            out.append(prodvec(seg, m, d))
        else:
            z = torch.zeros(d ** m, dtype=torch.complex128); z[0] = 1; out.append(z.reshape((d,) * m))
    return out

def pack_vecs(vecs, m, d, kinds, rng, noise):
    xs = []
    for k, v in zip(kinds, vecs):
        if k == 'g':
            v = np.asarray(v).reshape(-1) + noise * (rng.standard_normal(d ** m) + 1j * rng.standard_normal(d ** m))
            xs.append(np.concatenate([v.real, v.imag]))
        elif k == 'p':
            xs.append(rng.standard_normal(2 * m * d) * (1 if noise > 0.5 else 1))
    return np.concatenate(xs) if xs else np.zeros(0)

def prodstart(m, d, kinds, rng, eps):
    xs = []
    for k in kinds:
        if k == 'g':
            v = np.zeros(d ** m, complex); v[0] = 1; v = v + eps * (rng.standard_normal(d ** m) + 1j * rng.standard_normal(d ** m))
            xs.append(np.concatenate([v.real, v.imag]))
        elif k == 'p':
            z = np.zeros((m, d)); z[:, 0] = 1; z = z + eps * rng.standard_normal((m, d)); zi = eps * rng.standard_normal((m, d))
            xs.append(np.concatenate([z.reshape(-1), zi.reshape(-1)]))
    return np.concatenate(xs)

def extra_starts(m, d):
    """saved counterexamples / structured points of other agents (full vectors)."""
    out = []
    D = d ** m
    def ld(path, k):
        try:
            x = np.load(path)
        except Exception:
            return None
        if x.size != 2 * k * D: return None
        z = (x[:k * D] + 1j * x[k * D:]).reshape(k, D)
        return [zz / np.linalg.norm(zz) for zz in z]
    base = os.path.join(HERE, '..')
    for f in ['agentOVR/cx_S30_m%d.npy' % m, 'agentOVR/fs_O1_m%d_d%d.npy' % (m, d), 'agentOVR/fs_S_m%d_d%d.npy' % (m, d),
              'agentOVR/fs_S30p_m%d_d%d.npy' % (m, d), 'agentOVR/fs_O1p_m%d_d%d.npy' % (m, d), 'agentOVR/fs_Osplit_m%d_d%d.npy' % (m, d)]:
        v = ld(os.path.join(base, f), 4)
        if v is not None: out.append((os.path.basename(f), v))
    for f in ['agentS1/cx_Kb_free_m%d_d%d.npy' % (m, d), 'agentS1/cx_G_prod_m%d_d%d.npy' % (m, d), 'agentS1/cx_S1R_prod_m%d_d%d.npy' % (m, d)]:
        v = ld(os.path.join(base, f), 3)
        if v is not None:
            out.append((os.path.basename(f), [v[0], v[0], v[1], v[2]]))
            out.append((os.path.basename(f) + 'b', [v[0], v[1], v[0], v[2]]))
    return out

def run(m, d, t, stmt, mode, nrand, seed, maxiter=300):
    rng = np.random.default_rng(seed)
    kinds = layout(m, d, mode)
    f = stmts.get(stmt)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        vs = unpack(p, m, d, kinds)
        q = L.extras(L.quantities(*vs, m, d, t), m, t)
        v = f(q, t)
        (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = []
    for i in range(nrand):
        starts.append(('rand%d' % i, rng.standard_normal(sum(sizes(m, d, kinds)))))
        starts.append(('nprod%d' % i, prodstart(m, d, kinds, rng, [0.05, 0.2, 0.5][i % 3])))
    S = L.structured(m, d)
    names = list(S)
    combos = [('Z', 'Z', 'W', 'W'), ('Z', 'W', 'Z', 'W'), ('Z', 'W', 'W', 'Z'), ('Z', 'G', 'Z', 'G'), ('Z', 'G-', 'G', 'Z'),
              ('G', 'G-', 'G', 'G-'), ('G', 'G-', 'G-', 'G'), ('W', 'Z', 'Z', 'W'), ('Z', 'W', 'G', 'G-')]
    if m >= 2:
        combos += [('Z', 'D2', 'Z', 'D2'), ('B0', 'B1', 'B0', 'B1'), ('B0', 'B3', 'B3', 'B0'), ('Z', 'B0', 'B0', 'Z'),
                   ('Z', '1', 'W', 'G'), ('Z', 'e1', 'Z', 'W'), ('e1', 'Z', 'Z', 'W'), ('W', 'D2', 'W', 'D2'), ('Z', 'W', 'W', 'D2')]
    for c in combos:
        for s in range(2):
            vecs = [S[k] for k in c]
            if any(k != 'g' for k in kinds):
                # products: random product start
                x = pack_vecs(vecs, m, d, kinds, rng, 0.03 * (s + 1))
            else:
                x = pack_vecs(vecs, m, d, kinds, rng, 0.03 * (s + 1))
            starts.append(('-'.join(c) + '~%d' % s, x))
    if all(k == 'g' for k in kinds):
        for nm, v in extra_starts(m, d):
            starts.append((nm, pack_vecs(v, m, d, kinds, rng, 0.0)))
            starts.append((nm + '~', pack_vecs(v, m, d, kinds, rng, 0.02)))
    best = (-1e9, None, None); t0 = time.time(); res = []
    for nm, x0 in starts:
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, nm)
    top = sorted(res, key=lambda a: -a[1])[:3]
    print(f'ADV m={m} d={d} t={t:.4f} stmt={stmt} mode={mode}: max gap {best[0]:+.3e} (from {best[2]}); top3 '
          f'{[(a, float("%.3g" % b)) for a, b in top]}; {len(starts)} starts {time.time()-t0:.0f}s', flush=True)
    return best, kinds

if __name__ == '__main__':
    a = sys.argv
    m, d, t, stmt, mode, nrand, seed = int(a[1]), int(a[2]), float(eval(a[3])), a[4], a[5], int(a[6]), int(a[7])
    mi = int(a[8]) if len(a) > 8 else 300
    b, kinds = run(m, d, t, stmt, mode, nrand, seed, mi)
    if b[0] > 1e-7:
        vs = unpack(torch.tensor(b[1]), m, d, kinds)
        np.save(os.path.join(HERE, f'cx_{stmt}_{mode}_m{m}_d{d}.npy'), np.stack([v.detach().numpy().reshape(-1) for v in vs]))
