"""AH_tw in the basis form (agentOVR Prop 2):  AH_tw <=> R'(U,V) = |z| / (t B_t + sqrt(a b)) <= 1 for ALL orthonormal bases,
a = <u0v0|Ahat|u0v0>, b = <u1v1|Ahat|u1v1>, z = <u0v1|Ahat|u1v0>, Ahat = (x)_j((1+t) - tF_j) - 1.
R' is smooth where z != 0.  Maximise R' over pairs of frames (the basis choice is part of the frame) from random starts;
classify each converged point: eps (anchored iff 0), cut (common product cut), overlap of spans.
usage: crit_ah2.py n d nstarts seed"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
n, d, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
t = T23; D = d ** n; rng = np.random.default_rng(seed)
omh = torch.tensor(om_hat(n, t), dtype=CT)
pc = np.array([popc(T) for T in range(1 << n)])
oddm = torch.tensor((pc % 2 == 1).astype(float)); wB = torch.tensor(np.where(pc % 2 == 1, t ** (pc - 1.0), 0.0))
def frames(x):
    return frame_from(x[:4 * D], D), frame_from(x[4 * D:], D)
def parts(U, V):
    K = cross_tensor(torch.cat([U, V], 0), n, d)
    W = torch.einsum('R,Rabce->abce', omh, K)        # W[a,b,c,e] = <w_a w_b|Ahat|w_c w_e>, w = (u0,u1,v0,v1)
    a = W[0, 2, 0, 2].real; b = W[1, 3, 1, 3].real; z = W[0, 3, 1, 2]
    sU = 2 * walsh_vec(K[:, 0, 1, 0, 1], n).real * oddm; sV = 2 * walsh_vec(K[:, 2, 3, 2, 3], n).real * oddm
    Bt = (wB * torch.sqrt(torch.clamp(sU, min=0) * torch.clamp(sV, min=0) + 1e-300)).sum()
    return a, b, z, Bt
def negR(x):
    a, b, z, Bt = parts(*frames(x))
    return -torch.sqrt(z.real ** 2 + z.imag ** 2 + 1e-300) / (t * Bt + torch.sqrt(torch.clamp(a * b, min=0) + 1e-300))
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = negR(xt); g, = torch.autograd.grad(v, xt)
    return v.item(), np.nan_to_num(g.numpy().copy())
def canon(x):
    out = []
    for W in frames(torch.tensor(x)):
        z = W.T.detach().numpy(); out.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
    return np.concatenate(out)
print(f"# AH_tw basis-form ratio R' , n={n} d={d} t={t:.4f} seed={seed}", flush=True)
rows = []
for s in range(nst):
    t0 = time.time()
    res = minimize(fg, rng.standard_normal(8 * D), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12, 'maxcor': 30})
    x = canon(res.x)
    res = minimize(fg, x, jac=True, method='BFGS', options={'maxiter': 3000, 'gtol': 1e-11})
    x = canon(res.x); v, g = fg(x); gn = np.linalg.norm(g)
    U, V = [W.detach() for W in frames(torch.tensor(x))]
    eps = eps_pair(U, V, n, d, t)
    cu, cv = spectator_profile(U, n, d), spectator_profile(V, n, d)
    big = max([popc(B) for B in cu if cu[B] < 1e-6 and cv[B] < 1e-6], default=0)
    ov = np.linalg.svd((U.conj() @ V.T).numpy(), compute_uv=False)
    a, b, z, Bt = parts(U, V)
    cls = 'ANCH' if eps < 1e-7 else ('CUT' if big > 0 else 'OUT')
    rows.append((-v, gn, cls))
    print(f"{s:3d} R'={-v:+.9f} |g|={gn:.1e} eps={eps:.2e} cut={big} Bt={Bt.item():.5f} a={a.item():.4f} b={b.item():.4f} |z|={abs(z.item()):.4f} "
          f"cos(spanU,spanV)={ov[0]:.4f},{ov[1]:.4f} class={cls} ({time.time()-t0:.0f}s)", flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', f'ah2_n{n}_d{d}_s{seed}_{s}.npy'), x)
print('# summary:', {c: sum(1 for r in rows if r[2] == c) for c in ('ANCH', 'CUT', 'OUT')}, ' max =', max(r[0] for r in rows))
