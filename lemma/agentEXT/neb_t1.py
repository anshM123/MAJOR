"""Mountain-pass (index-1) saddles of r between two local maxima: climbing-image nudged elastic band on f = -r,
then Levenberg-Marquardt polish of the climbing image and classification.
usage: neb_t1.py n d pairname seed   (pairs defined below)"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
n, d, pair, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
sys.argv = [sys.argv[0], str(n), str(d), '0', str(seed)]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'newton_t1.py')).read()
exec(src.split("print(f'# n=")[0])          # grad, hess, canon, newton, index, rfun
def X(U):
    U = np.asarray(U); return canon(np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)]))
def ghz_on(sites, n, d, phase=1.0):
    a = ket([1 if j in sites else 0 for j in range(n)], d); b = ket([0] * n, d)
    return np.stack([(a + phase * b) / 2 ** .5, (b - phase * a) / 2 ** .5])
def lu(U, rng, s=1.0):
    """random local unitary on every site."""
    Us = U.reshape((2,) + (d,) * n)
    for j in range(n):
        z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)); q, _ = np.linalg.qr(z)
        Us = np.moveaxis(np.tensordot(q, Us, axes=([1], [1 + j])), 0, 1 + j)
    return Us.reshape(2, -1)
rng = np.random.default_rng(seed)
if pair == 'g3swap':      # GHZ_3 (x) 0 on sites {0,1,2} vs {1,2,3}
    A = ghz_on([0, 1, 2], n, d); B = ghz_on([1, 2, 3], n, d)
elif pair == 'g3lu':      # GHZ_3 vs a random local-unitary image of itself? (same component: control)
    A = ghz_on(list(range(3)), n, d); B = lu(A, rng)
elif pair == 'gnlu':
    A = ghz_on(list(range(n)), n, d); B = lu(A, rng)
elif pair == 'g3g5':
    A = ghz_on([0, 1, 2], n, d); B = ghz_on(list(range(5)), n, d)
xa, xb = X(A), X(B)
K = 14
imgs = [canon((1 - s) * xa + s * xb + 0.05 * rng.standard_normal(xa.size)) for s in np.linspace(0, 1, K)]
imgs[0], imgs[-1] = xa, xb
k_spring, lr = 1.0, 0.02
t0 = time.time()
for it in range(1500):
    vals = [grad(x) for x in imgs]
    f = np.array([-v for v, g in vals]); G = [-g for v, g in vals]
    ci = 1 + int(np.argmax(f[1:-1]))
    new = list(imgs)
    for i in range(1, K - 1):
        tau = imgs[i + 1] - imgs[i - 1]; tau /= np.linalg.norm(tau)
        gperp = G[i] - (G[i] @ tau) * tau
        if i == ci:
            force = -G[i] + 2 * (G[i] @ tau) * tau
        else:
            fs = k_spring * (np.linalg.norm(imgs[i + 1] - imgs[i]) - np.linalg.norm(imgs[i] - imgs[i - 1])) * tau
            force = -gperp + fs
        new[i] = canon(imgs[i] + lr * force)
    imgs = new
    if it % 300 == 0:
        print(f'it {it}: min r on path = {-f.max():+.6f} (image {ci})  ({time.time()-t0:.0f}s)', flush=True)
x = newton(imgs[ci])
v, g = grad(x)
U = frame_from(torch.tensor(x), d ** n).detach()
eps, _ = eps_plane(U, n, d); po = product_overlap(U, n, d, rng)
sp = spectator_profile(U, n, d); big = max([popc(B) for B, val in sp.items() if val < 1e-6], default=0)
ip, iz, im = index(x)
cls = 'P' if (eps < 1e-7 or po > 1 - 1e-7) else ('SPEC' if big > 0 else 'OUT')
print(f'pass saddle [{pair}] n={n} d={d}: r={v:+.10f} |g|={np.linalg.norm(g):.1e} index(asc/0/desc)={ip}/{iz}/{im} '
      f'eps={eps:.3e} 1-po={1-po:.3e} spect={big} class={cls}', flush=True)
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', f'neb_{pair}_n{n}_d{d}_s{seed}.npy'), x)
