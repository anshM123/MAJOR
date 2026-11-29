"""Adversarial search over sparse anchors (fixed support, real weights) with the charge-sector solver.
Objective: t_lo(a) (lower-cap margin, penalised upper / J(K)); envelope gradient in a."""
import numpy as np, sys, time
from ycore import *; from anchors import *; from chargefo import *
k = int(sys.argv[1]); seed = int(sys.argv[2]); nw = int(sys.argv[3]); outer = int(sys.argv[4])
inner_it = int(sys.argv[5]) if len(sys.argv) > 5 else 150
rng = np.random.default_rng(seed)
logf = open('log_advc_k%d_s%d_n%d.txt' % (k, seed, nw), 'w')
def log(s): print(s, flush=True); logf.write(s + '\n'); logf.flush()
S = Setup(k)
while True:
    ws = sorted(set(''.join(map(str, rng.integers(0, 3, k))) for _ in range(nw)))
    if len(ws) == nw: break
basis = np.stack([word(w).real for w in ws], 1)
th = rng.normal(size=nw); th /= np.linalg.norm(th)
cf = ChargeFO(S, basis @ th, lowpen=1e4)
log('support %s  %s' % (ws, cf.info()))
t, Yb, Y = cf.inner(cf.B0, 100, 300)
hist = []
eta = 0.1
for it in range(outer):
    cf.set_anchor(basis @ th)
    t, Yb, Y = cf.inner(Y, 300, inner_it)
    f, GY, lmin = cf.fg(Y, 300)
    ga = cf.grad_a(Y)
    gth = basis.T @ ga; gth -= (gth @ th)*th
    hist.append(np.concatenate([[t, f], th]))
    log('it %d t_lo>=%.6f f=%.6f negs=(%.1e,%.1e) th=%s' % (it, t, f, cf.negs[0], cf.negs[1], np.round(th, 3)))
    th = th - eta*gth/max(np.linalg.norm(gth), 1e-12)*min(1.0, 20*abs(f) + 0.05)
    th /= np.linalg.norm(th)
H = np.array(hist); i = int(np.argmin(H[:, 1]))
log('MIN f %.6f (t_lo %.6f) at it %d th=%s' % (H[i, 1], H[i, 0], i, np.round(H[i, 2:], 4)))
np.save('advc_k%d_s%d_n%d.npy' % (k, seed, nw), H); np.save('advc_k%d_s%d_n%d_basis.npy' % (k, seed, nw), basis)
