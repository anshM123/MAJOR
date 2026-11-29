import numpy as np, time, sys, pickle
from ycore import *; from anchors import *; from fosdp import *
S = Setup(3)
name = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed)
real = True
if name == 'real': a = real_rand(27, rng)
elif name == 'haar': a = haar(27, rng); real = False
elif name == 'w': a = wstate(3)
elif name == 'pw': a = xiong_pw()
elif name == 'eps0': a = xiong_eps(0)
elif name == 'zerofam': a = zero_family(3, rng); real = False
elif name == 'nearprod': a = near_product(3, rng, 0.1); real = False
fo = FO(S, a, real=real)
t0 = time.time()
print(name, seed, 'raw margins', np.round(fo.margins(fo.Y0()), 5), flush=True)
t, Y = fo.solve(betas=(100, 300, 1000, 3000), maxiter=150, tol_stop=float(sys.argv[3]) if len(sys.argv) > 3 else None)
print(name, seed, 'FINAL t3 >= %.6f margins %s nfev %d time %.0fs' % (t, np.round(fo.margins(Y), 6), fo.nfev, time.time()-t0), flush=True)
np.save('Y_%s_%d.npy' % (name, seed), Y); np.save('a_%s_%d.npy' % (name, seed), a)
