import numpy as np, time
from core import Anchor
rng=np.random.default_rng(2026)
for t in range(2):
    v=rng.normal(size=243)+1j*rng.normal(size=243); t0=time.time()
    sp=Anchor(v,0.4).spectrum(k=1,tol=1e-7)
    print(f"qutrit n=5 Haar-random #{t}: min {sp['SA'][0]:.5f} top(defl) {sp['LA'][-1]:.5f} [{time.time()-t0:.0f}s]",flush=True)
