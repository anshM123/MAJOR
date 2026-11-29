import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaS')
from ideas import Setup, orth
rng = np.random.default_rng(1)
for k in (1, 2):
    for t in (0.5, 0.55):
        S = Setup(k, t); N = S.N
        A = orth(rng.standard_normal(4*N)+0j, N) if False else np.linalg.qr(rng.standard_normal((N,2))+1j*rng.standard_normal((N,2)))[0]
        B = np.linalg.qr(rng.standard_normal((N,2))+1j*rng.standard_normal((N,2)))[0]
        err = np.abs(S.gram(A, B)-S.brute_gram(A, B)).max()
        print('k', k, 't', t, 'max |implicit - kron| =', err)
