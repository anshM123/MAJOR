import numpy as np, sys
from ycore import *
from anchors import *
def raw(S, a):
    o = anchor_objects(S, a); N = S.N
    P = np.kron(o['Vp'], np.eye(N))
    up = np.linalg.eigvalsh(P.conj().T @ (S.W - o['Q']) @ P)[0]
    lo = np.linalg.eigvalsh(S.W + o['Q'])[0]
    return up, lo
rng = np.random.default_rng(0)
for k in [2, 3]:
    S = Setup(k)
    fams = {'haar': lambda: haar(S.N, rng), 'real': lambda: real_rand(S.N, rng),
            'product': lambda: product(k, rng), 'nearprod1e-2': lambda: near_product(k, rng, 1e-2),
            'nearprod1e-1': lambda: near_product(k, rng, 1e-1),
            'zerofam': lambda: zero_family(k, rng)}
    for name, f in fams.items():
        res = np.array([raw(S, f()) for _ in range(20)])
        print(k, name, 'min up %.4g  min lo %.4g   frac up<0 %.2f lo<0 %.2f' % (res[:, 0].min(), res[:, 1].min(), (res[:, 0] < -1e-12).mean(), (res[:, 1] < -1e-12).mean()))
    for name, a in [('ghz', ghz(k)), ('w', wstate(k)), ('ghz(10,10,1)', ghz(k, (10, 10, 1)))] + ([('xiong_pw', xiong_pw()), ('xiong_eps0', xiong_eps(0))] if k == 3 else []):
        print(k, name, 'up %.4g lo %.4g' % raw(S, a))
