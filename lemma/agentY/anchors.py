"""Anchor families used in the tests."""
import numpy as np
from functools import reduce
d = 3
def kron(*vs): return reduce(np.kron, vs)
def e(i): v = np.zeros(d, complex); v[i] = 1; return v
def word(s): return kron(*[e(int(c)) for c in s])
def haar(N, rng): v = rng.normal(size=N) + 1j*rng.normal(size=N); return v/np.linalg.norm(v)
def real_rand(N, rng): v = rng.normal(size=N).astype(complex); return v/np.linalg.norm(v)
def product(k, rng): return kron(*[haar(d, rng) for _ in range(k)])
def near_product(k, rng, eps): p = product(k, rng); v = p + eps*haar(d**k, rng); return v/np.linalg.norm(v)
def ghz(k, s=(1, 1, 1)):
    v = sum(s[i]*word(str(i)*k) for i in range(3)); return v/np.linalg.norm(v)
def wstate(k):
    v = sum(word(''.join('1' if j == i else '0' for j in range(k))) for i in range(k)); return v/np.linalg.norm(v)
ISO = np.array([1, 1j, 0])/np.sqrt(2)
def zero_family(k, rng, i=0, j=1, v=None, vp=None):
    """agent H's zero family v_i (x) v'_j (x) X, v, v' isotropic, X real."""
    v = ISO if v is None else v; vp = ISO if vp is None else vp
    X = rng.normal(size=d**(k-2)); X = X/np.linalg.norm(X)
    T = np.kron(np.kron(v, vp), X).reshape([d]*k)
    # place v at site i, v' at site j
    rest = [r for r in range(k) if r not in (i, j)]
    order = [i, j] + rest
    inv = np.argsort(order)
    T = T.transpose(inv)
    out = T.reshape(-1).astype(complex); return out/np.linalg.norm(out)
def xiong_pw(k=3):
    w = word('100') + word('010') + word('001'); v = 5*w + word('222'); return v/np.linalg.norm(v)
def xiong_eps(eps=0.0):
    v = word('100') + 10*word('010') + (10-eps)*word('001') + (1+eps)*word('222'); return v/np.linalg.norm(v)
