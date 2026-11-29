import numpy as np
rng = np.random.default_rng(5)
w1 = w2 = np.inf
for trial in range(300000):
    k = rng.integers(1, 10); t = rng.uniform(0, 0.5); mode = rng.integers(3)
    if mode == 0: y = rng.uniform(0, 1, k)
    elif mode == 1: y = rng.choice([0, 1, rng.uniform()], k)
    else: y = 1 - rng.uniform(0, 1, k)**4
    Y = np.prod(y); c = t*(1-t)**(k-1); mu = (1-2*t)*(1-t)**(k-1)
    N11 = c + np.prod(y - t) - mu*Y; N22 = np.prod(1 - t*y) - mu + c*Y
    a = (N11 - 2*c*np.sqrt(Y))/c; b = (N22 - 2*c*np.sqrt(Y))/c
    if a < w1: w1, a1 = a, (k, t, y)
    if b < w2: w2, a2 = b, (k, t, y)
print("min (N11-2c sqrtY)/c =", w1, a1); print("min (N22-2c sqrtY)/c =", w2, a2)
