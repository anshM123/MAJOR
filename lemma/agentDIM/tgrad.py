import numpy as np
from balopt import pen_and_grad
n=3; rng=np.random.default_rng(0); V=rng.standard_normal((27,2))
f,g=pen_and_grad(V,n); E=rng.standard_normal(V.shape); h=1e-6
print((pen_and_grad(V+h*E,n)[0]-pen_and_grad(V-h*E,n)[0])/(2*h), np.sum(g*E))
