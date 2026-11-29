import numpy as np, nlopt as NL, xlib as X
rng=np.random.default_rng(1)
for cplx in (False,True):
  m = NL.Model(3,3,cplx=cplx,mu=10.0,delta=0.01, rR=20)
  x = rng.normal(size=sum(m.sizes)*(2 if cplx else 1))
  f,g,_ = m.fg(x)
  for k in range(5):
    dx = rng.normal(size=x.shape)*1e-6
    print(cplx, (m.fg(x+dx)[0]-m.fg(x-dx)[0])/2, g@dx)
