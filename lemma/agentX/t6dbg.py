import numpy as np, nlopt as NL, xlib as X, f8start
JL,JM = X.covariant(-0.5452,1.2415,3,3)
m = NL.Model(3,3,cplx=False,mu=1e2,delta=0.0,obj='F')
x = m.init_from(JL,JM,np.eye(m.N)*1e-3)
f,g,info=m.fg(x); print(f, np.linalg.norm(g), info)
x2,info,res=m.run(x,100); print(res.message, res.nit, info)
