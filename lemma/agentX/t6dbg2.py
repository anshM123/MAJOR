import numpy as np, nlopt as NL, xlib as X, f8start
VA=np.eye(8)[:3]; VB=VA
JL,JM,Q = f8start.build(VA,VB)
U=X.umat(8,8); J=np.kron(JL,JM); s=np.trace(U.T@J@U); P=(J-Q)/s
m = NL.Model(8,8,cplx=False,mu=1e2,delta=0.002,obj='F')
x = m.init_from(JL,JM,P)
f,g,info=m.fg(x); print(f, np.linalg.norm(g), info)
for t in [1e-8,1e-6,1e-4,1e-2]:
    print(t, m.fg(x-t*g)[0], m.fg(x-t*g)[2])
m.mu=1.0; x2,info,res=m.run(x,50); print(res.message,res.nit,res.nfev,info)
