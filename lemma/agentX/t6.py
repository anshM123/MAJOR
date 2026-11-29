import numpy as np, nlopt as NL, xlib as X, time, sys, f8start
seed=int(sys.argv[1]); rng=np.random.default_rng(seed); delta=float(sys.argv[2]); mode=sys.argv[3]; iters=int(sys.argv[4])
if mode=='proj': VA=np.eye(8)[:3]; VB=VA
else: VA=rng.normal(size=(3,8)); VB=rng.normal(size=(3,8))
JL,JM,Q = f8start.build(VA,VB)
U=X.umat(8,8); J=np.kron(JL,JM); s=np.trace(U.T@J@U); P=(J-Q)/s
m = NL.Model(8,8,cplx=False,mu=1e2,delta=delta,obj='F')
x = m.init_from(JL,JM,P)
f,g,info = m.fg(x); print("start", info, flush=True)
t0=time.time()
for mu in [1e0,1e1,1e2,1e3,1e4]:
    m.mu=mu
    x,info,res = m.run(x,maxiter=iters)
    print(f"{sys.argv[1:]} mu={mu:.0e} TrF={info[3]:.5f} lmin={info[0]:.5f} minH1={info[1]*m.N:.2e} minH2={info[2]*m.N:.2e} nit={res.nit} t={time.time()-t0:.0f}",flush=True)
    np.save(f"t6_{seed}_{mode}_{delta}.npy",x)
