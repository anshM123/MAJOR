import numpy as np, nlopt as NL, xlib as X, time, sys
rng=np.random.default_rng(int(sys.argv[1]))
cplx = sys.argv[2]=='c'; D=int(sys.argv[3]); start=sys.argv[4]
m = NL.Model(D,D,cplx=cplx,mu=1e2,delta=0.0)
if start=='cov':
    JL,JM = X.covariant(-0.5452,1.2415,D,D)
    x = m.init_from(JL,JM,np.eye(m.N)*1e-3,rng=rng,eps=float(sys.argv[5]))
else:
    x = rng.normal(size=sum(m.sizes)*(2 if cplx else 1))*0.3
t0=time.time()
for mu in [1e1,1e2,1e3,1e4,1e5,1e6]:
    m.mu=mu
    x,info,res = m.run(x,maxiter=4000)
    print(f"mu={mu:.0e} lmin(sigG)={info[0]:.5f} minH1={info[1]:.2e} minH2={info[2]:.2e} nit={res.nit} t={time.time()-t0:.0f}",flush=True)
np.save(f"t3_{sys.argv[1]}_{sys.argv[2]}_{D}_{start}.npy",x)
