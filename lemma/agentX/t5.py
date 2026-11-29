import numpy as np, nlopt as NL, xlib as X, time, sys
seed=int(sys.argv[1]); rng=np.random.default_rng(seed)
cplx = sys.argv[2]=='c'; D=int(sys.argv[3]); delta=float(sys.argv[4])
m = NL.Model(D,D,cplx=cplx,mu=1e2,delta=delta,obj='F')
if len(sys.argv)>5:
    x = np.load(sys.argv[5])
else:
    JL,JM = X.covariant(-0.5452,1.2415,D,D)
    x = m.init_from(JL,JM,np.eye(m.N)*1e-3,rng=rng,eps=0.5)
t0=time.time()
for mu in [1e1,1e2,1e3,1e4,1e5]:
    m.mu=mu
    x,info,res = m.run(x,maxiter=3000)
print(f"{sys.argv[1:]} TrF={info[3]:.5f} lmin(sigG)={info[0]:.5f} minH1={info[1]*m.N:.2e} minH2={info[2]*m.N:.2e} (scaled) t={time.time()-t0:.0f}",flush=True)
np.save(f"t5_{seed}_{sys.argv[2]}_{D}_{delta}.npy",x)
