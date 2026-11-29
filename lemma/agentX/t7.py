import numpy as np, nlopt as NL, xlib as X, time, sys
seed=int(sys.argv[1]); rng=np.random.default_rng(seed)
cplx = sys.argv[2]=='c'; D=int(sys.argv[3]); delta=float(sys.argv[4]); eta=float(sys.argv[5]); start=sys.argv[6]
m = NL.Model(D,D,cplx=cplx,mu=1.0,delta=delta,obj='F',eta=eta)
if start=='cov':
    JL,JM = X.covariant(-0.5452,1.2415,D,D)
    x = m.init_from(JL,JM,np.eye(m.N)*1e-3,rng=rng,eps=0.3)
else:
    x = rng.normal(size=sum(m.sizes)*(2 if cplx else 1))*0.3
t0=time.time()
for mu in [1e0,1e1,1e2,1e3,1e4,1e5]:
    m.mu=mu
    x,info,res = m.run(x,maxiter=2500)
A,B,R,JL,JM,J,s,Jh,P = m.parts(x); sig=m.U.T@Jh@m.U
print(f"{sys.argv[1:]} TrF={info[3]:.5f} lmin(sigG)={info[0]:.5f} minH1={info[1]*m.N:.2e} minH2={info[2]*m.N:.2e} 9*lmin(sig)={9*np.linalg.eigvalsh(sig)[0]:.3f} t={time.time()-t0:.0f}",flush=True)
np.save(f"t7_{seed}_{sys.argv[2]}_{D}_{delta}_{eta}_{start}.npy",x)
