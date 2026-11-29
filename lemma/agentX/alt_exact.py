"""Exact-SDP (Clarabel) alternation from a nonlinear-search point: fix J_M, optimise (J_L,Q); fix J_L, optimise (J_M,Q).
objective Tr(F sigma), Tr sigma = 1, sigma >= eta I/9, margin on J+Q and Q^Gin."""
import numpy as np, nlopt as NL, xlib as X, sys, time
f=sys.argv[1]; D=int(sys.argv[2]); eta=float(sys.argv[3]); margin=float(sys.argv[4]); sweeps=int(sys.argv[5])
m = NL.Model(D,D,cplx=False); x=np.load(f)
A,B,R,JL,JM,J,s,Jh,P = m.parts(x)
W = X.F3()
t0=time.time()
for it in range(sweeps):
    for which in ('L','M'):
        Xv,Qv,st,ob = X.step2(JM if which=='L' else JL, which, W, D, D, margin=margin, eta=eta)
        if which=='L': JL=Xv
        else: JM=Xv
        sig=X.sigma_of(JL,JM,D,D)
        print(f"it{it} {which} {st} TrF={np.trace(W@sig):.6f} lmin(sigG)={X.lmin_pt(sig)[0]:.6f} 9lmin(sig)={9*np.linalg.eigvalsh(sig)[0]:.3f} t={time.time()-t0:.0f}",flush=True)
np.save(f.replace('.npy','_alt.npy'), np.array([JL,JM]))
