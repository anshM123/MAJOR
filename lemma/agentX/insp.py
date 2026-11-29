import numpy as np, nlopt as NL, xlib as X, sys
f=sys.argv[1]; cplx = '_c_' in f; D=int(sys.argv[2])
m = NL.Model(D,D,cplx=cplx); x=np.load(f)
A,B,R,JL,JM,J,s,Jh,P = m.parts(x)
sig = m.U.T@Jh@m.U
np.set_printoptions(precision=4,suppress=True,linewidth=150)
print("eig sig", np.linalg.eigvalsh(sig)); print("eig sigG", np.linalg.eigvalsh(X.ptB(sig)))
print("eig JL", np.linalg.eigvalsh(JL/np.trace(JL))); print("eig JM", np.linalg.eigvalsh(JM/np.trace(JM)))
print("eig JL^G", np.linalg.eigvalsh(X.ptB(JL)/np.trace(JL)) if D==3 else '')
print("rank P", np.sum(np.linalg.eigvalsh(P)>1e-6*np.abs(P).max()))
