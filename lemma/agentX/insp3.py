import numpy as np, nlopt as NL, xlib as X, sys
f=sys.argv[1]; cplx = '_c_' in f; D=int(sys.argv[2])
m = NL.Model(D,D,cplx=cplx); x=np.load(f)
A,B,R,JL,JM,J,s,Jh,P = m.parts(x)
sig = m.U.T@Jh@m.U
np.set_printoptions(precision=4,suppress=True,linewidth=150)
print("eig sig", np.linalg.eigvalsh(sig)); print("eig sigG", np.linalg.eigvalsh(X.ptB(sig)))
print("diag sig", np.real(np.diag(sig)))
u3=np.eye(3).reshape(-1)/np.sqrt(3); print("<Phi|sig|Phi>", np.real(u3@sig@u3), "TrF", np.real(np.trace(X.F3()@sig)))
print("eig JL", np.linalg.eigvalsh(JL/np.trace(JL))); print("eig JM", np.linalg.eigvalsh(JM/np.trace(JM)))
w,V=np.linalg.eigh(X.ptB(sig)); v=V[:,0].reshape(3,3); print("Schmidt of min eigvec of sigG", np.linalg.svd(v)[1])
w,V=np.linalg.eigh(JL); print("top JL eigvec as 3x3 (in x out):\n", V[:,-1].reshape(3,3)); 
w,V=np.linalg.eigh(JM); print("top JM eigvec:\n", V[:,-1].reshape(3,3))
print("sig:\n", np.real(sig)*100)
