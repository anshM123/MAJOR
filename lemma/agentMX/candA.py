# Candidate A for (Q): N_l = Lam^{-1} P_f(Lam Y_l Lam) Lam^{-1}, f = eigenbasis of Lam C Lam.
# energy <= TrLam^2 and Tr(Lam^2 E)=0 automatic; test D-cost sum||offdiag_f(Lam Y Lam)||^2 <= sum||Y^0||^2
import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]))
tl=lambda X: X-np.trace(X)/2*np.eye(2)
worst=9; worstE=9
for t in range(20000):
    lam=np.exp(rng.uniform(-2,2)); L=np.diag([lam,1/lam]); K=rng.integers(1,4)
    Ys=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    if t%2: Ys=[np.diag(rng.standard_normal(2))+0.1*Y for Y in Ys]
    C=sum(Y@Y.conj().T for Y in Ys); ev,F=np.linalg.eigh(L@C@L)
    Zs=[F.conj().T@L@Y@L@F for Y in Ys]
    cost=sum(abs(Z[0,1])**2+abs(Z[1,0])**2 for Z in Zs); bud=sum(np.linalg.norm(tl(Y))**2 for Y in Ys)
    worst=min(worst,(bud-cost)/bud)
    Ns=[np.linalg.inv(L)@F@np.diag(np.diag(Z))@F.conj().T@np.linalg.inv(L) for Z in Zs]
    ec,Q=np.linalg.eigh(C); Cmh=Q@np.diag(ec**-.5)@Q.conj().T
    en=sum(np.linalg.norm(L@N@Cmh)**2 for N in Ns)/np.trace(L@L); worstE=min(worstE,1-en)
print('min rel D-slack',worst,' min energy slack',worstE)
