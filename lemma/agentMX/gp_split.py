# General anchors U0=I, V0=Lam. Sufficient W-only condition:
#  exist W_l=N_l+E_l, Tr(Om E_l)=0, sum||Om E_l||^2 <= sum||(W_l Lam)^0||^2, sum Tr(B^{-1} Om N_l N_l^* Om) <= Tr Lam^2,  B=sum W^*W.
import numpy as np, cvxpy as cp, sys
rng=np.random.default_rng(int(sys.argv[1]))
def tl(X): return X-np.trace(X)/2*np.eye(2)
def test(Ws,Lam):
    Om=np.diag([Lam[1,1],Lam[0,0]]); B=sum(W.conj().T@W for W in Ws)
    ev,Q=np.linalg.eigh(B); Bmh=Q@np.diag(ev**-0.5)@Q.conj().T
    Es=[cp.Variable((2,2),complex=True) for _ in Ws]
    cons=[cp.trace(Om@E)==0 for E in Es]
    cons.append(sum(cp.sum_squares(Om@E) for E in Es)<=sum(np.linalg.norm(tl(W@Lam))**2 for W in Ws))
    obj=sum(cp.sum_squares(Bmh@Om@(W-E)) for W,E in zip(Ws,Es))
    pr=cp.Problem(cp.Minimize(obj),cons); pr.solve()
    return pr.value/np.trace(Lam@Lam)
for l0 in [0.7071,0.5,0.3,0.1]:
    Lam=np.diag([l0,np.sqrt(1-l0**2)]); worst=0
    for K in [1,2,3]:
        for t in range(40):
            Ws=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
            if t%3==1: Ws=[np.outer(W[0],W[1].conj())+1e-3*W for W in Ws]
            worst=max(worst,test(Ws,Lam))
    print('l0',l0,'max ratio (need <=1):',worst)
