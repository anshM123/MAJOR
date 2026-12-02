# solve (Q) by cvxpy for given Ys, print optimal N, E
import numpy as np, cvxpy as cp
def tl(X): return X-np.trace(X)/2*np.eye(2)
def solveQ(Ys,lam):
    L=np.diag([lam,1/lam]); C=sum(Y@Y.conj().T for Y in Ys)
    ev,Q=np.linalg.eigh(C); Cmh=Q@np.diag(ev**-0.5)@Q.conj().T
    Es=[cp.Variable((2,2),complex=True) for _ in Ys]
    cons=[cp.trace(L@L@E)==0 for E in Es]+[sum(cp.sum_squares(L@E@L) for E in Es)<=sum(np.linalg.norm(tl(Y))**2 for Y in Ys)]
    pr=cp.Problem(cp.Minimize(sum(cp.sum_squares(L@(Y-E)@Cmh) for Y,E in zip(Ys,Es))),cons); pr.solve()
    return pr.value/np.trace(L@L),[Y-E.value for Y,E in zip(Ys,Es)],[E.value for E in Es]
if __name__=="__main__":
    np.set_printoptions(precision=4,suppress=True)
    rng=np.random.default_rng(0); lam=0.5
    for t in range(3):
        Y=rng.standard_normal((2,2))
        v,Ns,Es=solveQ([Y],lam)
        print('ratio',v,'\nY',Y,'\nN',Ns[0].real,'\nE',Es[0].real,'\nC eig',np.linalg.eigh(Y@Y.T))
