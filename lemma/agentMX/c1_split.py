# Test sufficient condition (C): for W_1..W_m 2x2, exist traceless E_l with
#  sum||E_l||^2 <= sum||W_l^0||^2  and  sum (W_l-E_l)(W_l-E_l)^* <= sum W_l^* W_l.
import numpy as np, cvxpy as cp, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def test(Ws):
    m=len(Ws); B=sum(W.conj().T@W for W in Ws)
    Es=[cp.Variable((2,2),complex=True) for _ in range(m)]
    X=cp.hstack([Ws[l]-Es[l] for l in range(m)])
    M=cp.bmat([[B,X],[X.H,np.eye(2*m)]])
    cons=[M>>0]+[cp.trace(E)==0 for E in Es]
    obj=cp.Minimize(sum(cp.sum_squares(E) for E in Es))
    pr=cp.Problem(obj,cons); pr.solve(solver=cp.SCS,eps=1e-9,max_iters=20000)
    W0=sum(np.linalg.norm(W-np.trace(W)/2*np.eye(2))**2 for W in Ws)
    return pr.value, W0
worst=9
for m in [1,2,3]:
    for t in range(30):
        Ws=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(m)]
        v,w0=test(Ws); worst=min(worst,(w0-v)/w0)
        if (w0-v)/w0<0: print('FAIL m',m,v,w0)
    print('m',m,'worst rel margin',worst)
