"""Operator-level adaptivity test (n=4): for C in V_2 (rank 2), can a single-site product contraction <a|C|b>_k
land on V_1 (all pair traces on the remaining 3 sites vanish)?  Report min over (a,b) of
R_k = sum_{J pair, k notin J} ||<a|Tr_J C|b>_k||^2 / ||<a|C|b>_k||^2.  usage: seeds"""
import numpy as np, sys, itertools, ddelib as L
from scipy.optimize import minimize
n=4; d=3; seeds=int(sys.argv[1]) if len(sys.argv)>1 else 3

def slice_point(rng):
    a=np.array([0,0,0,1.,1.]); f,unp,nx=L.make_obj(n,a)
    best=None
    for _ in range(2):
        o=minimize(f,rng.standard_normal(nx),jac=True,method='L-BFGS-B',options={'maxiter':50000,'gtol':1e-14,'ftol':1e-16})
        if best is None or o.fun<best.fun: best=o
    U,V=unp(best.x); C=U@V.conj().T; return C/np.linalg.norm(C), best.fun

def contract(T, k, a, b):
    # T tensor [3]*2n ; returns <a|_k T |b>_k as tensor over remaining sites
    T=np.tensordot(a.conj(), T, axes=([0],[k]))          # removes row axis k
    m=T.ndim//2  # now row axes n-1, col axes n
    T=np.tensordot(T, b, axes=([ (n-1)+k ],[0]))
    return T

def R(C, k, x):
    a=x[0:3]+1j*x[3:6]; b=x[6:9]+1j*x[9:12]
    T=C.reshape([d]*2*n); Ck=contract(T,k,a,b)      # tensor over n-1 sites
    m=n-1; num=0.0
    for J in itertools.combinations(range(m),2):
        num+=np.linalg.norm(L.ptr(Ck,J,m))**2
    return num/np.linalg.norm(Ck)**2

def word_example():
    # C = |0000><y|, y = sum over pairs of words with zeros exactly on the pair, ones elsewhere (rank 1, in V_2, complete pair graph)
    u=np.zeros([d]*n); u[(0,)*n]=1; y=np.zeros([d]*n)
    rng=np.random.default_rng(3)
    for J in itertools.combinations(range(n),2):
        w=[1]*n
        for j in J: w[j]=0
        y[tuple(w)]=rng.uniform(0.5,1.5)
    C=np.outer(u.reshape(-1),y.reshape(-1)); return C/np.linalg.norm(C)

rng=np.random.default_rng(11)
cases=[('word example |0^4><y| (rank 1)', word_example(), 0.0)]
for sd in range(seeds):
    C,res=slice_point(rng); cases.append((f'random V_2 rank-2 point #{sd}',C,res))
for name,C,res in cases:
    P,t=L.click_law(C,n)
    pairs=[t[J] for J in itertools.combinations(range(n),2)]
    out=[]
    for k in range(n):
        best=np.inf
        for _ in range(6):
            o=minimize(lambda x:R(C,k,x), rng.standard_normal(12), method='BFGS', options={'gtol':1e-12,'maxiter':4000})
            best=min(best,o.fun)
        out.append(best)
    print(f"{name}: slice residual={res:.1e}, law={np.round(P,4)}, pair t_J min/max={min(pairs):.3e}/{max(pairs):.3e}, min_ab R_k per site={np.round(out,5)}",flush=True)
