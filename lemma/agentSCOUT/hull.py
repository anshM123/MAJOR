"""(b) Achievable set of S_n-symmetric sector coordinates G_k = sum_{|T|=k} g(T) (g = w_S - w_A, gauge
invariant), normalised by ||C||^2 = sum_k G_k = 1, for rank-2 C.  Support function in direction lam:
min_C sum_k lam_k G_k(C).  Reports minimisers and their G-vectors (candidate extreme points)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np, itertools
from scipy.optimize import minimize
from scout import *
from fams import families
from rigidity import embed
def Jlist(n): return [frozenset(J) for k in range(n+1) for J in itertools.combinations(range(n), k)]
def beta_from_lam(lam, n):
    JJ = Jlist(n); b = np.zeros(len(JJ))
    for i, J in enumerate(JJ):
        for k in range(n+1):
            for T in itertools.combinations(range(n), k):
                b[i] += lam[k]*(-1)**len(J & set(T))/2**n
    return JJ, b
def fobj(x, n, JJ, b):
    D = 3**n; z = x.reshape(4, D, 2); U = z[0]+1j*z[1]; V = z[2]+1j*z[3]; C = U@V.conj().T
    N2 = np.vdot(C, C).real; G = np.zeros((D, D), complex); f = 0
    for J, bj in zip(JJ, b):
        if bj == 0: continue
        TJ = ptrace(C, n, J); f += bj*np.vdot(TJ, TJ).real; G += bj*embed(TJ, n, J)
    val = f/N2; Gn = (G - val*C)/N2
    gU = 2*(Gn@V); gV = 2*(Gn.conj().T@U)
    return val, np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
def Gvec(C, n):
    g = g_from_trnorms(trnorms(C, n), n); N2 = np.vdot(C, C).real
    G = np.zeros(n+1)
    for T, v in g.items(): G[len(T)] += v
    return G/N2
def support(lam, n, seeds, restarts, rng):
    JJ, b = beta_from_lam(lam, n); best = (np.inf, None)
    starts = []
    for C in seeds:
        X, Y = balanced(C); starts.append(np.concatenate([X.real.ravel(), X.imag.ravel(), Y.real.ravel(), Y.imag.ravel()]))
    starts += [rng.standard_normal(4*2*3**n) for _ in range(restarts)]
    for x0 in starts:
        x0 = x0 + 1e-3*rng.standard_normal(x0.size)
        r = minimize(fobj, x0, args=(n, JJ, b), jac=True, method='L-BFGS-B', options=dict(maxiter=2000))
        if r.fun < best[0]: best = (r.fun, r.x)
    D = 3**n; z = best[1].reshape(4, D, 2); C = (z[0]+1j*z[1])@(z[2]+1j*z[3]).conj().T
    return best[0], C
if __name__ == "__main__":
    n = int(sys.argv[1]); rng = np.random.default_rng(11)
    seeds = list(families(n).values())
    ell = np.array([(7/3)**k - 1/3 for k in range(n+1)])
    print("sharp functional l (on G):", np.round(ell, 4))
    # directions around l in the hyperplane sum G = 1 (directions modulo adding multiples of (1,..,1))
    out = []
    K = 24 if n == 2 else 40
    for i in range(K):
        if n == 2:
            th = 2*np.pi*i/K; lam = np.array([0, np.cos(th), np.sin(th)])
        else:
            v = rng.standard_normal(n); v /= np.linalg.norm(v); lam = np.concatenate([[0], v])
        val, C = support(lam, n, seeds, 3, rng)
        G = Gvec(C, n); sv = np.linalg.svd(C, compute_uv=False)
        out.append((lam, val, G))
        print(f"lam={np.round(lam,3)}  min={val:+.5f}  G*={np.round(G,4)}  l(G*)={ell@G:+.4f}  sv ratio={sv[1]/sv[0]:.3f}", flush=True)
    np.save(f"hull_n{n}.npy", np.array([np.concatenate([o[0], [o[1]], o[2]]) for o in out]))
