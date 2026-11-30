"""TB_M minimisation over rank-<=r C whose range/co-range vectors have tensor rank <= R:
   u_a = sum_alpha (x)_i x^{a,alpha}_i ,  v_a = sum_beta (x)_i y^{a,beta}_i ,  C = sum_a u_a v_a^dag  (rank <= r).
C = sum_p (x)_i X^p_i with X^p_i = x y^dag, and
   E[w^K] = sum_{p,q} prod_i [ <X^q_i,X^p_i> + (w-1)/3 Tr X^p_i conj(Tr X^q_i) ] / ||C||^2 ,
so any n is cheap.  Optional: 'sym' ties all sites (translation invariant).
usage: python sop.py n sig M r R starts [sym] [seed]"""
import torch, numpy as np, sys
torch.set_default_dtype(torch.float64)

def law_poly(Xs, deg):
    """Xs: (P, n, 3, 3) complex. returns coefficients c_0..c_deg of E[w^K] (unnormalised) and norm^2."""
    G = torch.einsum('pnab,qnab->pqn', Xs, Xs.conj())          # <X^q_i, X^p_i> (conj on q)
    tr = torch.einsum('pnaa->pn', Xs)
    T = tr[:, None, :]*tr[None, :, :].conj()/3.0                # (P,P,n)
    A = G - T; Bc = T                                            # factor A + w B
    P, _, n = G.shape
    coef = torch.zeros(P, P, deg+1, dtype=G.dtype); coef[..., 0] = 1
    nrm = torch.ones(P, P, dtype=G.dtype)
    for i in range(n):
        new = coef*A[..., i, None]
        new[..., 1:] = new[..., 1:] + coef[..., :-1]*Bc[..., i, None]
        coef = new; nrm = nrm*G[..., i]
    return coef.sum((0, 1)).real, nrm.sum().real

def make_X(params, n, r, R, sym):
    z = torch.complex(params[..., 0], params[..., 1])     # (2, r, R, ns, 3)
    if sym: z = z.expand(2, r, R, n, 3)
    x = z[0]; y = z[1]
    # X^{a,alpha,beta}_i = x^{a alpha}_i y^{a beta}_i^dag
    X = torch.einsum('aKic,aLid->aKLicd', x, y.conj())
    return X.reshape(r*R*R, n, 3, 3)

if __name__ == "__main__":
    n = int(sys.argv[1]); sig = float(sys.argv[2]); M = int(sys.argv[3]); r = int(sys.argv[4]); R = int(sys.argv[5]); starts = int(sys.argv[6])
    sym = len(sys.argv) > 7 and sys.argv[7] == 'sym'; seed = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    torch.manual_seed(seed + 7*n + 13*R + r)
    ns = 1 if sym else n
    # g(k) = (-sig)^k for k<=M: E[g(K)] = sum_{k<=M} (-sig)^k [w^k] E[w^K]
    gk = torch.tensor([(-sig)**k for k in range(M+1)])
    best = 9
    for st in range(starts):
        p = (0.5*torch.randn(2, r, R, ns, 3, 2)).requires_grad_(True)
        opt = torch.optim.LBFGS([p], lr=1, max_iter=3000, tolerance_grad=1e-12, tolerance_change=1e-16, history_size=50, line_search_fn='strong_wolfe')
        def closure():
            opt.zero_grad(); c, nr = law_poly(make_X(p, n, r, R, sym), M); f = (gk*c).sum()/nr; f.backward(); return f
        for _ in range(4): opt.step(closure)
        with torch.no_grad():
            c, nr = law_poly(make_X(p, n, r, R, sym), n); P = (c/nr).numpy()
            f = float((gk*torch.tensor(P[:M+1])).sum()); rf = float(((-sig)**np.arange(n+1)*P).sum())
        best = min(best, f)
        print("n=%d sig=%.3f M=%d r=%d R=%d sym=%s TB=%.8f r_full=%.8f P0..4=%s" % (n, sig, M, r, R, sym, f, rf, np.round(P[:5], 4)), flush=True)
    print("BEST n=%d sig=%.3f r=%d R=%d sym=%s : %.8f" % (n, sig, r, R, sym, best), flush=True)
