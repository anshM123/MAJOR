"""TB_M minimisation over permutation-SYMMETRIC rank-r C = sum_a u_a v_a^dag, u_a, v_a in Sym^n(C^3).
Tr_J C (|J|=j) = (1/(n)_j) sum_{|alpha|=j} (j!/alpha!) sum_a (a^alpha u_a)(a^alpha v_a)^dag  (Fock calculus),
so t_j = ||Tr_J C||^2/||C||^2 depends on j only.  usage: python symtb.py n sig M rank starts [seed]"""
import torch, numpy as np, sys, itertools, math
torch.set_default_dtype(torch.float64)

def basis(m):
    return [(a, b, m-a-b) for a in range(m, -1, -1) for b in range(m-a, -1, -1)]

def build(n):
    B = {m: basis(m) for m in range(n+1)}
    idx = {m: {N: i for i, N in enumerate(B[m])} for m in B}
    ann = {}
    for m in range(1, n+1):
        for c in range(3):
            A = torch.zeros(len(B[m-1]), len(B[m]), dtype=torch.complex128)
            for i, N in enumerate(B[m]):
                if N[c] > 0:
                    Nm = list(N); Nm[c] -= 1; A[idx[m-1][tuple(Nm)], i] = math.sqrt(N[c])
            ann[(m, c)] = A
    alphas = {j: basis(j) for j in range(n+1)}
    return B, ann, alphas

def tvec(U, V, n, ann, alphas):
    """U,V: (dim Sym^n, r) complex. returns tensor t_j, j=0..n (unnormalised)"""
    r = U.shape[1]
    X = {(0, 0, 0): (U, V)}
    ts = []
    for j in range(n+1):
        if j > 0:
            for al in alphas[j]:
                c = 0 if al[0] > 0 else (1 if al[1] > 0 else 2)
                pr = list(al); pr[c] -= 1; pu, pv = X[tuple(pr)]
                m = n - (j-1)
                X[al] = (ann[(m, c)] @ pu, ann[(m, c)] @ pv)
            for al in alphas[j-1]: X.pop(al, None)
        w = torch.tensor([math.factorial(j)/(math.factorial(a[0])*math.factorial(a[1])*math.factorial(a[2])) for a in alphas[j]])
        W = w.repeat_interleave(r).to(torch.complex128)
        Xs = torch.cat([X[al][0] for al in alphas[j]], 1); Ys = torch.cat([X[al][1] for al in alphas[j]], 1)
        Gx = Xs.conj().T @ Xs; Gy = Ys.conj().T @ Ys
        t = torch.einsum('i,j,ji,ij->', W, W, Gx, Gy).real / float(math.perm(n, j))**2
        ts.append(t)
    return torch.stack(ts)

def law(t, n):
    S = torch.stack([math.comb(n, k)*t[k]/t[0]/3.0**k for k in range(n+1)])
    P = torch.stack([sum((-1)**(j-k)*math.comb(j, k)*S[j] for j in range(k, n+1)) for k in range(n+1)])
    return P

if __name__ == "__main__":
    n = int(sys.argv[1]); sig = float(sys.argv[2]); M = int(sys.argv[3]); r = int(sys.argv[4]); starts = int(sys.argv[5])
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    B, ann, alphas = build(n); D = len(B[n]); torch.manual_seed(seed+100*n+r)
    g = torch.tensor([(-sig)**k if k <= M else 0.0 for k in range(n+1)])
    best = None
    for st in range(starts):
        x = torch.randn(4*D*r, requires_grad=True)
        opt = torch.optim.LBFGS([x], lr=1, max_iter=4000, tolerance_grad=1e-12, tolerance_change=1e-15, history_size=50, line_search_fn='strong_wolfe')
        def unpack(x):
            z = x.view(2, D, r, 2); return torch.complex(z[0, ..., 0], z[0, ..., 1]), torch.complex(z[1, ..., 0], z[1, ..., 1])
        def closure():
            opt.zero_grad(); U, V = unpack(x); P = law(tvec(U, V, n, ann, alphas), n); f = (g*P).sum(); f.backward(); return f
        for _ in range(3): opt.step(closure)
        with torch.no_grad():
            U, V = unpack(x); P = law(tvec(U, V, n, ann, alphas), n); f = float((g*P).sum())
            rfull = float(((-sig)**torch.arange(n+1)*P).sum())
        print("n=%d sig=%.3f M=%d rank=%d TB=%.7f r=%.7f P0..4=%s" % (n, sig, M, r, f, rfull, np.round(P[:5].numpy(), 4)), flush=True)
