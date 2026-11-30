"""Full (unstructured) minimisation of E[g(K)] over rank-r C on (C^3)^{(x)n}, torch autograd.
t_J = ||Tr_J C||^2 = sum_ab Tr(N^v_ab N^u_ba) with Gram matrices on the smaller side of the cut J | J^c.
g(k) = (-sig)^k for k <= M, else 0 (TB_M);  M = -1 means G-type functional P0 - sig P1 (use M=1).
usage: python fulltb.py n sig M r starts [seed] [cut]   (cut>0: only J with |J|<=cut used => valid when g(k)=0 for k>cut? no:
we always use all J; a_k = Delta^k g(0)/3^k)"""
import torch, numpy as np, sys, itertools, math
torch.set_default_dtype(torch.float64)

def coeffs(g, n):
    return [sum((-1)**(k-j)*math.comb(k, j)*g[j] for j in range(k+1))/3**k for k in range(n+1)]

def all_t(U, V, n):
    """U, V: (r, 3,...,3) complex tensors. returns dict J -> t_J (unnormalised), t_empty = ||C||^2"""
    r = U.shape[0]; out = {}
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            Jc = [i for i in range(n) if i not in J]
            small = list(J) if k <= n-k else Jc       # Gram over the small side
            big = Jc if k <= n-k else list(J)
            perm = [0]+[1+i for i in small]+[1+i for i in big]
            A = U.permute(perm).reshape(r, 3**len(small), -1); B = V.permute(perm).reshape(r, 3**len(small), -1)
            if k <= n-k:
                # Tr_J C = sum_a A_a^T conj(B_a)  (big x big); norm^2 = sum_ab Tr[(conj(B_a) B_b^T)(conj(A_b) A_a^T)]
                Nv = torch.einsum('axk,byk->abxy', B.conj(), B)      # conj(B_a) B_b^T  (small x small)
                Nu = torch.einsum('axk,byk->abxy', A.conj(), A)      # conj(A_a) A_b^T
                t = torch.einsum('abxy,bayx->', Nv, Nu).real
            else:
                # Tr_J C with J = big side: operator on small side: sum_a A_a conj(B_a)^T contracted over big index
                X = torch.einsum('axk,ayk->xy', A, B.conj())         # (small x small)
                t = (X.abs()**2).sum()
            out[J] = t
    return out

def Eg(U, V, n, a):
    t = all_t(U, V, n); n2 = t[()]
    return sum(a[len(J)]*v for J, v in t.items())/n2, t

def law(t, n):
    n2 = float(t[()]); S = [sum(float(v) for J, v in t.items() if len(J) == k)/3**k/n2 for k in range(n+1)]
    return np.array([sum((-1)**(j-k)*math.comb(j, k)*S[j] for j in range(k, n+1)) for k in range(n+1)])

if __name__ == "__main__":
    n = int(sys.argv[1]); sig = float(sys.argv[2]); M = int(sys.argv[3]); r = int(sys.argv[4]); starts = int(sys.argv[5])
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    torch.manual_seed(seed+1000*n+10*M+r)
    g = [(-sig)**k if k <= M else 0.0 for k in range(n+1)]; a = coeffs(g, n)
    for st in range(starts):
        x = torch.randn(2, r, 3**n, 2).requires_grad_(True)
        opt = torch.optim.LBFGS([x], lr=1, max_iter=2500, tolerance_grad=1e-11, tolerance_change=1e-15, history_size=40, line_search_fn='strong_wolfe')
        def unpack():
            z = torch.complex(x[..., 0], x[..., 1]); return z[0].reshape([r]+[3]*n), z[1].reshape([r]+[3]*n)
        def closure():
            opt.zero_grad(); U, V = unpack(); f, _ = Eg(U, V, n, a); f.backward(); return f
        for _ in range(3): opt.step(closure)
        with torch.no_grad():
            U, V = unpack(); f, t = Eg(U, V, n, a); P = law(t, n)
            p = [float(t[(i,)]/t[()])/3 for i in range(n)]
        print("n=%d sig=%.3f M=%d r=%d val=%.8f r_full=%.8f P=%s p_i=%s" % (n, sig, M, r, float(f), float(((-sig)**np.arange(n+1)*P).sum()), np.round(P, 4), np.round(p, 3)), flush=True)
