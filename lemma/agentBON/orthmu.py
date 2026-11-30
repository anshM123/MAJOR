# sup over orthonormal u, v of 2^n <u (x) v, Pi^- (u (x) v)> = <v, Phi^{(x)n}(uu*) v>,  Phi(X)=Tr(X)I - X.
import sys, itertools, torch
torch.set_default_dtype(torch.float64)
n, d, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = d**n; g = torch.Generator().manual_seed(seed)
subsets = [J for k in range(n+1) for J in itertools.combinations(range(n), k)]
def ov(u, v, J):  # Tr rho^u_J rho^v_J
    k = len(J); rest = [a for a in range(n) if a not in J]
    def mat(a): return a.reshape([d]*n).permute(list(J)+rest).reshape(d**k, -1)
    U = mat(u); V = mat(v); return torch.trace((U @ U.conj().T) @ (V @ V.conj().T)).real
def val(p):
    u = torch.complex(p[0], p[1]); u = u/torch.linalg.norm(u)
    v = torch.complex(p[2], p[3]); v = v - torch.vdot(u, v)*u; v = v/torch.linalg.norm(v)
    return sum((-1)**len(J)*ov(u, v, J) for J in subsets)
best = -1
for s in range(starts):
    p = [torch.randn(D, generator=g).requires_grad_() for _ in range(4)]
    opt = torch.optim.LBFGS(p, max_iter=1000, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); L = -val(p); L.backward(); return L
    opt.step(cl); r = val(p).item(); best = max(best, r); print(f"start {s}: {r:.8f}", flush=True)
print(f"ORTH n={n} d={d}: sup 2^n mu_all over orthonormal u,v = {best:.8f}")
