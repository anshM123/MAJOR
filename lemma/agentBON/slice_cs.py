# Slice, rank 2, d general.  On the slice: ||C||^2 - S1 = 2^n sum_{kl} s_k s_l G_kl,
# G_kl = <x_k (x) y_l, Pi^- (x_l (x) y_k)>  (Pi^- = all-antisymmetric projector).
# SC-tn (S1 <= ||C||_1^2) <=> 2^n sum s_k s_l G_kl >= -2 s1 s2.
# Cauchy-Schwarz/AM-GM route: suffices  Rel := 2^n(s1^2 G11 + s2^2 G22 - 2 s1 s2 |G12|) + 2 s1 s2 >= 0.
# We minimise Rel and also the exact quantity E := ||C||^2 - S1 + 2 s1 s2 over slice rank-2 C (penalty).
import sys, itertools, torch, numpy as np
torch.set_default_dtype(torch.float64)
n, d, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
mode = sys.argv[5]  # 'rel' or 'exact'
D = d**n; g = torch.Generator().manual_seed(seed)
subsets = [J for k in range(n+1) for J in itertools.combinations(range(n), k)]
def ptr_norm2(C, J):  # ||Tr_J C||^2
    T = C.reshape([d]*(2*n))
    for j in sorted(J, reverse=True):
        m = T.dim()//2; T = torch.diagonal(T, dim1=j, dim2=j+m).sum(-1)
    return (T.abs()**2).sum()
def pair(u, v, w, z, J):  # <u (x) v, F_J (w (x) z)>  = Tr(M1 M2)
    k = len(J); rest = [a for a in range(n) if a not in J]
    def mat(a): return a.reshape([d]*n).permute(list(J)+rest).reshape(d**k, -1)
    M1 = mat(u).conj() @ mat(w).T          # [a_J, b_J] = sum_c ubar[a,c] w[b,c]
    M2 = mat(v).conj() @ mat(z).T          # [b_J, a_J] = sum_e vbar[b,e] z[a,e]
    return torch.trace(M1 @ M2)
def Gkl(x, y, k, l):
    return sum((-1)**len(J) * pair(x[:,k], y[:,l], x[:,l], y[:,k], J) for J in subsets) / 2**n
def f(p, lam):
    x = torch.linalg.qr(torch.complex(p[0], p[1]))[0]; y = torch.linalg.qr(torch.complex(p[2], p[3]))[0]
    th = p[4][0]; s = torch.stack([torch.cos(th).abs(), torch.sin(th).abs()])
    C = s[0]*torch.outer(x[:,0], y[:,0].conj()) + s[1]*torch.outer(x[:,1], y[:,1].conj())
    pen = sum(ptr_norm2(C, J) for J in itertools.combinations(range(n), 2))
    if mode == 'rel':
        G11, G22, G12 = Gkl(x,y,0,0).real, Gkl(x,y,1,1).real, Gkl(x,y,0,1).abs()
        val = 2**n*(s[0]**2*G11 + s[1]**2*G22 - 2*s[0]*s[1]*G12) + 2*s[0]*s[1]
    else:
        S1 = sum(ptr_norm2(C, (i,)) for i in range(n)); val = 1 - S1 + 2*s[0]*s[1]
    return val + lam*pen, val, pen
best = 1e9
for st in range(starts):
    p = [torch.randn(D, 2, generator=g).requires_grad_() for _ in range(4)] + [torch.rand(1, generator=g).mul(1.5).requires_grad_()]
    for lam in (10., 100., 1000., 1e4):
        opt = torch.optim.LBFGS(p, max_iter=400, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-14)
        def closure():
            opt.zero_grad(); L = f(p, lam)[0]; L.backward(); return L
        opt.step(closure)
    L, val, pen = f(p, 1e4)
    print(f"start {st}: {mode} min = {val.item():.6f}  slice-penalty {pen.item():.2e}", flush=True)
    if pen.item() < 1e-8: best = min(best, val.item())
print(f"SLICE n={n} d={d} mode={mode}: min over feasible = {best:.6f}")
# (debug) independent numpy check of the last point
A_ = torch.linalg.qr(torch.complex(p[0], p[1]))[0].detach().numpy(); B_ = torch.linalg.qr(torch.complex(p[2], p[3]))[0].detach().numpy()
th_ = p[4][0].item(); s_ = np.abs(np.array([np.cos(th_), np.sin(th_)]))
Cn = sum(s_[k]*np.outer(A_[:,k], B_[:,k].conj()) for k in range(2))
def ptn(C, J):
    T = C.reshape([d]*(2*n)); idx = list(range(2*n))
    letters = 'abcdefghijklmnopqrstuvwxyz'; ins = [letters[i] for i in range(2*n)]
    for j in J: ins[j+n] = ins[j]
    out = ''.join(ins[i] for i in range(2*n) if (i%n) not in J or False)
    out = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(ins[n+i] for i in range(n) if i not in J)
    return np.linalg.norm(np.einsum(''.join(ins)+'->'+out, T))**2
print("numpy check: ||C||^2", np.linalg.norm(Cn)**2, " S1", sum(ptn(Cn,(i,)) for i in range(n)),
      " pairs", [round(ptn(Cn,J),8) for J in itertools.combinations(range(n),2)], " s", s_, " ||C||_1", np.linalg.svd(Cn, compute_uv=False)[:3])
