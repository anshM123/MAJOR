"""Adversarial search for (P3*):  sup_n [h(n)/(1-p(n)) + V2(n)]  >=  sum_c h(e_c)   (Tr sigma = 1).
Outer: Adam on Psi (2,3,r) with Danskin gradient at the inner maximiser n*; inner: multistart L-BFGS over n.
Objective minimised: g = (supP3 - sumC2)/T.   usage: adv_p3.py r starts iters seed [mode]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
r, S, IT, seed = map(int, sys.argv[1:5]); mode = sys.argv[5] if len(sys.argv) > 5 else 'gen'
rng = np.random.default_rng(seed)
def lhsT(Mt): return sum(CnT(Mt, torch.eye(3, dtype=torch.complex128)[c])**2 for c in range(3))
def inner(Pt, nwarm, k=6):
    Mt = MmatsT(Pt); best = (-1, None)
    def f(x):
        p = torch.tensor(x, requires_grad=True); v = -P3(Pt, Mt, torch.complex(p[:3], p[3:])); v.backward()
        return v.item(), np.nan_to_num(p.grad.numpy().copy())
    xs = ([nwarm] if nwarm is not None else []) + [rng.standard_normal(6) for _ in range(k)]
    for x0 in xs:
        o = minimize(f, x0, jac=True, method='L-BFGS-B')
        if -o.fun > best[0]: best = (-o.fun, o.x)
    return best
def gval(x, n):
    p = torch.tensor(x, requires_grad=True); P = torch.complex(p[:6*r], p[6*r:]).reshape(2, 3, r)
    P = P/torch.sqrt(torch.sum(torch.abs(P)**2)); Mt = MmatsT(P)
    nn = torch.tensor(n[:3]+1j*n[3:]); T = 4*torch.real(torch.linalg.det(torch.einsum('lac,mac->lm', P, P.conj())))
    g = (P3(P, Mt, nn) - lhsT(Mt))/T; g.backward(); return g.item(), p.grad.numpy().copy(), P.detach().numpy()
best_all = (9, None)
for s in range(S):
    if mode == 'nearF':   # near the Prop-2 equality family: B-support close to a 2-dim F
        P = rand_psi(r, rng); F = np.linalg.qr(rng.standard_normal((3, 3)) + 1j*rng.standard_normal((3, 3)))[0]
        coef = np.einsum('ba,lbc->lac', F.conj(), P); coef[:, 2, :] *= 0.05; P = np.einsum('ab,lbc->lac', F, coef)
    else:
        P = rand_psi(r, rng)
        if rng.random() < .5: P[:, :, 1:] *= rng.uniform(.05, .5)
    x = np.concatenate([P.real.ravel(), P.imag.ravel()]); m = np.zeros_like(x); v = np.zeros_like(x); lr = 3e-3; nw = None
    for it in range(IT):
        Pn = x[:6*r] + 1j*x[6*r:]; Pn = Pn.reshape(2, 3, r); Pn = Pn/np.linalg.norm(Pn)
        val, nx = inner(torch.tensor(Pn), nw, k=4 if it % 10 else 12); nw = nx
        g, gr, Pc = gval(x, nx)
        if g < best_all[0]: best_all = (g, Pc.copy()); np.save(f'advp3_r{r}_{mode}_{seed}.npy', Pc)
        m = .9*m + .1*gr; v = .999*v + .001*gr**2; x = x - lr*m/(np.sqrt(v/(1-.999**(it+1))) + 1e-12)/(1-.9**(it+1))
        if it % 50 == 0 or it == IT-1:
            print(f's{s} it{it} g {g:+.3e}  supP3 {val:.6f} sumC2 {lhs(Pc):.6f}  Cpl {[round(conc(Pc,p),4) for p in PL]}', flush=True)
print('best g', best_all[0])
