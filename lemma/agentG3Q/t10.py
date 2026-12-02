import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t8.py')).read().split('def antisym')[0])
k = int(sys.argv[1])
def F_psi(Psi):
    tot = 0
    for S in SUBS:
        tau = BSt[S].T @ Psi @ BSt[S]; s = torch.linalg.svdvals(tau)
        tot = tot + 2**len(S)*(s.sum() - 2*s[0])
    return tot
def anti(p):
    A = torch.complex(p[:64], p[64:]).reshape(8,8); return A - A.T
def mkPsi(p):
    Psi = sum(torch.kron(anti(p[256*i:256*i+128]), anti(p[256*i+128:256*i+256])) for i in range(k))
    return Psi / torch.linalg.matrix_norm(Psi, ord=2)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F_psi(mkPsi(p)); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(2)
for s in range(4):
    r = minimize(fg, rng.standard_normal(256*k), jac=True, method='L-BFGS-B', options={'maxiter':3000})
    print(f'k={k} start {s}: min F = {r.fun:.4e}', flush=True)
