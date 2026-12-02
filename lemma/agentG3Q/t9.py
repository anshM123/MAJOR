import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t8.py')).read().split('def antisym')[0])
mode = sys.argv[1]
def mk(p):
    A = torch.complex(p[:64], p[64:]).reshape(8,8)
    if mode == 'sym': A = A + A.T
    if mode == 'rank1': A = torch.outer(torch.complex(p[:8],p[8:16]), torch.complex(p[16:24],p[24:32]))
    return A / torch.linalg.norm(A)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F_of(mk(p[:128]), mk(p[128:])); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(1)
for s in range(4):
    r = minimize(fg, rng.standard_normal(256), jac=True, method='L-BFGS-B', options={'maxiter':3000})
    print(mode, f'start {s}: min F = {r.fun:.4e}', flush=True)
