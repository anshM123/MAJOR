import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t10.py')).read().split('def anti(')[0].replace("k = int(sys.argv[1])",""))
def mkPsi(p):
    Y = torch.complex(p[:4096], p[4096:]).reshape(8,8,8,8)   # Y[h1,h2,h1',h2']
    Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
    Psi = Y.permute(0,2,1,3).reshape(64,64)   # [(h1,h1'),(h2,h2')]
    return Psi / torch.linalg.matrix_norm(Psi, ord=2)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F_psi(mkPsi(p)); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(int(sys.argv[1]))
best = 9
for s in range(int(sys.argv[2])):
    r = minimize(fg, rng.standard_normal(8192), jac=True, method='L-BFGS-B', options={'maxiter':4000})
    print(f'start {s}: min F = {r.fun:.4e}', flush=True)
    if r.fun < best: best = r.fun; np.save('gen_best.npy', r.x)
