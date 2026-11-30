"""(a): class margins. inf and sup over each proved class of c(P) = lambda_min(G_P), s = 2/5.
usage: python t_class.py n"""
import sys, math, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *
torch.set_num_threads(1)
n = int(sys.argv[1]); s = 0.4; N = 3 ** n


def frame(kind, P):
    if kind == 'prod2':
        return lowdin(torch.stack([kron_list(list(P[0])), kron_list(list(P[1]))], 1))
    if kind == 'sym':
        return lowdin(S @ P[0])
    if kind == 'qubit':   # local supports span{0,1}
        return lowdin(E @ P[0])
    if kind == 'pray':
        return lowdin(torch.stack([kron_list(list(P[0])), P[1]], 1))


S = sym_basis(n)
E = torch.zeros(N, 2 ** n, dtype=CD)
import itertools
for idx, bits in enumerate(itertools.product(range(2), repeat=n)):
    E[sum(b * 3 ** (n - 1 - i) for i, b in enumerate(bits)), idx] = 1
for kind in ['prod2', 'pray', 'sym', 'qubit']:
    for sign in (+1, -1):   # +1: minimise c (class inf), -1: maximise c (class sup)
        best = None
        for st in range(6):
            g = torch.Generator().manual_seed(100 * st + 1)
            if kind == 'prod2': P = [rnd((n, 3), g), rnd((n, 3), g)]
            elif kind == 'pray': P = [rnd((n, 3), g), rnd((N,), g)]
            elif kind == 'sym': P = [rnd((S.shape[1], 2), g)]
            else: P = [rnd((2 ** n, 2), g)]
            P = [p.requires_grad_() for p in P]
            opt = torch.optim.Adam(P, lr=0.03)
            for it in range(500):
                c = torch.linalg.eigvalsh(Gmat(frame(kind, P), n, s))[0]
                opt.zero_grad(); (sign * c).backward(); opt.step()
            c = torch.linalg.eigvalsh(Gmat(frame(kind, [p.detach() for p in P]), n, s))[0].item()
            if best is None or sign * c < sign * best: best = c
        print(f"n={n} class={kind:5s} {'inf' if sign > 0 else 'sup'} c = {best:.6f}   mu_n={0.2*0.6**(n-1):.6f} "
              f"(1-s)^n={0.6**n:.6f} (1-s/2)^n={0.8**n:.6f} (1-s/3)^n={(13/15)**n:.6f}", flush=True)
