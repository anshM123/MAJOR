"""structured-seed adversarial search for S4', AQ and (O1) at m = 2, 3 (d = 2). usage: structured.py m t stat"""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from opt import *
m, t, stat = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
D = 2**m; rng = np.random.default_rng(7)
S = {'0': ket('0'*m), '1': ket('1'*m), 'W': wst(m), 'G': ghz(m), 'G-': ghz(m, -1),
     'B': kron(BELL, *([ket('0'*(m-2))] if m > 2 else [])), 'p': kron(*[unit([np.cos(0.6), np.sin(0.6)])]*m), 'e1': ket('0'*(m-1)+'1')}
names = list(S); best = (-9, None)
for combo in itertools.product(names, repeat=4):
    if rng.random() > 0.08: continue
    vs = [unit(S[c] + 0.05*randstate(D, rng)) for c in combo]
    P = torch.tensor(np.stack([np.stack([v.real, v.imag]) for v in vs]))
    b = run(m, 2, t, 1, 'free', stat, seed=1, init=P, iters=150)
    if b[0] > best[0]: best = (b[0], combo, b[1])
print(f"m={m} t={t:.4f} stat={stat} structured best={best[0]:.3e} from seed {best[1]}")
