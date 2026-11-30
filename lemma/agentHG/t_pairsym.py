"""for the 'genuine' middle points: is some pair-flattening support (numerical rank 6) a local-unitary image of Sym^2,
i.e. a (near-)removable symmetric pair? report min_V ||(1-F)(I(x)V) P_S|| over pairs and sides (rank-6 support)."""
import sys, itertools, torch; sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *; from load_pts import middle_and_mins
torch.set_num_threads(1)
cl = {(r[0], round(r[2], 6)): r for r in torch.load('t_classify.pt', weights_only=False)}
F = torch.zeros(9, 9, dtype=CD)
for i in range(3):
    for j in range(3): F[3 * i + j, 3 * j + i] = 1
for lab, n, C in middle_and_mins():
    if n > 5 or lab.startswith('MIN'): continue
    B0 = frame_of(C); m = lmin(Gmat(B0, n)).item()
    r = cl[(lab, round(m, 6))]
    if r[-1] <= 1e-3: continue
    best = (9, None)
    for side, M in (('range', C), ('corange', C.conj().T)):
        B = frame_of(M); T = B.T.reshape([2] + [3] * n)
        for (i, j) in itertools.combinations(range(n), 2):
            rest = [k for k in range(n) if k not in (i, j)]
            Mf = T.permute([1 + i, 1 + j, 0] + [1 + k for k in rest]).reshape(9, -1)
            U, S, _ = torch.linalg.svd(Mf); P = U[:, :6] @ U[:, :6].conj().T; tail = (S[6:] ** 2).sum().item() / 2
            H = (0.1 * rnd((3, 3), torch.Generator().manual_seed(i * 7 + j))).requires_grad_()
            opt = torch.optim.Adam([H], lr=0.05)
            for it in range(300):
                V = unitary(H); K = torch.kron(torch.eye(3, dtype=CD), V)
                loss = torch.linalg.matrix_norm((torch.eye(9, dtype=CD) - F) @ K @ P @ K.conj().T) ** 2
                opt.zero_grad(); loss.backward(); opt.step()
            if loss.item() < best[0]: best = (loss.item(), (side, i, j, tail))
    print(f"{lab[4:50]:46s} n={n} m={m:.4f} best pair {best[1]}: min_V ||(1-F)(I x V)P_6||_F^2 = {best[0]:.2e}", flush=True)
