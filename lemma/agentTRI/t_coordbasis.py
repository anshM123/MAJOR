"""Is the coordinate basis measurement itself enough?  Compare sum_c h(e_c) with Var(coordinate basis) and
Var(eigenbasis of rho_B)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(5); bad = [0, 0]; tot = 0; worst = [9, 9]
for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy'] + [None]*300:
    if f: P = normP(np.load(f))
    else:
        r = int(rng.integers(3, 6)); P = rand_psi(r, rng)
        if rng.random() < .5: P[:, :, 1:] *= rng.uniform(0.02, 0.5)
        P = normP(P)
    Pt = torch.tensor(P); L = lhs(P)
    vc = VKT(Pt, torch.eye(3, dtype=torch.complex128)).item()
    rB = np.einsum('lac,lbc->ab', P, P.conj()); w, U = np.linalg.eigh(rB)
    ve = VKT(Pt, torch.tensor(U.T.conj())).item()
    tot += 1; bad[0] += vc < L; bad[1] += ve < L; worst[0] = min(worst[0], vc - L); worst[1] = min(worst[1], ve - L)
    if f: print(os.path.basename(f), f'sumC2 {L:.6f} Vcoord {vc:.6f} VeigB {ve:.6f}')
print('violations coord, eigB:', bad, 'of', tot, ' worst margins', worst)
