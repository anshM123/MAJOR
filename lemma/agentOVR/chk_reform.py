"""Step 0: verify the reformulation against agentTWB code.
 (a) POVM: sum_T Q_T = I, Q_T >= 0;  (b) sum_T (-1)^|T| Q_T = compressed global swap = (O (x) O^dag) SWAP,  O_{kl} = <u_k|v_l>;
 (c) sum_{T contains j} Q_T = compressed P^a_j = P_{j}/2 ;  (d) sum_{S != 0} t^{|S|} P_S = sum_T (lam^{|T|}-1) Q_T;
 (e) AH excess -g(A)/(2t) - B_t equals twb.excess(form='AH');  (f) sigma^U law: sum_K sigma^U_K = 1, sigma^U_K = (D^K_U)^2 (twb.fast).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
import ovr, twb
rng = np.random.default_rng(0)
t = 2 / 3
SW = np.zeros((4, 4));
for k in range(2):
    for l in range(2): SW[2 * l + k, 2 * k + l] = 1
worst = dict(a=0, b=0, c=0, d=0, e=0, f=0, psd=0)
cases = [(n, 2) for n in (3, 4, 5, 6)] + [(3, 3)]
for n, d in cases:
    frames = list(ovr.all_families(n, d).items()) + [('rand%d' % i, ovr.rand_frame(n, d, rng)) for i in range(3)]
    for nm, fr in frames:
        U, V = twb.frame_np(*fr, n, d)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        worst['a'] = max(worst['a'], np.abs(Q.sum(0) - np.eye(4)).max())
        worst['psd'] = min(worst['psd'], min(np.linalg.eigvalsh((q + q.conj().T) / 2).min() for q in Q))
        pc = ovr.popcount(n)
        u = [U[k].reshape(-1).numpy() for k in range(2)]; v = [V[k].reshape(-1).numpy() for k in range(2)]
        O = np.array([[np.vdot(u[k], v[l]) for l in range(2)] for k in range(2)])
        Fc = np.kron(O, O.conj().T) @ SW
        worst['b'] = max(worst['b'], np.abs((((-1.0) ** pc)[:, None, None] * Q).sum(0) - Fc).max())
        P, DU, DV = twb.fast(U, V, n)
        for j in range(n):
            s = sum(Q[T] for T in range(1 << n) if T >> j & 1)
            worst['c'] = max(worst['c'], np.abs(s - P[(j,)].numpy() / 2).max())
        A1 = sum(t ** len(S) * P[S].numpy() for S in twb.nonempty(n))
        A2 = ovr.Aop(Q, n, t)
        worst['d'] = max(worst['d'], np.abs(A1 - A2).max())
        e1 = twb.excess(U, V, n, t, 'AH').item(); e2 = ovr.ah_excess_np(Q, sU, sV, n, t)
        worst['e'] = max(worst['e'], abs(e1 - e2))
        df = abs(sU.sum() - 1) + abs(sV.sum() - 1)
        for K in DU:
            m = ovr.tup2mask(K); df += abs(sU[m] - DU[K].item()) + abs(sV[m] - DV[K].item())
        worst['f'] = max(worst['f'], df)
    print(f'n={n} d={d}: {len(frames)} frames done', flush=True)
for k, v in worst.items():
    print(f'[{k}] worst = {v:.2e}')
