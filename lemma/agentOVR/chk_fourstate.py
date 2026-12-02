"""Checks for PROOF.md Proposition 5 (orthogonal-site class O1 <-> four-state inequality) and Remark 5.2 (pairing).
 [F1] on O1 frames u_k = |k> phi_k, v_k = |k> chi_k:  A_{00,00} = e00, A_{11,11} = e11, A_{01,10} = -t <p|G|q>, B_t = B(fourstate)
 [F2] AH_tw excess = (O1 gap)/t  (exact equivalence)
 [F3] Lemma R (agentSLT) on the (p,q) pairs: kappa e01 >= R_p, kappa e10 >= R_q
 [F4] algebra: O1p-gap <= t * S-gap, so S implies O1p   (t|<p|G|q>| <= t|<p|q>| + t sqrt(e01 e10))
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
import ovr, twb, fourstate
rng = np.random.default_rng(9)
t = 2 / 3
w = dict(F1=0, F2=0, F3=1e9, F4=-1e9)
for m, d in [(2, 2), (3, 2), (4, 2), (2, 3)]:
    n = m + 1; Dr = d ** m
    for trial in range(10):
        eps = [0.05, 0.2, 0.5, 1.0, 5.0][trial % 5]
        base = np.zeros(Dr, complex); base[0] = 1
        ph = [base + eps * (rng.standard_normal(Dr) + 1j * rng.standard_normal(Dr)) for _ in range(4)]
        ph = [x / np.linalg.norm(x) for x in ph]
        e = np.eye(d)
        fr = (np.kron(e[0], ph[0]), np.kron(e[1], ph[1]), np.kron(e[0], ph[2]), np.kron(e[1], ph[3]))
        Q, sU, sV = ovr.law_np(*fr, n, d); A = ovr.Aop(Q, n, t)
        q = fourstate.quantities([torch.tensor(x).reshape((d,) * m) for x in ph], m, d, t)
        ex = -ovr.gval(A) / (2 * t) - ovr.Bt(sU, sV, n, t)
        Bf = q['B'].item(); Zf = q['Z'].item()
        w['F1'] = max(w['F1'], abs(Bf - ovr.Bt(sU, sV, n, t)), abs(A[1, 2] + t * Zf))
        # A is an X-state: g(A) = min(0, ...) consistent; compare excess only where AH is 'active' (g<0)
        o1 = q['O1'].item()
        if ovr.gval(A) < -1e-9:
            w['F2'] = max(w['F2'], abs(ex - o1 / t))
        w['F3'] = min(w['F3'], q['LRp'].item(), q['LRq'].item())
        w['F4'] = max(w['F4'], q['O1p'].item() - t * q['S'].item())
print(f'[F1] max |B_t(frame) - B(fourstate)|, |A_01,10 + t<p|G|q>| = {w["F1"]:.1e}')
print(f'[F2] max |AH_tw excess - (O1 gap)/t| (frames with g(A)<0)    = {w["F2"]:.1e}')
print(f'[F3] min (kappa e_pq - R_pq) (agentSLT Lemma R on the cross pairs) = {w["F3"]:+.1e}  (>= 0)')
print(f'[F4] max (O1p gap - t * S gap)                                  = {w["F4"]:+.1e}  (<= 0, so S => O1p)')

# [F5] half-spectator frames (phi0 = phi1 = phi): a = q, b = p, so the pairing obstruction disappears and
#      O1-gap <= t * S1-gap  (S1: |<chi0|chi1>| <= B_nu + kappa sqrt(e(phi,chi0) e(phi,chi1)))
w5 = -1e9
for m, d in [(2, 2), (3, 2), (4, 2), (2, 3)]:
    Dr = d ** m
    for trial in range(10):
        eps = [0.05, 0.2, 0.5, 1.0, 5.0][trial % 5]
        base = np.zeros(Dr, complex); base[0] = 1
        ph = [base + eps * (rng.standard_normal(Dr) + 1j * rng.standard_normal(Dr)) for _ in range(3)]
        ph = [x / np.linalg.norm(x) for x in ph]
        q = fourstate.quantities([torch.tensor(x).reshape((d,) * m) for x in (ph[0], ph[0], ph[1], ph[2])], m, d, t)
        w5 = max(w5, q['O1'].item() - t * q['S1'].item())
print(f'[F5] half-spectator: max (O1 gap - t * S1 gap) = {w5:+.1e}  (<= 0, so S1 => AH_tw on half-spectator frames)')

# [F6] the purity reduction S3 / S30 (S1 with kappa e_k replaced by agentSLT's lower bound 1 - B_k) is REFUTED:
x = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cx_S30_m4.npy'))
m, d = 4, 2
ph = fourstate.unpack(torch.tensor(x), m, d)
zero = torch.zeros((d,) * m, dtype=torch.complex128); zero.view(-1)[0] = 1
ph[0] = zero; ph[1] = zero
q = fourstate.quantities(ph, m, d, t)
print(f'[F6] counterexample (m=4, phi = |0000>, chi0, chi1 in cx_S30_m4.npy): S30 gap {q["S30"].item():+.4f}, S3 gap {q["S3"].item():+.4f}'
      f' (> 0: REFUTED);  S1 gap {q["S1"].item():+.4f}, O1 gap {q["O1"].item():+.4f} (< 0: AH holds)')
