"""Per-pattern quantities: Q_T = (U(x)V)^+ Pi_T (U(x)V) (4x4 PSD), sum_S t^{|S|-1} P_S = sum_T w_t(|T|) Q_T,
w_t(k) = ((1+2t)^k - 1)/t.  Report g(Q_T) on families and random frames; ratio g(Q_T)/(D^T_U D^T_V) for odd T."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, twb
from fams import families
n = int(sys.argv[1]); t = 2 / 3
def Qs(U, V):
    P, DU, DV = twb.fast(U, V, n)
    # Pi_T = prod_{j in T} (1-F_j)/2 prod_{j notin T} (1+F_j)/2 ; P_S = <L_S>, L_S = prod_{j in S}(1-F_j) = 2^{|S|} sum_{T>=S} Pi_T
    # Moebius: Pi_T expectation q_T = sum_{S >= T} (-1)^{|S|-|T|} 2^{-|S|} P_S
    Q = {T: sum((-1) ** (len(S) - len(T)) * 2.0 ** (-len(S)) * P[S] for S in twb.subsets(n) if set(T) <= set(S)) for T in twb.subsets(n)}
    return P, Q, DU, DV
rng = np.random.default_rng(0)
U, V = twb.frame_np(*(rng.standard_normal((4, 2 ** n)) + 1j * rng.standard_normal((4, 2 ** n))), n, 2)
P, Q, DU, DV = Qs(U, V)
tot = sum(t ** (len(S) - 1) * P[S] for S in twb.nonempty(n)); tot2 = sum(((1 + 2 * t) ** len(T) - 1) / t * Q[T] for T in Q)
print('identity sum_S t^{|S|-1}P_S = sum_T w(|T|) Q_T: err', (tot - tot2).abs().max().item())
worst_odd = {}; worst_even = {}
cases = list(families(n).items()) + [('rand%d' % i, tuple(rng.standard_normal((4, 2 ** n)) + 1j * rng.standard_normal((4, 2 ** n)))) for i in range(30)]
for nm, f in cases:
    U, V = twb.frame_np(*f, n, 2); P, Q, DU, DV = Qs(U, V)
    for T in Q:
        if not T: continue
        g = twb.gval(Q[T]); k = len(T)
        if k % 2:
            dd = np.sqrt(max(DU[T].item(), 0) * max(DV[T].item(), 0))
            if dd > 1e-6:
                r = g / dd
                if r < worst_odd.get(k, (9,))[0]: worst_odd[k] = (r, nm, T)
        else:
            if g < worst_even.get(k, (9,))[0]: worst_even[k] = (g, nm, T)
print('odd T: min g(Q_T)/(D^T_U D^T_V) by |T|:', {k: (round(v[0], 4), v[1]) for k, v in worst_odd.items()})
print('even T: min g(Q_T) by |T|:', {k: (round(v[0], 4), v[1]) for k, v in worst_even.items()})
print('needed for per-pattern AH_tw: odd ratio >= -t^{k-1}/w(k) * ... =', {k: round(-2 * t ** (k - 1) / (((1 + 2*t) ** k - 1) / t), 4) for k in range(1, n + 1, 2)}, ' even >= 0')
print('pattern-route slack  sum_T w(|T|) g(Q_T) + 2 B_tw  (>= 0 needed):')
for nm, f in list(families(n).items())[:12]:
    U, V = twb.frame_np(*f, n, 2); P, Q, DU, DV = Qs(U, V)
    val = sum(((1 + 2 * t) ** len(T) - 1) / t * twb.gval(Q[T]) for T in Q if T)
    B = sum(t ** (len(K) - 1) * np.sqrt(max(DU[K].item(), 0) * max(DV[K].item(), 0)) for K in DU)
    Fs = sum(t ** (len(S) - 1) * twb.gval(P[S]) for S in twb.nonempty(n))
    print(f'  {nm:12s} pattern route {val + 2*B:+.4f}   true CGSL slack {Fs + 2*B:+.4f}')
