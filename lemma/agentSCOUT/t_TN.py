"""TN in sector language (balanced gauge): sum_T (tau^|T|-1) w_S(T) >= sum_T (tau^|T| - tau) w_A(T),
tau=(1+t)/(1-t).  Equivalent to q_t >= (1-t)^{n-1}(||C||^2 - t||C||_1^2).  Also the s-independent
tail dominance  sum_{|T|>=k} w_A <= sum_{|T|>=k} w_S  (k>=2)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from fams import *
for n in (2,3,4):
    print(f"=== n={n}")
    for name, C in families(n).items():
        X, Y = balanced(C); wS, wA = sector_weights(X, Y, n); N2 = np.vdot(C,C).real
        out = []
        for t in (0.4, 0.5):
            tau = (1+t)/(1-t)
            sl = sum((tau**len(T)-1)*wS[T] for T in wS) - sum((tau**len(T)-tau)*wA[T] for T in wA)
            # cross-check with direct formula
            nuc = np.linalg.svd(C, compute_uv=False).sum()
            direct = (q_direct(C,n,t) - (1-t)**(n-1)*(N2 - t*nuc**2))/(1-t)**n
            assert abs(sl-direct) < 1e-8*max(1,abs(sl)), (sl, direct)
            out.append(sl/N2)
        Ak = np.zeros(n+1); Sk = np.zeros(n+1)
        for T in wS: Sk[len(T)] += wS[T]; Ak[len(T)] += wA[T]
        tails = [ (Sk[k:].sum()-Ak[k:].sum())/N2 for k in range(2, n+1)]
        print(f"{name:28s} R/mu={ratio(C,n):7.3f}  TN slack t=.4: {out[0]:+.4f}  t=.5: {out[1]:+.4f}   tail(S-A,k>=2): {np.round(tails,3)}")
