"""Candidate (a): sector domination.
(a-up)  brief form: w_A(T) <= sum_{T' >= T} (7/3)^{|T'|-|T|} w_S(T')   (balanced gauge)
(a-down) Hall/flow form: for every down-set D, sum_{T in D} c_T g(T) >= 0, g = w_S - w_A (gauge invariant)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from fams import *
from downsets import all_downsets
for n in (2,3,4):
    DS = all_downsets(n)
    print(f"=== n={n}: {len(DS)} down-sets")
    for name, C in families(n).items():
        N2 = np.vdot(C,C).real
        X, Y = balanced(C); wS, wA = sector_weights(X, Y, n)
        up = min(sum((7/3)**(len(T2)-len(T))*wS[T2] for T2 in wS if T2 >= T) - wA[T] for T in wA)/N2
        g = g_from_trnorms(trnorms(C, n), n)
        csh = lambda T: (7/3)**len(T)-1/3
        c0 = lambda T: (7/3)**len(T)
        vals_sh = [sum(csh(T)*g[T] for T in D) for D in DS]
        vals_0 = [sum(c0(T)*g[T] for T in D) for D in DS]
        i = int(np.argmin(vals_sh)); j = int(np.argmin(vals_0))
        full = (ratio(C,n)-1)*mu(n)/0.6**n   # = sum_all csh g / ||C||^2
        lev1 = sum(csh(T)*g[T] for T in g if len(T)<=1)/N2
        print(f"{name:28s} R/mu={ratio(C,n):8.4f} | a-up min={up:+.4f} | down-set min(sharp)={vals_sh[i]/N2:+.4f} "
              f"[D={sorted(map(sorted,DS[i]))}] full={full:+.4f} lev<=1={lev1:+.4f} | min(q>=0 version)={vals_0[j]/N2:+.4f}")
