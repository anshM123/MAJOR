"""Inclusive (shadow) basis: q/r^n = sum_U (4/3)^|U| a_U,  a_U = 2^{-|U|} sum_{J<=U} (-1)^|J| ||Tr_J C||^2.
(I1) negative-part bound: sum_{U != {}} (4/3)^|U| min(a_U,0) >= -(2/3)||C||^2   (sharp; implies target)
(I0) same with -||C||^2 (implies q >= 0).  Also report GHZ_n exclusive-basis cancellation."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from fams import *
def shadows(C, n):
    h = trnorms(C, n)
    return {U: sum((-1)**len(J)*h[J] for J in h if J <= U)/2**len(U) for U in h}
for n in (2, 3, 4):
    print(f"=== n={n}")
    for name, C in families(n).items():
        a = shadows(C, n); N2 = np.vdot(C, C).real
        neg = sum((4/3)**len(U)*min(a[U], 0) for U in a if U)/N2
        pos = sum((4/3)**len(U)*max(a[U], 0) for U in a if U)/N2
        print(f"{name:28s} R/mu={ratio(C,n):7.3f}  neg part={neg:+.4f} (need >= -0.6667)  pos part={pos:+.4f}   #neg shadows={sum(1 for U in a if U and a[U]<-1e-12)}")
print("GHZ_n exclusive-sector masses (projector normalisation):  sum_T c_T w_A(T), sum_{T!=0} c_T w_S(T), margin")
from math import comb
for n in (3, 5, 8, 12, 20):
    c = lambda k: (7/3)**k - 1/3
    EA = sum(comb(n, k)*c(k) for k in range(1, n+1, 2))/2**(n-1)
    ES = sum(comb(n, k)*c(k) for k in range(2, n+1, 2))/2**(n-1)
    print(f"n={n:2d}: A-mass={EA:.6g}  S-mass(T!=0)={ES:.6g}  S-mass(T=0)={2*c(0)+c(0)/2**(n-1):.6g}  margin={ES-EA+2*c(0)+c(0)/2**(n-1):.6g}  (4/3+2(-2/3)^n={4/3+2*(-2/3)**n:.6g})")
